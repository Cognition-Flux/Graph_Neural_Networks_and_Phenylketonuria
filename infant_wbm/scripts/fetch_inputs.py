"""Download every input in config/sources.yaml into $PKU_WBM_DATA/raw and record it in raw/MANIFEST.tsv.

Each file is checked against the provider's checksum where one exists (Dataverse md5, GCS md5). Size and
SHA-256 are recorded for every file. A re-run skips files whose checksum still matches.

Usage:
    uv run python scripts/fetch_inputs.py                      # all non-optional sources
    uv run python scripts/fetch_inputs.py --only human_gem,biopku
    uv run python scripts/fetch_inputs.py --include-optional --workers 6
    uv run python scripts/fetch_inputs.py --dry-run            # list what would be fetched

Downloaded files are untrusted data: nothing here executes them, and archives are extracted with tarfile's
'data' filter.
"""

from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import io
import re
import shutil
import sys
import tarfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

import requests
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm.paths import CONFIG_DIR, raw_dir  # noqa: E402

USER_AGENT = "pku-wbm-fetch/0.1 (research data download)"
DATAVERSE = "https://dataverse.harvard.edu"
CHUNK = 1 << 20
MANIFEST_FIELDS = ["source_id", "relpath", "bytes", "sha256", "provider_checksum", "url", "retrieved_utc"]


@dataclass
class Task:
    source_id: str
    url: str
    relpath: str  # relative to raw/
    provider_md5: str | None = None  # hex
    expected_size: int | None = None
    extract_to: str | None = None  # github_archive: directory (relative to raw/) to extract into
    lfs_url: str | None = None  # github_files: where the real bytes are if raw/ serves a Git LFS pointer


_local = threading.local()


def session() -> requests.Session:
    """One requests.Session per thread (Session objects are not guaranteed thread-safe)."""
    if getattr(_local, "http", None) is None:
        _local.http = new_session()
    return _local.http


def new_session() -> requests.Session:
    s = requests.Session()
    s.headers["User-Agent"] = USER_AGENT
    adapter = requests.adapters.HTTPAdapter(max_retries=requests.adapters.Retry(
        total=5, backoff_factor=2, status_forcelist=(429, 500, 502, 503, 504)))
    s.mount("https://", adapter)
    return s


def b64md5_to_hex(value: str) -> str:
    return base64.b64decode(value).hex()


# ---------------------------------------------------------------- task expansion per source kind

def tasks_github_archive(src: dict) -> list[Task]:
    repo, ref = src["repo"], src["ref"]
    name = f"_archives/{repo.replace('/', '__')}-{ref[:12]}.tar.gz"
    return [Task(src["id"], f"https://codeload.github.com/{repo}/tar.gz/{ref}", name, extract_to=src["dest"])]


def tasks_github_files(src: dict) -> list[Task]:
    out = []
    for f in src["files"]:
        ref, path = f["ref"], f["path"]
        url = f"https://raw.githubusercontent.com/{src['repo']}/{ref}/" + "/".join(quote(p) for p in path.split("/"))
        out.append(Task(src["id"], url, f"{src['dest']}/{ref[:10]}/{path}",
                        lfs_url=f"https://media.githubusercontent.com/media/{src['repo']}/{ref}/"
                                + "/".join(quote(p) for p in path.split("/"))))
    return out


def tasks_gcs(src: dict, http: requests.Session) -> list[Task]:
    out = []
    for obj in src["objects"]:
        meta = http.get(f"https://storage.googleapis.com/storage/v1/b/{src['bucket']}/o/{quote(obj, safe='')}",
                        params={"fields": "size,md5Hash"}, timeout=60)
        meta.raise_for_status()
        m = meta.json()
        md5 = b64md5_to_hex(m["md5Hash"]) if "md5Hash" in m else None  # composite objects have crc32c only
        out.append(Task(src["id"], f"https://storage.googleapis.com/{src['bucket']}/{quote(obj)}",
                        f"{src['dest']}/{obj.rsplit('/', 1)[-1]}", provider_md5=md5, expected_size=int(m["size"])))
    return out


def tasks_url(src: dict) -> list[Task]:
    out = []
    for u in src["urls"]:
        url, name = (u["url"], u["name"]) if isinstance(u, dict) else (u, u.rsplit("/", 1)[-1])
        out.append(Task(src["id"], url, f"{src['dest']}/{name}"))
    return out


def ena_runs(accession: str, suffixes: list[str], http: requests.Session) -> list[str]:
    r = http.get("https://www.ebi.ac.uk/ena/portal/api/filereport", timeout=120, params={
        "accession": accession, "result": "read_run", "fields": "run_accession,sample_alias", "format": "tsv",
        "limit": 0})
    r.raise_for_status()
    rows = list(csv.DictReader(io.StringIO(r.text), delimiter="\t"))
    return sorted(row["run_accession"] for row in rows
                  if row["sample_alias"].rsplit("_", 1)[-1] in set(suffixes))


def tasks_dataverse(src: dict, http: requests.Session) -> tuple[list[Task], str]:
    version = src.get("version", "latest")
    vpath = ":latest-published" if version == "latest" else version
    r = http.get(f"{DATAVERSE}/api/datasets/:persistentId/versions/{vpath}",
                 params={"persistentId": f"doi:{src['doi']}"}, timeout=120)
    r.raise_for_status()
    data = r.json()["data"]
    resolved = f"{data['versionNumber']}.{data['versionMinorNumber']}"
    files = data["files"]
    wanted = None
    if "ena_filter" in src:
        flt = src["ena_filter"]
        wanted = {flt["file_template"].format(run=run)
                  for run in ena_runs(flt["accession"], flt["alias_suffixes"], http)}
    if "include_regex" in src:
        rx = re.compile(src["include_regex"])
        files = [f for f in files if rx.search(f["dataFile"]["filename"])]
    out = []
    for f in files:
        df = f["dataFile"]
        name = df.get("originalFileName") or df["filename"]
        if wanted is not None and name not in wanted:
            continue
        url = f"{DATAVERSE}/api/access/datafile/{df['id']}"
        if df.get("originalFileFormat"):
            url += "?format=original"
        md5 = df.get("md5") or (df.get("checksum", {}).get("value") if df.get("checksum", {}).get("type") == "MD5"
                                else None)
        size = df.get("originalFileSize") or df.get("filesize")
        out.append(Task(src["id"], url, f"{src['dest']}/{name}", provider_md5=md5, expected_size=size))
    if wanted is not None:
        missing = wanted - {Path(t.relpath).name for t in out}
        if missing:
            print(f"[{src['id']}] {len(missing)} ENA-selected files not in the dataset, e.g. {sorted(missing)[:3]}")
    return out, resolved


# ---------------------------------------------------------------- download and verify

def hashes(path: Path) -> tuple[str, str, int]:
    sha, md5, n = hashlib.sha256(), hashlib.md5(), 0
    with path.open("rb") as fh:
        while chunk := fh.read(CHUNK):
            sha.update(chunk)
            md5.update(chunk)
            n += len(chunk)
    return sha.hexdigest(), md5.hexdigest(), n


def extract_archive(tar_path: Path, dest: Path) -> None:
    """Extract a GitHub tarball into dest, dropping its top-level directory."""
    tmp = dest.with_name(dest.name + ".extracting")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    with tarfile.open(tar_path) as tar:
        tar.extractall(tmp, filter="data")
    tops = list(tmp.iterdir())
    root = tops[0] if len(tops) == 1 and tops[0].is_dir() else tmp
    shutil.rmtree(dest, ignore_errors=True)
    shutil.move(str(root), str(dest))
    shutil.rmtree(tmp, ignore_errors=True)


LFS_MAGIC = b"version https://git-lfs.github.com/spec/v1"


def download(url: str, part: Path, attempts: int = 30) -> None:
    """Stream url to part. A dropped connection is resumed with an HTTP Range request from the bytes already on
    disk (EBI's FTP-over-HTTPS server drops the 140 MB E-MTAB-6814 tables partway); a server that ignores Range
    (answers 200) is downloaded again from the start. A stale part from an earlier run is never resumed."""
    part.unlink(missing_ok=True)
    total = None
    for attempt in range(1, attempts + 1):
        have = part.stat().st_size if part.exists() else 0
        if total is not None and have == total:
            return
        headers = {"Accept-Encoding": "identity"}  # a compressed answer has another length than the file it becomes
        if have:
            headers["Range"] = f"bytes={have}-"
        try:
            with session().get(url, stream=True, timeout=(30, 600), headers=headers) as r:
                if r.status_code == 416 and total is not None and have == total:
                    return
                r.raise_for_status()
                if have and r.status_code == 206:
                    total = int(r.headers["Content-Range"].rsplit("/", 1)[1])
                    mode = "ab"
                else:  # 200: full body (first request, or the server ignored Range)
                    length = r.headers.get("Content-Length")
                    total = int(length) if length is not None else None
                    mode = "wb"
                with part.open(mode) as fh:
                    for chunk in r.iter_content(CHUNK):
                        fh.write(chunk)
            if total is None or part.stat().st_size == total:
                return
        except (requests.exceptions.ChunkedEncodingError, requests.exceptions.ConnectionError,
                requests.exceptions.Timeout) as exc:
            if attempt == attempts:
                raise
            print(f"  {part.name}: {exc.__class__.__name__} at {part.stat().st_size if part.exists() else 0} "
                  f"bytes; resuming (attempt {attempt + 1}/{attempts})", flush=True)
            time.sleep(min(60, 2 * attempt))
    raise IOError(f"{url}: incomplete after {attempts} attempts")


def is_lfs_pointer(path: Path) -> bool:
    if path.stat().st_size > 1024:
        return False
    with path.open("rb") as fh:
        return fh.read(len(LFS_MAGIC)) == LFS_MAGIC


def record(manifest: dict, lock: threading.Lock, task: Task, url: str, n: int, sha: str, when: float) -> None:
    with lock:
        manifest[task.relpath] = {
            "source_id": task.source_id, "relpath": task.relpath, "bytes": n, "sha256": sha,
            "provider_checksum": f"md5:{task.provider_md5}" if task.provider_md5 else "", "url": url,
            "retrieved_utc": datetime.fromtimestamp(when, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}


def fetch(task: Task, manifest: dict, lock: threading.Lock) -> tuple[str, str]:
    raw = raw_dir()
    target = raw / task.relpath
    target.parent.mkdir(parents=True, exist_ok=True)
    known = manifest.get(task.relpath)
    if target.exists():
        sha, md5, n = hashes(target)
        if task.provider_md5:
            ok = md5 == task.provider_md5.lower()
        else:
            ok = bool(known) and known["sha256"] == sha
        if ok:
            if task.extract_to and not (raw / task.extract_to).exists():
                extract_archive(target, raw / task.extract_to)
            if not known:  # provider-verified file that predates the manifest
                record(manifest, lock, task, task.url, n, sha, target.stat().st_mtime)
            return "skip", task.relpath
    part = target.with_name(target.name + ".part")
    t0 = time.time()
    url = task.url
    download(url, part)
    if task.lfs_url and is_lfs_pointer(part):
        url = task.lfs_url
        download(url, part)
    sha, md5, n = hashes(part)
    if task.provider_md5 and md5 != task.provider_md5.lower():
        part.unlink()
        raise ValueError(f"md5 mismatch for {task.relpath}: got {md5}, provider {task.provider_md5}")
    if task.expected_size and n != int(task.expected_size):
        part.unlink()
        raise ValueError(f"size mismatch for {task.relpath}: got {n}, expected {task.expected_size}")
    part.replace(target)
    if task.extract_to:
        extract_archive(target, raw / task.extract_to)
    record(manifest, lock, task, url, n, sha, time.time())
    return f"got {n / 1e6:.1f} MB in {time.time() - t0:.0f}s" + (" (LFS)" if url == task.lfs_url else ""), task.relpath


def load_manifest(path: Path) -> dict:
    if not path.exists():
        return {}
    with path.open() as fh:
        return {row["relpath"]: row for row in csv.DictReader(fh, delimiter="\t")}


def save_manifest(path: Path, manifest: dict) -> None:
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=MANIFEST_FIELDS, delimiter="\t")
        w.writeheader()
        for key in sorted(manifest):
            w.writerow({k: manifest[key].get(k, "") for k in MANIFEST_FIELDS})
    tmp.replace(path)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", help="comma-separated source ids")
    ap.add_argument("--include-optional", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    config = yaml.safe_load((CONFIG_DIR / "sources.yaml").read_text())
    only = set(args.only.split(",")) if args.only else None
    http = session()
    raw = raw_dir()
    raw.mkdir(parents=True, exist_ok=True)
    manifest_path = raw / "MANIFEST.tsv"
    manifest = load_manifest(manifest_path)
    versions_path = raw / "DATASET_VERSIONS.tsv"
    versions = dict(line.split("\t", 1) for line in versions_path.read_text().splitlines()) \
        if versions_path.exists() else {}

    tasks: list[Task] = []
    for src in config["sources"]:
        if only and src["id"] not in only:
            continue
        if src.get("optional") and not args.include_optional and not only:
            continue
        kind = src["kind"]
        if kind == "github_archive":
            new = tasks_github_archive(src)
        elif kind == "github_files":
            new = tasks_github_files(src)
        elif kind == "gcs":
            new = tasks_gcs(src, http)
        elif kind == "url":
            new = tasks_url(src)
        elif kind == "dataverse":
            new, resolved = tasks_dataverse(src, http)
            versions[src["id"]] = f"doi:{src['doi']} v{resolved}"
        else:
            raise ValueError(f"unknown kind {kind} in {src['id']}")
        size = sum(int(t.expected_size or 0) for t in new)
        print(f"[{src['id']}] {len(new)} file(s)" + (f", {size / 1e9:.2f} GB" if size else ""))
        tasks.extend(new)

    if args.dry_run:
        return 0
    versions_path.write_text("".join(f"{k}\t{v}\n" for k, v in sorted(versions.items())))

    lock = threading.Lock()
    failures = 0
    done = 0
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(fetch, t, manifest, lock): t for t in tasks}
        for fut in as_completed(futures):
            t = futures[fut]
            done += 1
            try:
                status, rel = fut.result()
                if status != "skip":
                    print(f"  [{done}/{len(tasks)}] {status}: {rel}", flush=True)
            except Exception as exc:  # keep going; report at the end
                failures += 1
                print(f"  [{done}/{len(tasks)}] FAILED {t.relpath}: {exc}", flush=True)
            if done % 20 == 0:
                with lock:
                    save_manifest(manifest_path, manifest)
    save_manifest(manifest_path, manifest)
    print(f"done: {len(tasks) - failures} ok, {failures} failed; manifest {manifest_path}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
