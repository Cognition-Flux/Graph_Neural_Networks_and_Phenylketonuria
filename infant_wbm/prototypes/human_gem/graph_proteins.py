"""Genes and proteins for the PKU flux graph: UniProt 2026_04 + AlphaFold DB v6 + ProtT5 + HPA v26.
Read-only: every remote file is held in memory, nothing is written to disk.
Tested 2026-12-25 on a 20-protein sample (PAH, TH, HPD + 17 random): proteins() 55 s, graphs OK."""
import io, os, gzip, json, time, zipfile, random, http.client
import urllib.request as u, urllib.error as ue
import numpy as np, pandas as pd

UA = {"User-Agent": "research-script", "Accept-Encoding": "gzip"}
HGEM = "142eb12c093b8c713967de3b3699e7a6d9196f13"          # Human-GEM 2.2.0
AF_V, UP_REL = "v6", "2026_04"
HPA = os.path.expanduser("~/data/pku_infant_wbm/raw/HPA_v26/rna_tissue_consensus.tsv.zip")


def web(url, tries=4, t=90, none404=True):
    for k in range(tries):
        try:
            b = u.urlopen(u.Request(url, headers=UA), timeout=t).read()
            while b[:2] == b"\x1f\x8b":
                b = gzip.decompress(b)
            return b
        except ue.HTTPError as e:
            if e.code == 404 and none404:
                return None
            err = e
        except Exception as e:
            err = e
        time.sleep(2 + 3 * k)
    raise err


def genes_tsv():
    return pd.read_csv(io.BytesIO(web(
        f"https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/{HGEM}/model/genes.tsv")),
        sep="\t", dtype=str, keep_default_na=False)


def uniprot(accs, size=100, workers=3):
    """UniProtKB entries by accession, batched. {accession: entry}; absent = deleted or demerged."""
    from concurrent.futures import ThreadPoolExecutor
    accs = list(accs)
    B = [accs[i:i + size] for i in range(0, len(accs), size)]
    def f(b):
        return json.loads(web("https://rest.uniprot.org/uniprotkb/accessions?accessions="
                              + ",".join(b) + "&format=json&size=500"))["results"]
    with ThreadPoolExecutor(workers) as ex:
        E = [e for r in ex.map(f, B) for e in r]
    return {e["primaryAccession"]: e for e in E}


# ---- one flat record per UniProt entry ---------------------------------------------------------
def _txt(e, kind, join=" | "):
    return join.join(t["value"] for c in e.get("comments", []) if c["commentType"] == kind
                     for t in c.get("texts", []))


def _ec(o):
    if isinstance(o, dict):
        for k, v in o.items():
            if k == "ecNumbers":
                yield from (x["value"] for x in v)
            else:
                yield from _ec(v)
    elif isinstance(o, list):
        for v in o:
            yield from _ec(v)


def _xref(e, db):
    return [x["id"] for x in e.get("uniProtKBCrossReferences", []) if x["database"] == db]


def record(e):
    d = e.get("proteinDescription", {}); seq = e["sequence"]
    cm = e.get("comments", [])
    rec = {
        "uniprot": e["primaryAccession"], "uniprot_id": e.get("uniProtkbId"),
        "reviewed": "reviewed" in e["entryType"], "protein_existence": e.get("proteinExistence"),
        "secondary_accessions": ";".join(e.get("secondaryAccessions", [])),
        "protein_name": d.get("recommendedName", {}).get("fullName", {}).get("value")
                        or (d.get("submissionNames") or [{}])[0].get("fullName", {}).get("value"),
        "alt_names": ";".join(x.get("fullName", {}).get("value", "") for x in d.get("alternativeNames", [])),
        "gene_symbol": (e.get("genes") or [{}])[0].get("geneName", {}).get("value"),
        "sequence": seq["value"], "length": seq["length"], "mass_da": seq["molWeight"],
        "seq_crc64": seq["crc64"], "seq_md5": seq.get("md5"),
        "ec": ";".join(sorted(set(_ec(d)))),
        "function": _txt(e, "FUNCTION"),
        "catalytic_activity": " | ".join(c["reaction"]["name"] for c in cm
                                         if c["commentType"] == "CATALYTIC ACTIVITY"),
        "rhea": ";".join(sorted({x["id"] for c in cm if c["commentType"] == "CATALYTIC ACTIVITY"
                                 for x in c["reaction"].get("reactionCrossReferences", [])
                                 if x["id"].startswith("RHEA:")})),
        "cofactor_chebi": ";".join(sorted({x.get("cofactorCrossReference", {}).get("id", "")
                                           for c in cm if c["commentType"] == "COFACTOR"
                                           for x in c.get("cofactors", [])} - {""})),
        "cofactor_name": ";".join(sorted({x["name"] for c in cm if c["commentType"] == "COFACTOR"
                                          for x in c.get("cofactors", [])})),
        "subunit": _txt(e, "SUBUNIT"),
        "subcellular_location": " | ".join(l["location"]["value"] for c in cm
                                           if c["commentType"] == "SUBCELLULAR LOCATION"
                                           for l in c.get("subcellularLocations", []) if "location" in l),
        "pathway": _txt(e, "PATHWAY"), "activity_regulation": _txt(e, "ACTIVITY REGULATION"),
        "kinetics": json.dumps([c for c in cm if c["commentType"] == "BIOPHYSICOCHEMICAL PROPERTIES"],
                               separators=(",", ":")) if any(
            c["commentType"] == "BIOPHYSICOCHEMICAL PROPERTIES" for c in cm) else "",
        "disease": " | ".join(c["disease"]["diseaseId"] + " (" + c["disease"].get("diseaseAccession", "") + ")"
                              for c in cm if c["commentType"] == "DISEASE" and "disease" in c),
        "disease_text": _txt(e, "DISEASE"),
        "keywords": ";".join(k["name"] for k in e.get("keywords", [])),
        "go": ";".join(_xref(e, "GO")), "pfam": ";".join(_xref(e, "Pfam")),
        "interpro": ";".join(_xref(e, "InterPro")), "panther": ";".join(_xref(e, "PANTHER")),
        "prosite": ";".join(_xref(e, "PROSITE")), "pdb": ";".join(_xref(e, "PDB")),
        "alphafold": ";".join(_xref(e, "AlphaFoldDB")), "reactome": ";".join(_xref(e, "Reactome")),
        "mim": ";".join(_xref(e, "MIM")), "hgnc": ";".join(_xref(e, "HGNC")),
        "brenda": ";".join(_xref(e, "BRENDA")), "sabio_rk": ";".join(_xref(e, "SABIO-RK")),
        "biocyc": ";".join(_xref(e, "BioCyc")), "chembl": ";".join(_xref(e, "ChEMBL")),
        "drugbank": ";".join(_xref(e, "DrugBank")), "emdb": ";".join(_xref(e, "EMDB")),
        "n_pdb": len(_xref(e, "PDB")), "annotation_score": e.get("annotationScore")}
    rec["features"] = json.dumps(
        [[f["type"], f["location"]["start"].get("value"), f["location"]["end"].get("value"),
          f.get("ligand", {}).get("name") or f.get("description", "")] for f in e.get("features", [])],
        separators=(",", ":"))
    return rec


# ---- AlphaFold DB v6 ----------------------------------------------------------------------------
AT = ["N", "CA", "C", "O", "CB"]


def cif_table(text, cat="_atom_site."):
    """Minimal mmCIF loop reader; enough for _atom_site of AlphaFold and RCSB files (no quoted fields)."""
    i = text.index("loop_\n" + cat) + 6
    L = text[i:].split("\n", 80); h = []
    for l in L:
        if l.startswith(cat):
            h.append(l.split(".", 1)[1].strip())
        else:
            break
    j = i + sum(len(x) + 1 for x in L[:len(h)])
    e = text.index("\n#", j); w = text[j:e].split()
    assert len(w) % len(h) == 0, (len(w), len(h))
    return pd.DataFrame(np.array(w, dtype=object).reshape(-1, len(h)), columns=h)


def af_cif(acc, frag=1):
    return web(f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F{frag}-model_{AF_V}.cif")


def af_atoms(text, n=None):
    """-> coords[n,5,3] float32 (N,CA,C,O,CB), plddt[n] float32, aa[n] 3-letter. NaN where absent (CB of Gly)."""
    d = cif_table(text); d = d[d.group_PDB == "ATOM"]
    r = d.label_seq_id.astype(int).to_numpy() - 1
    n = n or int(r.max()) + 1
    X = np.full((n, 5, 3), np.nan, "f4"); q = np.full(n, np.nan, "f4")
    aa = np.array([""] * n, dtype=object)
    k = d.label_atom_id.isin(AT).to_numpy()
    X[r[k], d.label_atom_id[k].map(AT.index).to_numpy()] = \
        d.loc[k, ["Cartn_x", "Cartn_y", "Cartn_z"]].astype("f4").to_numpy()
    q[r] = d.B_iso_or_equiv.astype("f4").to_numpy()      # AlphaFold puts pLDDT in B-factor
    aa[r] = d.label_comp_id.to_numpy()
    return X, q, aa


# ---- ProtT5 embeddings (UniProt, CC BY 4.0) -------------------------------------------------------
def prott5_per_protein():
    """49.7 MB, 20,649 x 1024 float16 = mean over residues (verified: max diff 6e-5 for P00439)."""
    import h5py
    return h5py.File(io.BytesIO(web("https://ftp.uniprot.org/pub/databases/uniprot/current_release/"
                                    "knowledgebase/embeddings/UP000005640_9606/per-protein.h5")), "r")


class RangeFile(io.RawIOBase):
    """Seekable HTTPS file over Range requests with a block cache (for the 23.3 GB per-residue HDF5)."""
    def __init__(s, host, path, blk=1 << 17):
        s.h, s.pa, s.b, s.c, s.p, s.req = host, path, blk, {}, 0, 0
        s.k = http.client.HTTPSConnection(host, timeout=90)
        s.n = int(s._r(0, 0)[1].split("/")[1])
    def _r(s, a, z):
        for k in range(4):
            try:
                s.k.request("GET", s.pa, headers={**UA, "Range": f"bytes={a}-{z}"})
                r = s.k.getresponse(); d = r.read(); s.req += 1
                assert r.status == 206
                return d, r.headers["Content-Range"]
            except Exception as e:
                err = e; s.k.close(); s.k = http.client.HTTPSConnection(s.h, timeout=90); time.sleep(3 * (k + 1))
        raise err
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s, o, w=0):
        s.p = o if w == 0 else s.p + o if w == 1 else s.n + o
        return s.p
    def readinto(s, m):
        k = min(len(m), s.n - s.p); out = bytearray(); q = s.p
        while len(out) < k:
            i = q // s.b
            if i not in s.c:
                s.c[i] = s._r(i * s.b, min(s.n, (i + 1) * s.b) - 1)[0]
            d = s.c[i][q - i * s.b: q - i * s.b + k - len(out)]
            out += d; q += len(d)
        m[:k] = out; s.p += k
        return k


def prott5_per_residue():
    """Datasets are contiguous float16 [L,1024]; one protein costs ~16 range reads (12.9 s for PAH)."""
    import h5py
    return h5py.File(RangeFile("ftp.ebi.ac.uk",
        "/pub/contrib/UniProt/embeddings/current_release/UP000005640_9606/per-residue.h5"), "r")


def hpa_matrix(path=HPA):
    with zipfile.ZipFile(path) as z:
        d = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
    return d.pivot(index="Gene", columns="Tissue", values="nTPM").astype("float32")


# ---- the two entry points --------------------------------------------------------------------------
AA_VOCAB = "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL SEC PYL UNK".split()


def proteins(accs=None, with_structure=True, with_embedding=False, only=None):
    """Protein node table plus ragged residue arrays (CSR).
    tab: one row per served accession, order = first appearance in genes.tsv.
    res_ptr[i]:res_ptr[i+1] indexes res_xyz / res_plddt / res_aa for protein i (empty = no model)."""
    g = genes_tsv()
    if accs is None:
        accs = list(dict.fromkeys(a for s in g.geneUniProtID for a in s.split(";") if a))
    E = uniprot(accs)
    missing = [a for a in accs if a not in E]                       # deleted entries, e.g. Q3LFD5
    tab = pd.DataFrame([record(E[a]) for a in accs if a in E])
    P = len(tab); xyz = []; pl = []; aa = []; ptr = [0]
    have = np.zeros(P, bool); gm = np.full(P, np.nan, "f4")
    if with_structure:
        for i, (a, L) in enumerate(zip(tab.uniprot, tab.length)):
            t = af_cif(a) if (only is None or a in only) else None
            if t is None:
                ptr.append(ptr[-1]); continue
            X, q, c = af_atoms(t.decode(), L)
            have[i] = True; gm[i] = np.nanmean(q)
            xyz.append(X); pl.append(q)
            aa.append(np.array([AA_VOCAB.index(x) if x in AA_VOCAB else 22 for x in c], "u1"))
            ptr.append(ptr[-1] + L)
    tab["has_structure"] = have; tab["plddt_mean"] = gm
    out = {"tab": tab, "res_ptr": np.array(ptr, "i8"),
           "res_xyz": np.concatenate(xyz) if xyz else np.zeros((0, 5, 3), "f4"),
           "res_plddt": np.concatenate(pl) if pl else np.zeros(0, "f4"),
           "res_aa": np.concatenate(aa) if aa else np.zeros(0, "u1"),
           "aa_vocab": AA_VOCAB, "missing": missing,
           "sources": {"human_gem": HGEM, "uniprot_release": UP_REL, "alphafold": AF_V}}
    H = hpa_matrix(); W = H.reindex(g.genes)
    out["gene"] = pd.DataFrame({"gene": g.genes.values, "symbol": g.geneSymbols.values,
                                "uniprot": g.geneUniProtID.values, "entrez": g.geneEntrezID.values,
                                "ensp": g.geneENSPID.values, "enst": g.geneENSTID.values,
                                "name": g.geneNames.values, "aliases": g.geneAliases.values,
                                "compartments": g.compartments.values,
                                "comp_source": g.compDataSource.values})
    out["hpa_tissues"] = list(H.columns)
    out["hpa"] = W.to_numpy("f4"); out["hpa_mask"] = ~np.isnan(W.to_numpy())
    if with_embedding:
        f = prott5_per_protein()
        out["emb"] = np.stack([f[a][()] if a in f else np.full(1024, np.nan, "f2") for a in tab.uniprot])
        out["emb_mask"] = np.array([a in f for a in tab.uniprot])
    return out


def protein_graph(pr, i, cut=10.0, seq_edges=True):
    """torch_geometric Data for protein i: one node per residue, pos = CA, edges |CA-CA| < cut angstrom."""
    import torch
    from torch_geometric.data import Data
    a, b = int(pr["res_ptr"][i]), int(pr["res_ptr"][i + 1])
    if b == a:
        raise KeyError(f"no structure for {pr['tab'].uniprot.iloc[i]}")
    X = torch.from_numpy(pr["res_xyz"][a:b].copy()); pos = X[:, 1]
    d = torch.cdist(pos, pos); d.fill_diagonal_(float("inf"))
    ei = (d < cut).nonzero().T
    kind = torch.zeros(ei.shape[1], dtype=torch.int8)
    if seq_edges:
        kind[(ei[1] - ei[0]).abs() == 1] = 1          # 1 = sequence neighbour, 0 = spatial only
    return Data(num_nodes=b - a, pos=pos, x_atoms=X,
                aa=torch.from_numpy(pr["res_aa"][a:b].copy().astype("int64")),
                plddt=torch.from_numpy(pr["res_plddt"][a:b].copy()),
                edge_index=ei, edge_attr=d[ei[0], ei[1]].unsqueeze(1), edge_kind=kind,
                uniprot=pr["tab"].uniprot.iloc[i])


def test():
    """Measured: proteins() 55.3 s for 20 proteins; graphs 15.4 edges/residue; PAH pLDDT 88.68."""
    import torch
    from torch_geometric.loader import DataLoader
    g = genes_tsv()
    acc = list(dict.fromkeys(a for s in g.geneUniProtID for a in s.split(";") if a))
    S = ["P00439", "P07101", "P32754"] + random.Random(1).sample(acc, 17)
    pr = proteins(accs=S, with_structure=True, with_embedding=True)
    T = pr["tab"]
    assert len(T) == 20 and not pr["missing"]
    assert T.loc[T.uniprot == "P00439", "ec"].iloc[0] == "1.14.16.1"
    i = int(np.where(T.uniprot == "P00439")[0][0])
    d = protein_graph(pr, i)
    assert d.num_nodes == 452 and d.num_edges == 7726 and abs(float(d.plddt.mean()) - 88.68) < 0.01
    ks = [protein_graph(pr, j) for j in range(len(T)) if pr["res_ptr"][j + 1] > pr["res_ptr"][j]]
    assert len(ks) == 19                                  # HERC1 (4,861 aa) has no AlphaFold model
    b = next(iter(DataLoader(ks, batch_size=4)))
    assert b.num_graphs == 4
    bio = io.BytesIO()
    torch.save({"res_xyz": torch.from_numpy(pr["res_xyz"]), "res_ptr": torch.from_numpy(pr["res_ptr"])}, bio)
    bio.seek(0)
    back = torch.load(bio, weights_only=True)
    assert tuple(back["res_xyz"].shape) == pr["res_xyz"].shape
    return T, pr, d

