"""Load COBRA/RAVEN model structs from MATLAB .mat files.

MATLAB v5 files are read with scipy, v7.3 (HDF5) files with h5py. The result is a `CbModel`: the arrays an LP needs
(S, bounds, objective, coupling C/d/dsense) in numpy/scipy form, plus every other field of the struct in `fields`.

Duplicate reaction or metabolite IDs (Human2 has some) are repaired by suffixing `__dup<k>`; the repairs are listed in
`CbModel.repairs` so callers can report them.
"""

from __future__ import annotations

import collections
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, BinaryIO

import numpy as np
import scipy.io as sio
import scipy.sparse as sp

HDF5_MAGIC = b"\x89HDF\r\n\x1a\n"


@dataclass
class CbModel:
    id: str
    rxns: list[str]
    mets: list[str]
    S: sp.csc_matrix
    lb: np.ndarray
    ub: np.ndarray
    c: np.ndarray
    b: np.ndarray
    csense: np.ndarray  # one of 'E', 'L', 'G' per metabolite row
    osense: int  # -1 maximise, +1 minimise (COBRA convention)
    C: sp.csr_matrix | None = None  # coupling constraints C v (dsense) d
    d: np.ndarray | None = None
    dsense: np.ndarray | None = None
    ctrs: list[str] | None = None
    fields: dict[str, Any] = field(default_factory=dict)
    repairs: list[tuple[str, str, str]] = field(default_factory=list)  # (kind, original id, new id)

    def __post_init__(self) -> None:
        self.rxn_index = {r: i for i, r in enumerate(self.rxns)}
        self.met_index = {m: i for i, m in enumerate(self.mets)}

    @property
    def n_rxns(self) -> int:
        return len(self.rxns)

    @property
    def n_mets(self) -> int:
        return len(self.mets)

    def rxn(self, rid: str) -> int:
        return self.rxn_index[rid]

    def met(self, mid: str) -> int:
        return self.met_index[mid]

    def str_field(self, name: str) -> list[str] | None:
        """A cell-array field (e.g. 'grRules', 'metHMDBID') as a list of str, or None if absent."""
        if name not in self.fields:
            return None
        return to_str_list(self.fields[name])


# ---------------------------------------------------------------- generic helpers

def to_str_list(x: Any) -> list[str]:
    if x is None:
        return []
    if isinstance(x, str):
        return [x]
    arr = np.asarray(x, dtype=object).ravel(order="F")
    out = []
    for v in arr:
        if isinstance(v, str):
            out.append(v)
        elif isinstance(v, np.ndarray):
            out.append("" if v.size == 0 else str(v.ravel()[0]) if v.dtype.kind in "OU" else str(v))
        elif v is None:
            out.append("")
        else:
            out.append(str(v))
    return out


def to_vec(x: Any, n: int | None = None, default: float = 0.0) -> np.ndarray:
    if x is None or (isinstance(x, np.ndarray) and x.size == 0):
        return np.full(n or 0, default, dtype=float)
    if sp.issparse(x):
        x = x.toarray()
    v = np.asarray(x, dtype=float).ravel(order="F")
    if n is not None and v.size == 1 and n != 1:
        v = np.full(n, float(v[0]))
    return v


def to_sense(x: Any, n: int, default: str) -> np.ndarray:
    if x is None or (isinstance(x, np.ndarray) and x.size == 0) or (isinstance(x, str) and not x):
        return np.array([default] * n)
    if isinstance(x, str):  # char row vector, e.g. 'EEEL...'
        s = list(x)
    else:
        s = [str(v)[:1] if str(v) else default for v in np.asarray(x, dtype=object).ravel(order="F")]
        if len(s) == 1 and n > 1 and len(str(np.asarray(x).ravel()[0])) == n:  # one string holding all senses
            s = list(str(np.asarray(x).ravel()[0]))
    s = [c.upper() for c in s]
    if len(s) != n:
        raise ValueError(f"sense vector of length {len(s)} for {n} rows")
    return np.array(s)


def dedupe(ids: list[str], kind: str, repairs: list) -> list[str]:
    counts = collections.Counter(ids)
    if all(c == 1 for c in counts.values()):
        return ids
    seen: dict[str, int] = collections.defaultdict(int)
    out = []
    for i in ids:
        if counts[i] > 1:
            k = seen[i]
            seen[i] += 1
            if k:
                new = f"{i}__dup{k}"
                repairs.append((kind, i, new))
                out.append(new)
                continue
        out.append(i)
    return out


# ---------------------------------------------------------------- v5 (scipy)

def _struct_to_dict(obj: Any) -> dict[str, Any]:
    if isinstance(obj, sio.matlab.mat_struct):
        return {k: getattr(obj, k) for k in obj._fieldnames}
    if isinstance(obj, np.ndarray) and obj.dtype.names:  # struct_as_record=True style
        rec = obj.ravel()[0]
        return {k: rec[k] for k in obj.dtype.names}
    if isinstance(obj, dict):
        return obj
    raise TypeError(f"not a MATLAB struct: {type(obj)}")


def _load_v5(src: str | Path | BinaryIO, varname: str | None) -> tuple[str, dict[str, Any]]:
    raw = sio.loadmat(src, squeeze_me=True, struct_as_record=False, verify_compressed_data_integrity=False)
    keys = [k for k in raw if not k.startswith("__")]
    key = varname or _pick_model_var(keys, {k: raw[k] for k in keys})
    return key, _struct_to_dict(raw[key])


def _pick_model_var(keys: list[str], values: dict[str, Any]) -> str:
    for k in keys:
        try:
            d = _struct_to_dict(values[k]) if not isinstance(values[k], dict) else values[k]
        except TypeError:
            continue
        if "S" in d and "rxns" in d:
            return k
    raise ValueError(f"no model struct (with S and rxns) among variables {keys}")


# ---------------------------------------------------------------- v7.3 (h5py)

def _h5_read(f: Any, obj: Any) -> Any:
    import h5py

    if isinstance(obj, h5py.Group):
        attrs = obj.attrs
        if "MATLAB_sparse" in attrs:
            nrows = int(attrs["MATLAB_sparse"])
            jc = obj["jc"][()].astype(np.int64)
            ir = obj["ir"][()].astype(np.int64) if "ir" in obj else np.zeros(0, np.int64)
            data = obj["data"][()] if "data" in obj else np.ones(len(ir))
            if data.dtype.names:  # complex
                data = data["real"]
            return sp.csc_matrix((data.astype(float), ir, jc), shape=(nrows, len(jc) - 1))
        return {k: _h5_read(f, obj[k]) for k in obj.keys()}
    cls = obj.attrs.get("MATLAB_class", b"")
    cls = cls.decode() if isinstance(cls, bytes) else str(cls)
    if obj.attrs.get("MATLAB_empty", 0):
        return "" if cls == "char" else np.zeros(0)
    val = obj[()]
    if cls == "cell":
        items = [_h5_read(f, f[ref]) for ref in val.ravel()]  # h5 row-major ravel == MATLAB linear order
        out = np.empty(len(items), dtype=object)
        out[:] = items
        return out
    if cls == "char":
        arr = np.asarray(val)
        if arr.ndim == 2 and arr.shape[1] == 1 or arr.ndim == 1:
            return "".join(map(chr, arr.ravel()))
        return ["".join(map(chr, row)).rstrip() for row in arr.T]  # char matrix: one string per MATLAB row
    if cls == "logical":
        return np.asarray(val).T.astype(bool)
    arr = np.asarray(val)
    return arr.T if arr.ndim == 2 else arr


def _load_v73(src: str | Path | BinaryIO, varname: str | None) -> tuple[str, dict[str, Any]]:
    import h5py

    with h5py.File(src, "r") as f:
        keys = [k for k in f.keys() if not k.startswith("#")]
        key = varname or next(k for k in keys if isinstance(f[k], h5py.Group) and "S" in f[k] and "rxns" in f[k])
        return key, _h5_read(f, f[key])


# ---------------------------------------------------------------- public

def load_mat_model(src: str | Path | BinaryIO, varname: str | None = None) -> CbModel:
    """Load a COBRA or RAVEN model struct from a .mat file path or binary file object."""
    if hasattr(src, "read"):
        head = src.read(8)
        src.seek(0)
    else:
        with open(src, "rb") as fh:
            head = fh.read(8)
    key, d = (_load_v73 if head == HDF5_MAGIC else _load_v5)(src, varname)

    repairs: list[tuple[str, str, str]] = []
    rxns = dedupe(to_str_list(d["rxns"]), "rxn", repairs)
    mets = dedupe(to_str_list(d["mets"]), "met", repairs)
    S = d["S"]
    S = sp.csc_matrix(S if sp.issparse(S) else np.atleast_2d(S), dtype=float)
    m, n = S.shape
    if (m, n) != (len(mets), len(rxns)):
        raise ValueError(f"S is {S.shape} but there are {len(mets)} mets and {len(rxns)} rxns")
    # RAVEN uses rev/lb/ub and 'c'; COBRA may store osenseStr ('max'/'min') or osense (-1/+1)
    osense = -1
    if "osenseStr" in d and str(d["osenseStr"]).strip():
        osense = -1 if str(d["osenseStr"]).strip().lower().startswith("max") else 1
    elif "osense" in d and np.asarray(d["osense"]).size:
        osense = int(np.asarray(d["osense"]).ravel()[0])
    mid = d.get("modelID", d.get("id", ""))
    model_id = mid if isinstance(mid, str) and mid else key

    C = dvec = dsense = ctrs = None
    if "C" in d and d["C"] is not None and (sp.issparse(d["C"]) or np.asarray(d["C"]).size):
        C = sp.csr_matrix(d["C"] if sp.issparse(d["C"]) else np.atleast_2d(d["C"]), dtype=float)
        if C.shape[1] != n:
            raise ValueError(f"C has {C.shape[1]} columns for {n} reactions")
        k = C.shape[0]
        dvec = to_vec(d.get("d"), k)
        dsense = to_sense(d.get("dsense"), k, "L")
        ctrs = to_str_list(d["ctrs"]) if "ctrs" in d else [f"cpl_{i}" for i in range(k)]
        if k == 0:
            C = dvec = dsense = ctrs = None

    core = {"rxns", "mets", "S", "lb", "ub", "c", "b", "csense", "osenseStr", "osense", "C", "d", "dsense", "ctrs"}
    return CbModel(
        id=model_id, rxns=rxns, mets=mets, S=S,
        lb=to_vec(d.get("lb"), n, -1000.0), ub=to_vec(d.get("ub"), n, 1000.0), c=to_vec(d.get("c"), n, 0.0),
        b=to_vec(d.get("b"), m, 0.0), csense=to_sense(d.get("csense"), m, "E"), osense=osense,
        C=C, d=dvec, dsense=dsense, ctrs=ctrs,
        fields={k: v for k, v in d.items() if k not in core}, repairs=repairs)
