"""Bundle reader/writer, PyG view and helpers. No disk writes: callers pass a file descriptor (os.memfd_create in the tests).
Tested on Human-GEM 2.2.0 with torch 2.12.1 and torch_geometric 2.8.1."""
import copy, json, os, re, struct
import numpy as np, torch
from torch_geometric.data import Data, HeteroData
from torch_geometric.nn import GraphConv, HeteroConv

_NP = {"F64": "<f8", "F32": "<f4", "F16": "<f2", "I64": "<i8", "I32": "<i4", "I16": "<i2", "I8": "|i1", "U8": "|u1", "BOOL": "|b1"}
_ST = {np.dtype(v): k for k, v in _NP.items()}


def st_write(fd, tensors, meta=None):
    """safetensors layout: u64 header length, JSON header, packed tensors (widest dtype first keeps them aligned)."""
    T = {k: np.ascontiguousarray(v) for k, v in tensors.items()}
    head, off = {"__metadata__": {k: str(v) for k, v in (meta or {}).items()}}, 0
    order = sorted(T, key=lambda k: (-T[k].dtype.itemsize, k))
    for k in order:
        head[k] = {"dtype": _ST[T[k].dtype], "shape": list(T[k].shape), "data_offsets": [off, off + T[k].nbytes]}
        off += T[k].nbytes
    j = json.dumps(head).encode()
    j += b" " * (-len(j) % 8)
    os.write(fd, struct.pack("<Q", len(j)) + j)
    for k in order:
        m = memoryview(T[k].reshape(-1).view(np.uint8))
        while len(m):
            m = m[os.write(fd, m[:1 << 30]):]


def st_open(path):
    """dict of memory-mapped arrays, and the string metadata. Nothing is executed."""
    with open(path, "rb") as f:
        n, = struct.unpack("<Q", f.read(8))
        head = json.loads(f.read(n))
    meta, raw = head.pop("__metadata__", {}), np.memmap(path, np.uint8, "r")
    return {k: raw[8 + n + v["data_offsets"][0]:8 + n + v["data_offsets"][1]].view(_NP[v["dtype"]]).reshape(v["shape"])
            for k, v in head.items()}, meta


def parse_yaml(txt):
    """Ids, compartment, subsystem, GPR and stoichiometry of Human-GEM.yml (line reader, not a general YAML parser)."""
    out, sec, cur, key = {"metabolites": [], "reactions": [], "genes": []}, None, None, None
    for l in txt.splitlines():
        if not l.startswith(" "):
            sec = l.strip("- :").split(":")[0]; continue
        s = l.strip()
        if sec not in out: continue
        if re.match(r"^  - !!omap", l): cur, key = {}, None; out[sec].append(cur); continue
        m = re.match(r"^- ([^:\s]+):(?: (.*))?$", s)
        ind = len(l) - len(l.lstrip())
        if ind == 4 and m:
            key = m[1]; cur[key] = {} if key == "metabolites" else (m[2] or "").strip('"')
        elif key == "metabolites" and m: cur[key][m[1]] = float(m[2])
        elif key == "subsystem": cur[key] = (cur[key] + ";" if cur[key] else "") + s[2:].strip('"')
    return out["metabolites"], out["reactions"], out["genes"]


def and_groups(rule):
    """Gene sets that act together: disjunctive normal form of one GPR rule."""
    t, p = re.findall(r"\(|\)|[^\s()]+", rule), [0]
    def orx():
        a = andx()
        while p[0] < len(t) and t[p[0]] == "or": p[0] += 1; a = a | andx()
        return a
    def andx():
        a = atom()
        while p[0] < len(t) and t[p[0]] == "and": p[0] += 1; b = atom(); a = {x | y for x in a for y in b}
        return a
    def atom():
        x = t[p[0]]; p[0] += 1
        if x == "(": a = orx(); p[0] += 1; return a
        return {frozenset([x])}
    return orx()


def topology(M, R, G, extra=6):
    """Flat dict of arrays: 'num_nodes/<type>', 'edge/<src>/<rel>/<dst>/edge_index' and '.../stoich'.
    'extra' reserves the added liver reactions (their edges, and the protein node, still have to be added)."""
    mi, gi = ({x["id"]: i for i, x in enumerate(X)} for X in (M, G))
    cp, co, ss, en = {}, {}, {}, {}
    form = [(i, cp.setdefault(m["id"][:-1], len(cp))) for i, m in enumerate(M)]
    loc = [(i, co.setdefault(m["compartment"], len(co))) for i, m in enumerate(M)]
    sub, pro, cat, bel = [], [], [], []
    for j, r in enumerate(R):
        for k, v in r["metabolites"].items(): (sub if v < 0 else pro).append((mi[k], j, abs(v)))
        bel += [(j, ss.setdefault(s, len(ss))) for s in r["subsystem"].split(";") if s]
        if r.get("gene_reaction_rule"):
            cat += [(en.setdefault(s, len(en)), j) for s in sorted(and_groups(r["gene_reaction_rule"]), key=sorted)]
    part = [(gi[g], e) for s, e in en.items() for g in sorted(s)]
    E = {"metabolite/substrate_of/reaction": [x[:2] for x in sub], "reaction/produces/metabolite": [(x[1], x[0]) for x in pro],
         "metabolite/form_of/compound": form, "metabolite/located_in/compartment": loc, "enzyme/catalyses/reaction": cat,
         "gene/part_of/enzyme": part, "reaction/belongs_to/subsystem": bel}
    T = {f"edge/{k}/edge_index": np.array(v, np.int64).T.copy() for k, v in E.items()}
    T["edge/metabolite/substrate_of/reaction/stoich"] = np.array([x[2] for x in sub], np.float64)
    T["edge/reaction/produces/metabolite/stoich"] = np.array([x[2] for x in pro], np.float64)
    for k, n in dict(metabolite=len(M), compound=len(cp), reaction=len(R) + extra, gene=len(G), enzyme=len(en),
                     compartment=len(co), subsystem=len(ss)).items(): T[f"num_nodes/{k}"] = np.array([n], np.int64)
    return T


def to_pyg(T, reverse=True):
    """HeteroData from the flat dict. 'node/<type>/<attr>' and 'edge/...' only; text and ragged arrays stay outside."""
    d = HeteroData()
    for k, v in T.items():
        p = k.split("/"); x = torch.from_numpy(np.array(v))
        x = x.float() if x.dtype == torch.float64 else x      # layers reject double weights on float features
        if p[0] == "num_nodes": d[p[1]].num_nodes = int(x[0])
        elif p[0] == "node": d[p[1]][p[2]] = x
        elif p[0] == "edge": d[p[1], p[2], p[3]][p[4]] = x
    if reverse:
        for s, r, t in list(d.edge_types):
            d[t, "rev_" + r, s].edge_index = d[s, r, t].edge_index.flip(0)
            if "stoich" in d[s, r, t]: d[t, "rev_" + r, s].stoich = d[s, r, t].stoich
    return d


class FluxDraws(torch.utils.data.Dataset):
    """Draws x reactions file; a batch is one (B, reactions) tensor. Use DataLoader(..., collate_fn=lambda b: b)."""
    def __init__(s, path): s.v = st_open(path)[0]["flux"]
    def __len__(s): return len(s.v)
    def __getitem__(s, i): return torch.from_numpy(np.array(s.v[i]))
    def __getitems__(s, ix): return torch.from_numpy(s.v[np.asarray(ix)])


def one_draw(d, y):
    """Standard PyG object that shares the topology and carries one draw; Batch.from_data_list accepts a list of them."""
    q = copy.copy(d); q["reaction"].flux = y; return q


def tile(edge_index, n_src, n_dst, B):
    """Disjoint copies of one edge_index, for layers that do not accept (B, nodes, features), such as HGTConv."""
    o = torch.arange(B).repeat_interleave(edge_index.size(1))
    return edge_index.repeat(1, B) + torch.stack([o * n_src, o * n_dst])


def ragged(T, i, owner="compound", item="atom", link="bond"):
    """Molecule i as its own Data; link endpoints are stored local to the molecule."""
    a, b = T[f"ragged/{owner}/{item}_ptr"][i:i + 2]; c, e = T[f"ragged/{owner}/{link}_ptr"][i:i + 2]
    g = lambda k, x, y: torch.from_numpy(np.array(T[f"ragged/{owner}/{k}"][x:y]))
    return Data(z=g(item + "_z", a, b), pos=g(item + "_pos", a, b), edge_index=g(link + "_ends", c, e).t().contiguous())


def hyperedges(d):
    """Metabolites are nodes, reactions are hyperedges; sign = -1 substrate, +1 product.
    HypergraphConv(16, 16)(x_met, index, hyperedge_weight=flux.abs(), num_edges=n_reactions)."""
    a, b = d["metabolite", "substrate_of", "reaction"], d["reaction", "produces", "metabolite"]
    return torch.cat([a.edge_index, b.edge_index.flip(0)], 1), torch.cat([-a.stoich, b.stoich])


class HeteroNet(torch.nn.Module):
    """Predicts one value per reaction; x is (nodes, f) or (draws, nodes, f) for every node type."""
    def __init__(s, d, f, h=32):
        super().__init__()
        lay = lambda n: HeteroConv({e: GraphConv((n[e[0]], n[e[2]]), h) for e in d.edge_types}, aggr="sum")
        s.a, s.b, s.o = lay(f), lay({k: h for k in f}), torch.nn.Linear(h, 1)
    def forward(s, x, ei):
        return s.o(s.b({k: v.relu() for k, v in s.a(x, ei).items()}, ei)["reaction"]).squeeze(-1)
