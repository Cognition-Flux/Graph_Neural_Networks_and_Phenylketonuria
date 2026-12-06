"""How much of the Recon3D-namespace infant-WBM maps onto Human-GEM v2.1.1 identifiers.
Usage: python map_infant_to_hgem.py <babyBoy.mat> <hgem reactions.tsv> <hgem metabolites.tsv> <Human-GEM.xml>
"""
import collections, re, sys
import numpy as np, pandas as pd, scipy.io as sio

mat, rxn_tsv, met_tsv, xml = sys.argv[1:5]
d = sio.loadmat(mat, squeeze_me=True, struct_as_record=False)
key = [k for k in d if not k.startswith('__')][0]
m = d[key]
rxns = [str(x) for x in np.atleast_1d(m.rxns)]
mets = [str(x) for x in np.atleast_1d(m.mets)]
print(f"infant model '{key}': {len(rxns)} reactions, {len(mets)} metabolites, {len(np.atleast_1d(m.genes))} gene entries")
fields = sorted(m._fieldnames); print('fields:', ', '.join(fields)[:600])
if hasattr(m, 'C'): print('coupling constraints C:', getattr(m.C, 'shape', None))

# organ prefix = text before the first underscore when it names an organ
prefixes = collections.Counter(r.split('_', 1)[0] for r in rxns if '_' in r)
organs = {p for p, n in prefixes.items() if n > 300}
print('organs (prefix with >300 reactions):', len(organs), sorted(organs))

rt = pd.read_csv(rxn_tsv, sep='\t', dtype=str).fillna('')
mt = pd.read_csv(met_tsv, sep='\t', dtype=str).fillna('')
recon2hgem = collections.defaultdict(set)
for hid, rid in zip(rt.rxns, rt.rxnRecon3DID):
    for x in re.split(r'[;,\s]+', rid):
        if x: recon2hgem[x].add(hid)
print(f"Human-GEM v2.1.1: {len(rt)} reactions, {sum(1 for x in rt.rxnRecon3DID if x)} carry a Recon3D ID ({len(recon2hgem)} distinct Recon3D IDs)")

base = collections.defaultdict(set)   # base Recon3D id -> organs
nonorgan = []
for r in rxns:
    p, _, rest = r.partition('_')
    if p in organs and rest: base[rest].add(p)
    else: nonorgan.append(r)
def is_boundary(b):
    return bool(re.match(r'(EX_|DM_|sink_|Tr_|tr_)', b)) or '[' in b or b.startswith('biomass') or 'objective' in b
internal = {b for b in base if not is_boundary(b)}
mapped = {b for b in internal if b in recon2hgem}
print(f"organ reactions: {sum(len(v) for v in base.values())} organ-instances of {len(base)} distinct base IDs; non-organ (biofluid/whole-body) reactions: {len(nonorgan)}")
print(f"distinct internal base reactions: {len(internal)}; with a Human-GEM counterpart: {len(mapped)} ({100*len(mapped)/len(internal):.1f}%)")
inst = sum(len(base[b]) for b in internal); inst_m = sum(len(base[b]) for b in mapped)
print(f"organ-instances of internal reactions: {inst}; mapped: {inst_m} ({100*inst_m/inst:.1f}%)")
per = []
for o in sorted(organs):
    bs = [b for b in internal if o in base[b]]
    per.append((o, len(bs), 100*sum(b in recon2hgem for b in bs)/max(1, len(bs))))
print('per organ (internal reactions, % mapped):', '; '.join(f"{o} {n} {p:.0f}%" for o, n, p in per))

for r in ['r0399', 'PHETHPTOX2', 'PHETA1', 'PHETA1m', 'TYRTA', 'PHLAC', 'HPPDH']:
    print(f"  {r}: Human-GEM {sorted(recon2hgem.get(r, [])) or 'NOT MAPPED'}; organs in infant model: {len(base.get(r, []))}")

# PAH (ENSG00000171759) reactions in Human-GEM from the SBML
txt = open(xml, encoding='utf-8').read()
pah = []
for mm in re.finditer(r'<reaction [^>]*id="([^"]+)"(.*?)</reaction>', txt, flags=re.S):
    if 'ENSG00000171759' in mm.group(2): pah.append(mm.group(1))
print('Human-GEM reactions with PAH (ENSG00000171759) in the GPR:', pah)
for h in pah:
    hid = h.replace('R_', '')
    row = rt[rt.rxns == hid]
    print('   ', hid, 'Recon3D:', row.rxnRecon3DID.tolist(), 'BiGG:', row.rxnBiGGID.tolist())

# NBS metabolites (VMH ids) -> Human-GEM
nbs = 'ala_L arg_L argsuc asp_L crn c10crn ttdcrn pmtcrn acrn pcrn c4crn ivcrn c51crn c6crn c8crn c81crn citr_L glu_L c5dc gly hmcr his met_L orn_D phe_L pro_L thr_L trp_L tyr_L val_L'.split()
vmh2hgem = collections.defaultdict(set)
for hid, nocomp, rid, bigg in zip(mt.mets, mt.metsNoComp, mt.metRecon3DID, mt.metBiGGID):
    for x in re.split(r'[;,\s]+', rid + ';' + bigg):
        if x: vmh2hgem[x].add(nocomp)
hit = {v: sorted(vmh2hgem.get(v, [])) for v in nbs}
print(f"NBS metabolites mapped to Human-GEM: {sum(1 for v in hit.values() if v)}/{len(nbs)}")
print('  unmapped:', [k for k, v in hit.items() if not v])
print('  mapped:', {k: v for k, v in hit.items() if v})
