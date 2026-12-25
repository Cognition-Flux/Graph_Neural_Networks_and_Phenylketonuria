import io,re,gzip,time,collections,multiprocessing as mp,urllib.request as u
import numpy as np,pandas as pd,torch
from rdkit import Chem,RDLogger
from rdkit.Chem import AllChem,Descriptors,Crippen,rdForceFieldHelpers as FF,rdMolDescriptors as RD,rdFingerprintGenerator as FG,inchi
from rdkit.Chem.MolStandardize import rdMolStandardize
RDLogger.DisableLog("rdApp.*")
SHA="142eb12c093b8c713967de3b3699e7a6d9196f13"
def web(p):
    r=u.urlopen(u.Request("https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/"+SHA+"/"+p,headers={"User-Agent":"research-script","Accept-Encoding":"gzip"}),timeout=90); b=r.read()
    return gzip.decompress(b) if r.headers.get("Content-Encoding")=="gzip" else b
def fparse(f):
    d=collections.Counter()
    for e,n in re.findall(r"([A-Z][a-z]?)(\d*)",f or ""): d[e]+=int(n or 1)
    return d
def load_compounds():
    """4,096 compounds in order of first appearance; the first non-empty value of each column across the compartments."""
    m=pd.read_csv(io.BytesIO(web("model/metabolites.tsv")),sep="\t",dtype=str,keep_default_na=False)
    y=web("model/Human-GEM.yml").decode(); rec=[]
    for blk in y[y.index("- metabolites:"):y.index("- reactions:")].split("- !!omap")[1:]:
        g=lambda k:(re.search(r"^\s*- "+k+r": (.*)$",blk,re.M) or [None,""])[1].strip().strip('"')
        rec.append((g("id"),g("name"),g("formula"),g("charge")))
    r=pd.DataFrame(rec,columns=["mets","name","formula","charge"]); r=r[r.mets!=""]
    m=m.merge(r,on="mets",how="left",validate="1:1").replace("",np.nan)
    c=m.groupby("metsNoComp",sort=False).first().reset_index().fillna("")
    c["charge"]=pd.to_numeric(c.charge).astype(int); return c
_S=lambda t:[(n,Chem.MolFromSmarts(s),k) for n,s,k in t]
# (name, SMARTS with the proton site first, approximate pKa), strongest acid / strongest base first
ACID=_S([("SO3H","[OX2H1]S(=O)=O",-2),("inorganic HA","[F,Cl,Br,I;H1;D0]",-5),("SeO4H","[OX2H1][Se](=O)=O",1.7),
 ("P-OH","[OX2H1][PX4;!$(P[O-])]",1.5),("As-OH","[OX2H1][As;!$([As][O-])]",2.3),
 ("COOH","[OX2H1]C(=O)[$(C=O),$(C[N+]),$(C[OX2])]",2.8),("COOH","[OX2H1]C(=O)",4.3),
 ("reductone","[OX2H1]C(=C)C(=O)",4.2),("enol","[OX2H1]C=CC=O",5),("HOO","[OX2H1][O;D1]",4.8),
 ("thioacid","[SX2H1]C=O",3.5),("SeH","[Se;H1,H2]",4),("urate NH","[nX3H1]c(=O)[nX3H1]",5.5),
 ("P-OH","[OX2H1][PX4]",6.5),("SeO3H","[OX2H1][Se]=O",2.6),("As-OH","[OX2H1][As]",7),("H2S","[SX2H2]",7),
 ("NH+","[N+;H1,H2,H3,H4]",9.5),("nH+","[n+;H1]",6),("SH","[SX2H1]",8.5),("phenol","[OX2H1]c",9.9),("OH","[OX2;H1,H2]",14)])
BASE=_S([("guanidine","[NX2;H1,H0;!R;!$(N~[!#6;!#1])]=C([NX3])[NX3]",12.5),("amidine","[NX2;H1,H0;!R]=C[NX3]",11.5),
 ("amine","[NX3;!$(N-C=[O,S,N]);!$(N-[a]);!$(N-[!#6;!#1]);!$(N-C=C)]",9.8),
 ("O-","[O-;!$([O-][C,S,P,N+,As]=O);!$([O-][P,As,S])]",9.9),("S-","[S-,Se-]",8.5),
 ("PO3--","[O-]P[O-]",6.5),("imidazole","[nX2]1c[nX3H1]cc1",6.5),("PO-","[O-][PX4]",1.5),("COO-","[O-]C=O",4.3),
 ("aniline","[NX3;H2]-a",4.6),("imine","[NX2]=[CX3]",7),("ring N","[nX2]",5.2),("any O-","[O-]",1)])
FIX={"MAM02441":("[O-]/C=C/C=O","enolate of malondialdehyde"),"MAM02357":("C[C@@H]1O[C@H](O)[C@H](O[C@H]2OC(C(=O)[O-])=C[C@H](O)[C@H]2O)[C@H](O)[C@H]1O","Na+ counterion removed")}
METAL={3,11,12,19,20,25,26,27,28,29,30,42,48,56}
CalcF=RD.CalcMolFormula
def reprotonate(mol,dq):
    """Remove |dq| protons from the strongest acid sites (dq<0) or add them to the strongest bases (dq>0)."""
    m=Chem.RWMol(mol)
    for _ in range(abs(int(dq))):
        hit=next((h for _,p,_k in (ACID if dq<0 else BASE) if (h:=m.GetSubstructMatches(p))),None)
        if hit is None: return None
        rk=list(Chem.CanonicalRankAtoms(m,breakTies=True)); a=m.GetAtomWithIdx(min(hit,key=lambda t:rk[t[0]])[0])
        nh=a.GetTotalNumHs(); s=1 if dq>0 else -1
        a.SetFormalCharge(a.GetFormalCharge()+s); a.SetNumExplicitHs(max(0,nh+s)); a.SetNoImplicit(True)
        try: Chem.SanitizeMol(m)
        except Exception: return None
    return m.GetMol()
def zwitterion(mol):
    """While a strong acid (pKa<=7) and an aliphatic amine/guanidine are both un-ionised, move one proton. Formula and net charge stay."""
    if any(a.GetAtomicNum() in METAL for a in mol.GetAtoms()): return mol,0
    for n in range(20):
        if not(any(k<=7 and nm in("SO3H","P-OH","COOH") and mol.HasSubstructMatch(p) for nm,p,k in ACID) and any(mol.HasSubstructMatch(p) for _,p,_k in BASE[:3])): return mol,n
        a=reprotonate(mol,-1); b=reprotonate(a,1) if a is not None else None
        if b is None: return mol,n
        mol=b
    return mol,20
def structure(smiles,formula,charge):
    """-> (mol in the model's protonation state or as given, class, text of what was done)"""
    if not smiles: return None,"missing",""
    mol=Chem.MolFromSmiles(smiles)
    if mol is None: return None,"unparsable",""
    b=fparse(formula); a=fparse(CalcF(mol)); z=Chem.GetFormalCharge(mol)
    if any(x.GetAtomicNum()==0 for x in mol.GetAtoms()): w,n=zwitterion(mol); return w,"generic",f"zwitterion x{n}" if n else ""
    if "R" in b or "X" in b or not b: return mol,"model formula generic",""
    if a==b and z==charge: w,n=zwitterion(mol); return w,"identical",f"zwitterion x{n}" if n else ""
    ha,hb=a.pop("H",0),b.pop("H",0)
    if a!=b: return mol,"different",""
    if ha-hb==z-charge:
        f=reprotonate(zwitterion(mol)[0],charge-z)
        if f is not None and Chem.GetFormalCharge(f)==charge and fparse(CalcF(f))==fparse(formula): return zwitterion(f)[0],"protons",f"{charge-z:+d} H+"
        return mol,"protons unresolved",""
    return mol,"hydrogens",""
GEOM={0:"none",1:"single atom at origin",2:"ETKDGv3+MMFF94s",3:"ETKDGv3+UFF",4:"ETKDGv3 only"}
def _stereo(m):
    Chem.AssignStereochemistry(m,cleanIt=True,force=True)
    return {a.GetIdx():a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")},{b.GetIdx():str(b.GetStereo()) for b in m.GetBonds() if str(b.GetStereo()) in("STEREOE","STEREOZ")}
def embed(mol,k=1,seed=42,diel=80.,tmax=20):
    """-> (mol with H and conformers, geometry code, converged, stereo kept, energies). '*' becomes a methyl cap only while computing."""
    x=Chem.RWMol(mol); star=[a.GetIdx() for a in x.GetAtoms() if a.GetAtomicNum()==0]
    for i in star:
        A=x.GetAtomWithIdx(i); A.SetAtomicNum(6); A.SetIsotope(0); A.SetFormalCharge(0); A.SetNoImplicit(False)
    try: Chem.SanitizeMol(x)
    except Exception: return mol,0,False,None,[]
    y=Chem.AddHs(x.GetMol())
    if y.GetNumAtoms()==1:
        c=Chem.Conformer(1); c.Set3D(True); y.AddConformer(c); return y,1,True,None,[0.]
    y.RemoveAllConformers()
    ids=[]
    for tr in range(5):
        p=AllChem.ETKDGv3(); p.randomSeed=seed+tr; p.timeout=tmax; p.useRandomCoords=tr>0; p.numThreads=1; p.useMacrocycleTorsions=True
        if tr>=3: p.ignoreSmoothingFailures=True; p.useExpTorsionAnglePrefs=False
        try: ids=[i for i in AllChem.EmbedMultipleConfs(y,k,p) if i>=0]
        except Exception: ids=[]
        if ids: break
    if not ids: return y,0,False,None,[]
    code,conv,en=4,False,[]
    if FF.MMFFHasAllMoleculeParams(y):
        pr=FF.MMFFGetMoleculeProperties(y,"MMFF94s"); pr.SetMMFFDielectricConstant(diel); code=2; mk=lambda i:FF.MMFFGetMoleculeForceField(y,pr,confId=i)
    elif FF.UFFHasAllMoleculeParams(y): code=3; mk=lambda i:FF.UFFGetMoleculeForceField(y,confId=i)
    if code<4:
        conv=True
        for i in ids:
            f=mk(i); f.Initialize(); r=1
            for _ in range(10):
                r=f.Minimize(maxIts=500)
                if r==0: break
            conv&=r==0; en.append(f.CalcEnergy())
    A,B=_stereo(Chem.Mol(y)); w=Chem.Mol(y); Chem.AssignStereochemistryFrom3D(w,confId=ids[0],replaceExistingTags=True); A2,B2=_stereo(w)
    keep=all(A2.get(i)==v for i,v in A.items()) and all(B2.get(i)==v for i,v in B.items())
    for i in star: y.GetAtomWithIdx(i).SetIntProp("star",1)
    return y,code,conv,keep,en
HYB={"SP":1,"SP2":2,"SP3":3,"SP2D":4,"SP3D":5,"SP3D2":6}; CHI={"CHI_TETRAHEDRAL_CW":1,"CHI_TETRAHEDRAL_CCW":2}
BT={"SINGLE":1,"DOUBLE":2,"TRIPLE":3,"AROMATIC":4,"DATIVE":5}; BS={"STEREOZ":1,"STEREOE":2,"STEREOCIS":1,"STEREOTRANS":2}
ATOM=["z","formal_charge","is_aromatic","hybridisation","chirality","num_h","is_cap"]; BOND=["order","stereo","is_conjugated","in_ring"]
_GEN=None
def one(job):
    """One distinct structure -> dict with atoms, bonds, 3D, descriptors, fingerprint."""
    global _GEN; key,mol=job; t=time.time()
    if isinstance(mol,bytes): mol=Chem.Mol(mol)
    o={"key":key}; y,code,conv,keep,en=embed(mol); n=y.GetNumAtoms()
    cap={a.GetIdx() for a in y.GetAtoms() if a.HasProp("star")}; drop={h.GetIdx() for i in cap for h in y.GetAtomWithIdx(i).GetNeighbors() if h.GetAtomicNum()==1}
    ix=[i for i in range(n) if i not in drop]; new={i:j for j,i in enumerate(ix)}
    q=np.full(n,np.nan)
    if FF.MMFFHasAllMoleculeParams(y):
        pr=FF.MMFFGetMoleculeProperties(y,"MMFF94s"); q=np.array([pr.GetMMFFPartialCharge(i) for i in range(n)])
    elif n==1: q=np.array([float(Chem.GetFormalCharge(y))])
    at=[y.GetAtomWithIdx(i) for i in ix]; nb=lambda a:sum(b.GetAtomicNum()==1 for b in a.GetNeighbors())
    o["atom"]=np.array([[0 if a.GetIdx() in cap else a.GetAtomicNum(),a.GetFormalCharge(),a.GetIsAromatic(),HYB.get(str(a.GetHybridization()),0),CHI.get(str(a.GetChiralTag()),0),0 if a.GetIdx() in cap else nb(a)+a.GetTotalNumHs(),a.GetIdx() in cap] for a in at],np.int16).reshape(-1,7)
    o["q"]=q[ix].astype(np.float32); o["pos"]=y.GetConformer().GetPositions()[ix].astype(np.float32) if code else np.full((len(ix),3),np.nan,np.float32)
    bd=[b for b in y.GetBonds() if b.GetBeginAtomIdx() in new and b.GetEndAtomIdx() in new]
    o["bond_index"]=np.array([[new[b.GetBeginAtomIdx()],new[b.GetEndAtomIdx()]] for b in bd],np.int32).reshape(-1,2)
    o["bond"]=np.array([[BT.get(str(b.GetBondType()),0),BS.get(str(b.GetStereo()),0),b.GetIsConjugated(),b.IsInRing()] for b in bd],np.int8).reshape(-1,4)
    gen=bool(cap); o.update(geometry=code,converged=conv,stereo_kept=keep)
    o["smiles"]=Chem.MolToSmiles(mol); o["inchikey"]="" if gen else (inchi.MolToInchiKey(mol) or "")
    try: nm=rdMolStandardize.Uncharger(canonicalOrder=True).uncharge(mol)
    except Exception: nm=mol
    cc=Chem.FindMolChiralCenters(mol,includeUnassigned=True,useLegacyImplementation=False); cc=[a for a in cc if mol.GetAtomWithIdx(a[0]).GetAtomicNum()!=15]
    o["mol_weight"]=Descriptors.MolWt(mol); o["exact_mass"]=Descriptors.ExactMolWt(mol); o["n_carbon_structure"]=sum(a.GetAtomicNum()==6 for a in mol.GetAtoms()); o["n_heavy"]=mol.GetNumHeavyAtoms()
    o["logp_neutral"]=Crippen.MolLogP(nm); o["tpsa"]=RD.CalcTPSA(mol); o["hbd"]=RD.CalcNumHBD(mol); o["hba"]=RD.CalcNumHBA(mol); o["rotatable"]=RD.CalcNumRotatableBonds(mol); o["rings"]=RD.CalcNumRings(mol); o["aromatic_rings"]=RD.CalcNumAromaticRings(mol)
    o["fsp3"]=RD.CalcFractionCSP3(mol); o["stereo_centres"]=len(cc); o["stereo_undefined"]=sum(c[1]=="?" for c in cc); o["structure_charge"]=Chem.GetFormalCharge(mol)
    _GEN=_GEN or FG.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True); o["morgan"]=np.packbits(_GEN.GetFingerprintAsNumPy(mol)>0); o["seconds"]=time.time()-t
    return o
_J="[C:1](=[O:2])[O;-,H1:3]."
JOIN={"cholesterol":_J+"[OX2H1:4][CX4;R:5]>>[C:1](=[O:2])[O:4][C:5]","CoA":_J+"[SX2H1:4]>>[C:1](=[O:2])[S:4]",
 "glycine":_J+"[NX4+,NX3;H2,H3:4][CH2:5][C:6](=[O:7])[O:8]>>[C:1](=[O:2])[NH;+0:4][C:5][C:6](=[O:7])[O:8]",
 "taurine":_J+"[NX4+,NX3;H2,H3:4][CH2:5][CH2:6][S:7]>>[C:1](=[O:2])[NH;+0:4][C:5][C:6][S:7]",
 "L-carnitine":_J+"[OX2H1:4][CX4:5]>>[C:1](=[O:2])[O:4][C:5]"}
def _run(R,ms):
    s=set()
    for p in R.RunReactants(ms):
        try: Chem.SanitizeMol(p[0]); s.add(Chem.MolToSmiles(p[0]))
        except Exception: pass
    return s
def fill_from_reactions(c,mol):
    """Missing esters, thioesters and amides: join the acyl group seen in a reaction of the compound with cholesterol, CoA, glycine,
    taurine or carnitine. Accepted only when formula and charge match the model and the answer is unique."""
    y=web("model/Human-GEM.yml").decode(); by=collections.defaultdict(list)
    for blk in y[y.index("- reactions:"):y.index("- genes:")].split("- !!omap")[1:]:
        q={a[:-1] for a in re.findall(r"- (MAM\w+): -?[\d.eE+-]+",blk)}
        for a in q: by[a].append(q)
    D=c.set_index("metsNoComp"); C={a:fparse(f)["C"] for a,f in zip(c.metsNoComp,c.formula)}; pid={n:c.metsNoComp[(c["name"]==n).to_numpy()].iloc[0] for n in JOIN}
    R={n:AllChem.ReactionFromSmarts(s) for n,s in JOIN.items()}; cut=AllChem.ReactionFromSmarts("[C:1](=[O:2])[S:3][CH2][CH2][NH]C(=O)>>[C:1](=[O:2])[OH]"); acid=Chem.MolFromSmarts("[CX3](=O)[OX1-,OX2H1]")
    out={}
    for a in c.metsNoComp[(c.metSmiles=="").to_numpy()]:
        sol={}; f=D.formula[a]
        if not f or re.search(r"R(?![a-z])|X(?!e)|Y",f): continue
        for b in {b for q in by[a] if len(q)<=14 for b in q if b!=a and b in mol}:
            ac=([mol[b]] if mol[b].HasSubstructMatch(acid) else [])+[Chem.MolFromSmiles(s) for s in _run(cut,(mol[b],))]
            for n in JOIN:
                if b==pid[n] or C[a]<=C[pid[n]]: continue
                for A in ac:
                    for s in _run(R[n],(A,mol[pid[n]])):
                        m,k,_=structure(s,f,D.charge[a])
                        if k in("identical","protons"): sol[Chem.MolToSmiles(m)]=(m,n)
        if len(sol)==1: out[a]=next(iter(sol.values()))
        elif sol: out[a]=(None,"ambiguous")
    return out
SCAL=["mol_weight","exact_mass","n_carbon_structure","n_heavy","logp_neutral","tpsa","hbd","hba","rotatable","rings","aromatic_rings","fsp3","stereo_centres","stereo_undefined","structure_charge"]
def compounds(n_proc=2,extra=None,only=None,progress=False):
    """extra: {metsNoComp:(smiles,source)} found by identifier, used only if formula and charge fit. only: compute 3D for these row numbers.
    -> table (4,096 rows), ragged dict: atom_ptr, bond_ptr, atom[n,7], q[n], pos[n,3], bond_index[m,2] (local), bond[m,4], morgan[4096,256]"""
    c=load_compounds(); mol={}; kl={}; how={}; src={}
    for a,s,f,z in zip(c.metsNoComp,c.metSmiles,c.formula,c.charge):
        sm,why=FIX.get(a,(s,"")); m,k,h=structure(sm,f,z); kl[a],how[a],src[a]=k,why or h,"Human-GEM metSmiles" if s else ""
        if m is not None: mol[a]=m
    good={a:m for a,m in mol.items() if kl[a] in("identical","protons")}; D=c.set_index("metsNoComp")
    for a,(m,n) in fill_from_reactions(c,good).items():
        if m is not None: mol[a],kl[a],how[a],src[a]=m,"filled","acyl + "+n,"model reactions"
    for a,(s,sr) in (extra or {}).items():
        if a in mol or a not in D.index: continue
        m,k,h=structure(s,D.formula[a],D.charge[a])
        if k in("identical","protons"): mol[a],kl[a],how[a],src[a]=m,"filled",h,sr
    c["structure_class"]=c.metsNoComp.map(kl); c["structure_action"]=c.metsNoComp.map(how); c["structure_source"]=c.metsNoComp.map(src).fillna("")
    row=[a for i,a in enumerate(c.metsNoComp) if a in mol and (only is None or i in only)]; key={a:Chem.MolToSmiles(mol[a]) for a in row}
    jobs={key[a]:mol[a].ToBinary() for a in row}; jobs=sorted(jobs.items(),key=lambda t:-len(t[1])); res={}; t=time.time()
    pool=mp.get_context("fork").Pool(n_proc) if n_proc>1 else None
    for o in (pool.imap_unordered(one,jobs,chunksize=2) if pool else map(one,jobs)):
        res[o["key"]]=o
        if progress and len(res)%500==0: print(len(res),"of",len(jobs),round(time.time()-t),"s",flush=True)
    if pool: pool.close(); pool.join()
    O=[res[key[a]] if a in key else None for a in c.metsNoComp]
    for k in ["smiles","inchikey"]: c[k]=[o[k] if o else "" for o in O]
    for k in SCAL+["seconds"]: c[k]=np.array([o[k] if o else np.nan for o in O],np.float64)
    c["geometry"]=np.array([o["geometry"] if o else 0 for o in O],np.int8); c["converged"]=[bool(o and o["converged"]) for o in O]; c["stereo_kept"]=[o["stereo_kept"] if o else None for o in O]
    F=c.formula.map(fparse); c["n_carbon"]=[f["C"] if f else -1 for f in F]; c["formula_generic"]=[bool(not f or "R" in f or "X" in f or "Y" in f) for f in F]
    E={"atom":np.zeros((0,7),np.int16),"q":np.zeros(0,np.float32),"pos":np.zeros((0,3),np.float32),"bond_index":np.zeros((0,2),np.int32),"bond":np.zeros((0,4),np.int8)}
    r={k:np.concatenate([o[k] if o else e for o in O]) for k,e in E.items()}
    for p,k in(("atom_ptr","atom"),("bond_ptr","bond")): r[p]=np.r_[0,np.cumsum([len(o[k]) if o else 0 for o in O])].astype(np.int64)
    r["morgan"]=np.stack([o["morgan"] if o else np.zeros(256,np.uint8) for o in O]); return c,r
def compound_graph(i,c,r):
    """Compound i as torch_geometric Data: z, pos, edge_index (both directions), edge_attr [order,stereo,conjugated,ring], x (7 atom columns), partial_charge."""
    from torch_geometric.data import Data
    a,b=r["atom_ptr"][i:i+2]; p,q=r["bond_ptr"][i:i+2]; at=torch.from_numpy(r["atom"][a:b].astype(np.int64)); e=torch.from_numpy(r["bond_index"][p:q].astype(np.int64)).T.reshape(2,-1); w=torch.from_numpy(r["bond"][p:q].astype(np.float32))
    pc=torch.from_numpy(r["q"][a:b].copy()); ps=torch.from_numpy(r["pos"][a:b].copy())
    return Data(z=at[:,0],pos=ps,x=at,edge_index=torch.cat([e,e.flip(0)],1),edge_attr=torch.cat([w,w]),partial_charge=torch.nan_to_num(pc),partial_charge_mask=~pc.isnan(),
        has_pos=torch.tensor([int(c.geometry.iloc[i])>0]),compound=torch.tensor([i]),num_nodes=len(at))
class DenseRadius(torch.nn.Module):
    """Radius graph without torch_cluster or pyg_lib; for SchNet(interaction_graph=...)."""
    def __init__(s,cutoff=6.): super().__init__(); s.c=cutoff
    def forward(s,pos,batch):
        d=torch.cdist(pos,pos); i,j=((d<s.c)&(batch[:,None]==batch[None])&~torch.eye(len(pos),dtype=torch.bool,device=pos.device)).nonzero().T
        return torch.stack([i,j]),(pos[i]-pos[j]).norm(dim=-1)
def check(c,r,n=32):
    from torch_geometric.nn import SchNet; from torch_geometric.data import Batch
    B=Batch.from_data_list([compound_graph(i,c,r) for i in np.flatnonzero(c.geometry>0)[:n]]); torch.manual_seed(0)
    y=SchNet(32,32,2,20,6.,interaction_graph=DenseRadius(6.))(B.z,B.pos,B.batch); return y.shape,bool(y.isfinite().all())
# c,r=compounds(2,only=set(range(60))); print(check(c,r))   # quick test; compounds(2) computes all (12.7 min with 2 processes)
