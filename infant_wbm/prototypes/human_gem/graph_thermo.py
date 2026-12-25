"""Thermodynamics of Human-GEM 2.2.0 from the bundled eQuilibrator data. No file is written; the database is opened read-only.
Needs numpy, scipy; rdkit is optional (structure matching and isomer proxies). Ran in 15 s with poc/.venv from infant_wbm:
  S=glob.glob(".venv/lib/python3.12/site-packages")[0]
  C,XC,O,U=thermo(S+"/equilibrator_cache_data/mini_compounds.sqlite",S+"/component_contribution/data/cc_params.npz")
C: one row per compound; XC: one row per compound in a compartment; O: one row per reaction; U: cov(dG)=(S U)(S U)^T"""
import re,io,csv,sys,glob,math,pickle,sqlite3,hashlib,urllib.request as _u
from collections import Counter,defaultdict
import numpy as np, scipy.sparse as sp
SHA="142eb12c093b8c713967de3b3699e7a6d9196f13"
def web(p): return _u.urlopen(_u.Request("https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/"+SHA+"/"+p,headers={"User-Agent":"research-script"}),timeout=90).read()
#            pH, ionic strength M, potential mV relative to cytosol
COND={"c":(7.2,.25,0.),"n":(7.2,.25,0.),"r":(7.2,.25,0.),"m":(8.0,.25,-155.),"x":(7.0,.25,0.),"g":(6.6,.25,0.),"l":(5.0,.25,19.),"e":(7.4,.25,30.),"i":(7.2,.25,0.)}
T0=298.15; R=8.31e-3; RT=R*T0; L10=math.log(10); F=96.485e-3; PMG=3.0     # kJ/mol, kJ/mol/mV
Z=dict(H=1,C=6,N=7,O=8,F=9,Na=11,Mg=12,P=15,S=16,Cl=17,K=19,Ca=20,Mn=25,Fe=26,Co=27,Ni=28,Cu=29,Zn=30,Se=34,Br=35,Mo=42,I=53)
WATER="MAM02040"; PROTON="MAM02039"
COUPLES=({"FAD","FADH2"},{"FMN","FMNH2"},{"ubiquinone","ubiquinol"})
def parse_yaml(t):
    a,b=t.index("- metabolites:\n"),t.index("- reactions:\n"); c=t.index("- genes:\n")
    uq=lambda s:(s[1:-1].replace("''","'").replace('\\"','"') if len(s)>1 and s[0]==s[-1] and s[0] in "'\"" else s)
    M=[]
    for bl in t[a:b].split("  - !!omap\n")[1:]:
        d=dict(re.findall(r"^    - (\w+): (.*)$",bl,re.M)); d={k:uq(v) for k,v in d.items()}
        M.append((d["id"],d.get("name",""),d["compartment"],float(d["charge"]) if d.get("charge") else None,d.get("formula","")))
    X=[]
    for bl in t[b:c].split("  - !!omap\n")[1:]:
        d=dict(re.findall(r"^    - (\w+): (.*)$",bl,re.M)); s={k:float(v) for k,v in re.findall(r"^      - (MAM\w+): (\S+)$",bl,re.M)}
        ss=re.search(r"^    - subsystem:\n((?:      - .*\n)+)",bl,re.M); ss=[uq(x[8:]) for x in ss.group(1).splitlines()] if ss else []
        X.append((d["id"],uq(d.get("name","")),s,float(d["lower_bound"]),float(d["upper_bound"]),";".join(ss)))
    return M,X
def atoms(f):
    if not f or re.search(r"[^A-Za-z0-9]",f): return None
    c=Counter()
    for e,n in re.findall(r"([A-Z][a-z]?)(\d*)",f):
        if e not in Z: return None
        c[e]+=int(n or 1)
    return c
def anyatoms(f):                      # generic formulas too: unknown symbols (R, X) are kept as pseudo elements
    c=Counter()
    for e,n in re.findall(r"([A-Z][a-z]?)(\d*)",f or ""): c[e]+=int(n or 1)
    return c
def neutral(c,z): d=dict(c); d["H"]=d.get("H",0)-z; return tuple(sorted((k,int(v)) for k,v in d.items() if v))
class Eq:
    """Read-only eQuilibrator cache + component-contribution parameters, without its Python classes."""
    NS=(("metMetaNetXID","metanetx.chemical"),("metKEGGID","kegg"),("metChEBIID","chebi"),("metHMDBID","hmdb"),("metLipidMapsID","lipidmaps"),("metBiGGID","bigg.metabolite"),("metSeedID","seed"))
    def __init__(s,db,npz):
        s.c=sqlite3.connect(f"file:{db}?mode=ro&immutable=1",uri=True); s.reg=dict(s.c.execute("select namespace,id from registries"))
        z=np.load(npz,allow_pickle=True)
        d=dict(zip([str(x) for x in z["dimensions_index"]],z["dimensions_values"][:,0])); s.Nc,s.Ng=int(d["Nc"]),int(d["Ng"])
        s.train={int(c):i for i,c in enumerate(z["train_G_index"])}; G=z["train_G_values"].astype(float); g=s.Ng
        mse=dict(zip([str(x) for x in z["MSE_index"]],z["MSE_values"][:,0])); s.mse=mse
        s.mu=np.r_[z["dG0_cc"],z["dG0_gc"][:g]]
        Lr=np.hstack([z["inv_S"]@z["P_R_rc"],np.zeros((z["inv_S"].shape[0],g))]); Lg=np.hstack([z["inv_GS"]@G.T@z["P_N_rc"],z["inv_GS"][:,:g]])
        C=mse["rc"]*Lr.T@Lr+mse["gc"]*Lg.T@Lg; w,V=np.linalg.eigh(C); k=w>1e-9*w.max(); s.Lc=(V[:,k]*np.sqrt(w[k])).T
        Li=np.hstack([z["P_N_gc"]@G.T,z["P_N_gc"][:,:g]]); q,r=np.linalg.qr(Li); s.Li=r
    def acc(s,ns,a):
        if ns=="chebi" and not a.startswith("CHEBI:"): a="CHEBI:"+a
        L=[a]
        if ns=="hmdb": L=[a,"HMDB%05d"%int(re.sub(r"\D","",a))]
        for x in L:
            for (c,) in s.c.execute("select compound_id from compound_identifiers where accession=? and registry_id=?",(x,s.reg[ns])): yield c
    def row(s,i):
        r=s.c.execute("select id,inchi_key,inchi,smiles,atom_bag,dissociation_constants,group_vector from compounds where id=?",(i,)).fetchone()
        ab=pickle.loads(r[4]) if r[4] else None; pk=pickle.loads(r[5]) if r[5] else None; gv=pickle.loads(r[6]) if r[6] else None
        ab=dict(ab) if ab else None; nt=None
        if ab and "e-" in ab and all(e in Z or e=="e-" for e in ab):
            e=ab.pop("e-"); nt=neutral(Counter(ab),sum(Z[k]*v for k,v in ab.items())-e)
        return dict(id=r[0],key=r[1],inchi=r[2],smiles=r[3],neutral=nt,pka=list(pk) if pk else [],gv=gv)
    def ms(s,i): return np.array(s.c.execute("select charge,number_protons,number_magnesiums,ddg_over_rt,is_major from compound_microspecies where compound_id=?",(i,)).fetchall(),float).reshape(-1,5)
    def vec(s,r):
        x=np.zeros(s.Nc+s.Ng)
        if r["id"] in s.train: x[s.train[r["id"]]]=1; return x,"measured"
        if r["gv"]: x[s.Nc:]=r["gv"]; return x,"group"
        return None,"none"
def transform(ms,pH,I,pMg=PMG,T=T0):
    """Legendre transform (kJ/mol) and mean bound H+, Mg2+, charge at a condition; ms rows: z, nH, nMg, ddG/RT."""
    rt=R*T; q=math.sqrt(I); al=9.20483e-3*T-1.284668e-5*T*T+4.95199e-8*T**3; dh=al/(1/q+1.6)
    gmg=T/T0*-455.3+(1-T/T0)*-467.0; z,h,m,g=ms[:,0],ms[:,1],ms[:,2],ms[:,3]
    a=-(g*T0/T+(h*rt*L10*pH+m*(rt*L10*pMg-gmg)-dh*(z*z-h-4*m))/rt); k=a.max(); w=np.exp(a-k); s=w.sum(); w=w/s
    return -rt*(k+math.log(s)),w@h,w@m,w@z
def matcher(eq,M,ann,rd=True,proxy=True):
    """one eQuilibrator compound per molecule: cross-reference, InChI, InChIKey, connectivity, exact name, isomer proxy; formula and charge must agree"""
    Chem=None
    if rd:
        try:
            from rdkit import Chem,RDLogger,DataStructs; from rdkit.Chem import rdFingerprintGenerator as fg; RDLogger.DisableLog("rdApp.*"); gen=fg.GetMorganGenerator(radius=2,fpSize=2048)
        except ImportError: Chem=None
    rows={}; out={}
    def row(i):
        if i not in rows:
            r=eq.row(i); r["ms"]=eq.ms(i); r["x"],r["how"]=eq.vec(r); rows[i]=r
        return rows[i]
    syn=defaultdict(set); want_names={m[1].lower() for m in M}
    for c,a in eq.c.execute("select compound_id,accession from compound_identifiers where registry_id=?",(eq.reg["synonyms"],)):
        for n in a.lower().split("|"):
            if n in want_names: syn[n].add(c)
    base={}
    for m in M: base.setdefault(m[0][:-1],m)
    for b,m in base.items():
        a=atoms(m[4]); q=ann.get(m[0],{})
        if a is None: out[b]=(None,"generic formula",0.); continue
        w=neutral(a,m[3]); mol=None; best=(None,"no match",0.)
        if Chem:
            try: mol=Chem.MolFromInchi(q["metInChI"]) if q.get("metInChI") else (Chem.MolFromSmiles(q["metSmiles"]) if q.get("metSmiles") else None)
            except Exception: mol=None
        def cand():
            for k,ns in Eq.NS:
                for v in (q.get(k) or "").split(";"):
                    if v.strip():
                        for c in eq.acc(ns,v.strip()): yield c,"xref:"+ns
            if q.get("metInChI"):
                for (c,) in eq.c.execute("select id from compounds where inchi=?",(q["metInChI"],)): yield c,"inchi"
            if mol is not None:
                try: k=Chem.MolToInchiKey(mol)
                except Exception: k=""
                if k:
                    for (c,) in eq.c.execute("select id from compounds where inchi_key=?",(k,)): yield c,"inchikey"
                    for (c,) in eq.c.execute("select id from compounds where inchi_key>=? and inchi_key<?",(k[:14],k[:14]+"~")): yield c,"connectivity"
            for c in sorted(syn.get(m[1].lower(),())): yield c,"name"
        for c,h in cand():
            # never swap a known but undecomposable molecule for an isomer (quinonoid dihydrobiopterin)
            if best[1]=="in database, not decomposable" and h in ("name","connectivity"): continue
            r=row(c)
            if r["neutral"]!=w:
                if best[0] is None: best=(None,"formula differs",0.)
                continue
            if r["x"] is not None and len(r["ms"]): best=(c,h,1.); break
            if best[0] is None: best=(None,"in database, not decomposable",0.)
        out[b]=best+(mol,w) if best[0] is None else best
    if Chem and proxy:
        need=defaultdict(list)
        for b,v in out.items():
            if len(v)==5 and v[3] is not None and v[1]!="in database, not decomposable": need[v[4]].append(b)
        idx=defaultdict(list)
        if need:
            for i,ab,inc,gv in eq.c.execute("select id,atom_bag,inchi,group_vector from compounds where atom_bag is not null and group_vector is not null and inchi is not null"):
                if not pickle.loads(gv): continue
                ab=dict(pickle.loads(ab)); e=ab.pop("e-",None)
                if e is None or any(k not in Z for k in ab): continue
                n=neutral(Counter(ab),sum(Z[k]*v for k,v in ab.items())-e)
                if n in need: idx[n].append((i,inc))
        for n,B in need.items():
            fp=[(i,gen.GetFingerprint(x)) for i,x in ((i,Chem.MolFromInchi(s)) for i,s in idx.get(n,())[:400]) if x is not None]
            for b in B:
                f=gen.GetFingerprint(out[b][3]); s=max(((DataStructs.TanimotoSimilarity(f,g),i) for i,g in fp),default=(0,None))
                if s[0]>=.9 and len(row(s[1])["ms"]) and row(s[1])["x"] is not None: out[b]=(s[1],"proxy",s[0])
    return {b:v[:3] for b,v in out.items()},rows
def thermo(db,npz,crange=(1e-6,1e-2),conc=None,rd=True,proxy=True,cond=COND):
    """-> compounds, cxc (molecule in a compartment), reactions (lists of dicts) and U (molecule x k): cov(dG)=(S U)(S U)^T
    conc: optional {metabolite id: (min,max) in M} that replaces the default range"""
    M,X=parse_yaml(web("model/Human-GEM.yml").decode()); ann={r["mets"]:r for r in csv.DictReader(io.StringIO(web("model/metabolites.tsv").decode()),delimiter="\t")}
    eq=Eq(db,npz); hit,rows=matcher(eq,M,ann,rd,proxy); md={m[0]:m for m in M}
    B=list(dict.fromkeys(m[0][:-1] for m in M)); bi={b:k for k,b in enumerate(B)}; XX=np.zeros((len(B),eq.Nc+eq.Ng)); known=np.zeros(len(B),bool); C=[]
    first={}
    for m in M: first.setdefault(m[0][:-1],m)
    for k,b in enumerate(B):
        c,h,s=hit[b]; m=first[b]; r=rows.get(c); known[k]=c is not None
        d=dict(compound=b,name=m[1],eq_id=c,match=h,similarity=s)
        if r:
            XX[k]=r["x"]; maj=r["ms"][r["ms"][:,4]>0][0] if (r["ms"][:,4]>0).any() else [np.nan]*5
            d.update(basis=r["how"],dGf0=float(eq.mu@r["x"]),sd=float(np.linalg.norm(eq.Lc@r["x"])),unspanned=float(np.linalg.norm(eq.Li@r["x"])),pka=r["pka"],n_microspecies=len(r["ms"]),z_major_pH7=maj[0],nH_major_pH7=maj[1],inchi_key=r["key"])
        C.append(d)
    xc={}
    for m in M:
        b,k=m[0][:-1],m[2]; pH,I,psi=cond[k]; r=rows.get(hit[b][0]); q=anyatoms(m[4])["H"]
        ms=r["ms"] if r else np.array([[m[3],q,0,0,1.]])     # unmatched: the single microspecies of the model (only used when it cancels)
        tr=transform(ms,pH,I); xc[m[0]]=dict(metabolite=m[0],transform=tr[0],nH=tr[1],nMg=tr[2],z=tr[3],dGf_prime=(float(eq.mu@r["x"])+tr[0]) if r else None,model_z=m[3],model_nH=q)
    MU=XX@eq.mu; UU=XX@eq.Lc.T; UI=XX@eq.Li.T; out=[]; cr=conc or {}
    for rid,name,s,lb,ub,ss in X:
        d=dict(reaction=rid,name=name,subsystem=ss,lb=lb,ub=ub); out.append(d)
        chem={m:v for m,v in s.items() if m[:-1]!=PROTON}; comps=sorted({m[-1] for m in s}); net=Counter()
        for m,v in chem.items(): net[m[:-1]]+=v
        moved=[b for b,n in Counter(m[:-1] for m in s).items() if n>1]; pure=all(abs(v)<1e-9 for v in net.values())
        d["type"]="boundary" if len(s)<2 else ("chemical" if len(comps)==1 else ("transport" if pure else ("transport_coupled" if moved else "multi_compartment")))
        el=Counter(); ch=0.; nh=Counter(); qk=Counter(); gen=False
        for m,v in s.items():
            z=md[m][3]; f=anyatoms(md[m][4]); gen|=atoms(md[m][4]) is None
            for e,n in f.items(): el[e]+=n*v
            ch+=z*v; nh[m[-1]]+=f["H"]*v; qk[m[-1]]+=z*v
        tol=1e-6*max(1,max(abs(v) for v in s.values())); heavy=all(abs(v)<tol for e,v in el.items() if e!="H"); hb=abs(el["H"])<tol; elec=abs(ch-el["H"])<tol
        d.update(compartments="".join(comps),mass_balanced=heavy and hb and abs(ch)<tol,generic=gen,hash=hashlib.sha1(";".join(f"{m}:{s[m]:g}" for m in sorted(s)).encode()).hexdigest()[:10])
        nm={md[m][1] for m in s}; d["bound_couple"]=any(c<=nm for c in COUPLES)
        d["proxy"]=any(hit[b][1]=="proxy" for b in net if abs(net[b])>1e-9)
        why=None
        if len(s)<2 or not chem and len(comps)<2: why="boundary"
        elif not heavy or not elec or (len(comps)>1 and not hb): why="not balanced"
        else:
            miss=[b for b,v in net.items() if abs(v)>1e-9 and not known[bi[b]]]
            if miss: why="unmatched"; d["missing"]=";".join(miss)
        d["skipped"]=why
        if why: continue
        ix=np.array([bi[b] for b in net],int); v=np.array(list(net.values()),float); u=v@UU[ix]; inf=np.linalg.norm(v@UI[ix])
        if inf>1e-6: d["skipped"]="outside group contribution"; continue
        # dG = sum nu*dGf'(pH_k) - RT ln10 sum_k pH_k H_k + F sum_k psi_k Q_k ; H_k, Q_k: hydrogen and charge that appear in compartment k
        g0=float(v@MU[ix])+sum(c*xc[m]["transform"] for m,c in chem.items())
        gp=-RT*L10*sum(cond[k][0]*n for k,n in nh.items()) if len(comps)>1 else 0.; ge=F*sum(cond[k][2]*n for k,n in qk.items()) if len(comps)>1 else 0.
        w={m:c for m,c in chem.items() if m[:-1]!=WATER}; n=sum(w.values()); sd=float(np.linalg.norm(u)); G=g0+gp+ge; Gm=G+RT*math.log(1e-3)*n
        rng=lambda m:cr.get(m,crange); N=sum(abs(c) for c in w.values())
        lo=G+RT*sum(c*math.log(rng(m)[0 if c>0 else 1]) for m,c in w.items()); hi=G+RT*sum(c*math.log(rng(m)[1 if c>0 else 0]) for m,c in w.items())
        d.update(dG0=G,dG_proton=gp,dG_electric=ge,charge_moved={k:q for k,q in qk.items() if abs(q)>1e-9} if len(comps)>1 else {},dGm=Gm,sd=sd,log10_Keq=-G/(RT*L10),ln_gamma=2/N*Gm/RT if N else None,dG_min=lo-1.96*sd,dG_max=hi+1.96*sd,
          basis="exact" if sd<1e-6 and pure else ("group" if any(rows[hit[b][0]]["how"]=="group" for b in net if abs(net[b])>1e-9) else "measured"))
    return C,list(xc.values()),out,UU
# Direction test: decided backward if dG_min>0.5, forward if dG_max<-0.5 (the 0.5 kJ/mol band keeps water transport, dG = 0, undecided).
# Do not use rows with bound_couple, proxy, or listed in reversibilityExceptions.tsv to set directions; mask release rows with sd>100.
