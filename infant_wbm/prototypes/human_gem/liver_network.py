# Reference copy of one agent's code, as delivered; it expects the names of lab.py in the same namespace.
# Liver network of Human-GEM 2.1.1 with linear programs only. Needs the lab blocks HGLAB HGMED HGFVA HGCONE HGSAMPLE before it. Reads local files, writes nothing.
# use, inside main():
#   h=load_hg(); keep,I=liver_network(h)                      # extracted liver network, 8,327 reactions
#   trim=only_absent_removed(h,keep,I.score)                  # recommended main instance, 9,651 reactions
#   describe(h,trim,"trimmed"); N,S,ix,B=pair(h,trim); R=sample2(S,*B["PKU"],h.rx[N],seed=1,label="PKU",T=3)
# check: hashlib.sha256(np.packbits(keep).tobytes()).hexdigest()[:16] is 2e476c8deeccfdcb for keep and 4a40aa7a2e1c67d5 for trim
import ast,csv,zipfile
RAW=os.path.expanduser("~/data/pku_infant_wbm/raw/")
# ---- 1. expression -> score of a reaction, as in ftINIT: 5 ln(level/ref) within [-5,10]; OR = max, AND = min; no rule = nan
def hpa_liver(tissue="liver"):
    with zipfile.ZipFile(RAW+"HPA_v26/rna_tissue_consensus.tsv.zip") as z, z.open(z.namelist()[0]) as f:
        r=csv.reader(io.TextIOWrapper(f),delimiter="\t"); H=next(r); a,b,c=H.index("Gene"),H.index("Tissue"),H.index("nTPM"); return {x[a]:float(x[c]) for x in r if x[b]==tissue}
def dev_liver(stages=("infant","toddler","school")):   # E-MTAB-6814, median of the samples, rescaled to TPM
    with open(RAW+"E-MTAB-6814/Human.RPKM.txt") as f:
        H=[x.strip('"') for x in f.readline().split()]; i=[j for j,x in enumerate(H) if x.split(".")[0]=="Liver" and x.split(".")[1] in stages]; g=[];V=[]
        for l in f: p=l.split(); g.append(p[0].strip('"')); V.append([float(p[1+j]) for j in i])
    V=np.array(V); return dict(zip(g,np.median(V/V.sum(0)*1e6,1)))
def rule_level(rule,x):
    def ev(n):
        if isinstance(n,ast.Name): return x.get(n.id)
        v=[a for a in map(ev,n.values) if a is not None]; return None if not v else (max(v) if isinstance(n.op,ast.Or) else min(v))
    return ev(ast.parse(rule.strip(),mode="eval").body) if rule.strip() else None
def scores(h,x,ref=1.0):
    s=np.full(len(h.rx),np.nan)
    for j,g in enumerate(h.gr):
        l=rule_level(g,x)
        if l is not None: s[j]=-5.0 if l<=0 else min(10.0,max(-5.0,5*np.log(l/ref)))
    return s
AAC=set("alanine arginine asparagine aspartate cysteine glutamine glutamate glycine histidine isoleucine leucine lysine methionine metheonine phenylalanine proline serine threonine tryptophan tyrosine valine".split())
AAY={x.lower() for x in "Alanyl Alaninyl Alanine Arginyl Asparaginyl Aspartyl Cystyl Cystinyl Cysteinyl Glutaminyl Glutamyl Glutamatsyl Glycyl Histidyl Histidinyl Isoleucyl Isolecyl Leucyl Lysyl Lysine Methionyl Methioninyl Phenylalanyl Phenylalanine Phenylalaninyl Prolyl Seryl Threonyl Tryptophanyl Tyrosyl Tyrosinyl Valyl".split()}
DRUG="pravastatin gliclazide atorvastatin fluvastatin fluvastain fluvstatin simvastatin cyclosporine acetaminophen cerivastatin tacrolimus ibuprofen lovastatin losartan nifedipine pitavastatin rosuvastatin torasemide midazolam".split()
def universe(h):   # removals of Human-GEM/code/tINIT/prepHumanModelForftINIT.m: drugs, di/tripeptides, duplicate complex I
    nm=[x.lower() for x in h.mn]; drug=np.array([any(d in x for d in DRUG) for x in nm]); pep=np.array([(len(p)>1 and all(q in AAY for q in p[:-1]) and p[-1] in AAC) or "argtyrval" in p for p in (x.split("-") for x in nm)]); A=abs(h.S).tocsr(); u=~(np.asarray(A[np.flatnonzero(drug|pep)].sum(0)).ravel()>0); u[h.ix["MAR13081"]]=False; return u
def spontaneous(h):
    r=csv.DictReader(open(RAW+"Human-GEM/model/reactions.tsv"),delimiter="\t"); s={a["rxns"] for a in r if a["spontaneous"] in ("1","1.0")}; return np.array([x in s for x in h.rx])
# ---- 2. metabolic tasks as linear programs with a closed boundary
class Task: pass
def read_tasks(name="metabolicTasks_Essential"):
    rows=list(csv.reader(open(RAW+f"Human-GEM/data/metabolicTasks/{name}.txt",encoding="utf-8",newline=""),delimiter="\t")); H=[c.strip().upper() for c in rows[0]]; T=[]; g=lambda r,k: r[H.index(k)].strip() if k in H and H.index(k)<len(r) else ""; num=lambda s,d: float(s) if s else d
    for r in rows[1:]:
        if not any(c.strip() for c in r) or r[0].strip(): continue
        if g(r,"ID"): t=Task(); t.id=g(r,"ID"); t.what=g(r,"DESCRIPTION"); t.fail=g(r,"SHOULD FAIL").lower() not in("","0","false","no"); t.i=[];t.o=[];t.e=[];t.c=[]; T.append(t)
        for a,k in ((t.i,"IN"),(t.o,"OUT")):
            if g(r,k): a+=[(m.strip(),num(g(r,k+" LB"),0.0),num(g(r,k+" UB"),1000.0)) for m in g(r,k).split(";") if m.strip()]
        q=g(r,"EQU")
        if q: t.e.append((q,num(g(r,"EQU LB"),-1000.0 if "<=>" in q else 0.0),num(g(r,"EQU UB"),1000.0)))
        if g(r,"CHANGED RXN"): t.c.append((g(r,"CHANGED RXN"),g(r,"CHANGED LB"),g(r,"CHANGED UB")))
    return T
def mk(i,o,what=""): t=Task(); t.id="own"; t.what=what; t.fail=False; t.i=[(x[0],*(x[1:] or (0.0,1000.0))) for x in i]; t.o=[(x[0],*(x[1:] or (0.0,1000.0))) for x in o]; t.e=[]; t.c=[]; return t
GO=[("glucose[e]",),("O2[e]",)]; OUTS=[("H2O[e]",),("CO2[e]",),("urea[e]",),("NH3[e]",),("H+[e]",)]
def pku_tasks():
    P=[("tyrosine[e]","phenylalanine hydroxylation with recycling of BH4"),("phenylpyruvate[e]","phenylpyruvate from phenylalanine"),("Phenyllactate[e]","phenyllactate from phenylalanine"),("2-hydroxyphenylacetate[e]","2-hydroxyphenylacetate from phenylalanine"),("phenylacetate[e]","phenylacetate from phenylalanine"),("phenylacetylglutamine[e]","phenylacetylglutamine from phenylalanine")]; N3=[("NH3[e]",)]
    T=[mk([("phenylalanine[e]",1.0,1.0)]+GO+N3,[(a,1.0,1.0)]+OUTS,b) for a,b in P]
    T.append(mk([("Pi[e]",)]+GO+N3,[("tetrahydrobiopterin[c]",1.0,1000.0)]+OUTS,"BH4 from glucose and ammonia")); T.append(mk([("tyrosine[e]",1.0,1.0)]+GO,[("4-hydroxyphenyllactate[e]",1.0,1.0)]+OUTS,"4-hydroxyphenyllactate from tyrosine")); T.append(mk([("phenylalanine[e]",1.0,1.0),("Pi[e]",)]+GO+N3,OUTS+[("PPi[e]",)],"complete oxidation of phenylalanine")); return T
def secretion_tasks(h):   # secretion has no gene rule in Human-GEM, expression alone never keeps it
    up,_=met_index(h); FOOD=sorted(AAC-{"metheonine"})+["glucose","O2","Pi","sulfate","choline","inositol","linoleate","linolenate","palmitate","oleate","cholesterol"]
    return [mk([(x+"[e]",) for x in FOOD if (x+"[e]").upper() in up],[(p+"[e]",1e-3,1.0)]+OUTS+[("Pi[e]",),("PPi[e]",)],p+" secretion") for p in ("albumin","apoA1","fibrinogen","haptoglobin","prothrombin","VLDL") if (p+"[e]").upper() in up]
def met_index(h):
    if not hasattr(h,"up"):
        h.up={}; h.byc=collections.defaultdict(list)
        for i,(a,b) in enumerate(zip(h.mn,h.mc)): h.up.setdefault(f"{a}[{b}]".upper(),[]).append(i); h.byc[b.upper()].append(i)
    return h.up,h.byc
def task_problem(h,t):
    up,byc=met_index(h); m=h.S.shape[0]; rl=np.zeros(m); ru=np.zeros(m); miss=[]
    for ent,inn in ((t.i,True),(t.o,False)):
        for tok,l,u in sorted(ent,key=lambda x: not x[0].upper().startswith("ALLMETS")):
            k=tok.upper(); allm=k.startswith("ALLMETS"); ids=range(m) if k=="ALLMETS" else byc.get(k[10:-1],[]) if allm else up.get(k,[])
            if not len(ids): miss.append(tok)
            for i in ids:
                if inn: rl[i]=-u; ru[i]=ru[i] if allm else -l
                else: ru[i]=u; rl[i]=l if (l>0 and not allm) else rl[i]
    I=[];J=[];V=[];el=[];eu=[]
    for c,(q,l,u) in enumerate(t.e):
        L_,R_=re.split(r" <=> | => ",q); el.append(l); eu.append(u)
        for side,sg in ((L_,-1.0),(R_,1.0)):
            for w in side.split(" + "):
                w=w.strip(); p=w.split(" ",1); co=1.0
                if len(p)>1 and re.fullmatch(r"[\d.eE+-]+",p[0]): co=float(p[0]); w=p[1].strip()
                if w.upper() not in up: miss.append(w); continue
                I.append(up[w.upper()][0]); J.append(c); V.append(sg*co)
    return rl,ru,sp.csc_matrix((V,(I,J)),shape=(m,len(t.e))),np.array(el),np.array(eu),miss
def lp(A,cost,cl,cu,rl,ru,tl=120.0): return hsolve(A,cost,cl,cu,rl,ru,dict(solver="simplex",time_limit=tl,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
class Checker:
    def __init__(s,h,J=None):
        s.h=h; s.J=np.arange(len(h.rx)) if J is None else np.asarray(J); s.A,s.r,s.c=ruiz(h.S[:,s.J]); s.lo=h.lb[s.J]/s.c; s.up=h.ub[s.J]/s.c; cl=np.isin(s.J,h.ex); s.lo[cl]=0; s.up[cl]=0; s.n=len(s.J); s.pos={h.rx[j]:q for q,j in enumerate(s.J)}
    def solve(s,t,allow=None,cost=None,tl=60.0):
        rl,ru,E,el,eu,miss=task_problem(s.h,t)
        if miss: return "missing",None,miss
        lo,up=s.lo.copy(),s.up.copy()
        for r,a,b in t.c: q=s.pos[r]; lo[q]=float(a)/s.c[q] if a else lo[q]; up[q]=float(b)/s.c[q] if b else up[q]
        if allow is not None: lo[~allow]=0; up[~allow]=0
        RE=sp.diags(s.r)@E; ne=E.shape[1]
        if cost is None: st,x,_=lp(sp.hstack([s.A,RE],format="csc"),np.zeros(s.n+ne),np.r_[lo,el],np.r_[up,eu],s.r*rl,s.r*ru,tl); return st,x[:s.n],miss
        st,x,_=lp(sp.hstack([s.A,-s.A,RE],format="csc"),np.r_[cost,cost,np.zeros(ne)],np.r_[np.maximum(lo,0),np.maximum(-up,0),el],np.r_[np.maximum(up,0),np.maximum(-lo,0),eu],s.r*rl,s.r*ru,tl); return st,x[:s.n]-x[s.n:2*s.n],miss
    def check(s,T,allow=None):   # (task, passes, feasible, solver status)
        out=[]
        for t in T: st,_,m=s.solve(t,allow); f=st=="Optimal"; out.append((t,f!=t.fail,f,st))
        return out
    def fill(s,T,keep,weight,rounds=5,delta=1e-3):   # adds to keep the cheapest reactions that make each task possible
        rep=[]
        for t in T:
            if t.fail or s.solve(t,keep)[0]=="Optimal": continue
            cost=np.where(keep,1e-6,weight); best=None
            for q in range(rounds):
                st,x,_=s.solve(t,None,cost)
                if st!="Optimal": break
                on=(np.abs(x)>1e-9)&~keep; p=float(weight[on].sum())
                if best is None or p<best[0]-1e-9: best=(p,on)
                elif q>1: break
                cost=np.where(keep,1e-6,weight/(np.abs(x)+delta))
            if best is None: rep.append((t,None)); continue
            keep|=best[1]; rep.append((t,int(best[1].sum()) if s.solve(t,keep)[0]=="Optimal" else "added but still not possible"))
        return rep
# ---- 3. flux consistency without a threshold, and the fewest extra reactions for a core
def blocked(S,lb,ub,cols):   # reactions of cols that cannot carry flux: always tight in the scale-free cone, or a zero row of the exact null space
    cols=np.asarray(cols); L=conetight(S[:,cols],lb[cols],ub[cols],verbose=False); dead=np.zeros(len(cols),bool); dead[L.free[L.tight]]=True
    o=build_eq(S[:,cols],lb[cols],ub[cols],None,L=L); dead[L.k[np.diff(sp.csr_matrix(o.N0).indptr)==0]]=True; return cols[dead],L,o
class Fill:   # all core reactions run at |x| >= 1 in their own equilibrated unit; the cost of the others is reweighted (cost/|x|) so that few remain
    def __init__(s,h,alive):
        s.J=np.flatnonzero(alive); A=sp.csc_matrix(h.S)[:,s.J]; A=A[np.flatnonzero(np.diff(sp.csr_matrix(A).indptr)>0)]; s.A,s.r,s.c=ruiz(A); s.n=len(s.J); s.m=s.A.shape[0]; s.up=h.ub[s.J]>0; s.dn=h.lb[s.J]<0; s.AA=sp.hstack([s.A,-s.A],format="csc"); s.lps=0
    def solve(s,sign,cost,box=None,obj=None):
        n=s.n; co=np.r_[cost,cost].astype(float); cl=np.zeros(2*n); cu=np.r_[np.where(s.up,1e30,0.0),np.where(s.dn,1e30,0.0)]; p=np.flatnonzero(sign>0); q=np.flatnonzero(sign<0); cu[n+p]=0; cu[q]=0; cl[p]=1; cl[n+q]=1; A=s.AA; rl=ru=np.zeros(s.m)
        if box is not None:
            b=np.flatnonzero(box); k=len(b); T=sp.csc_matrix((np.r_[np.ones(k),-np.ones(k)],(np.r_[np.arange(k),np.arange(k)],np.r_[b,n+b])),shape=(k,2*n)); A=sp.vstack([A,T],format="csc"); rl=np.r_[rl,-np.ones(k)]; ru=np.r_[ru,np.ones(k)]; co[b]-=obj[b]; co[n+b]+=obj[b]; cu[b]=np.where(s.up[b],2.0,0); cu[n+b]=np.where(s.dn[b],2.0,0)
        st,x,_=lp(A,co,cl,cu,rl,ru); s.lps+=1; return st,x[:n]-x[n:]
    def orient(s,core,cost,rng):
        sign=np.zeros(s.n,int); sign[core&s.up&~s.dn]=1; sign[core&~s.up&s.dn]=-1; left=core&s.up&s.dn; st,y=s.solve(sign,cost); f=left&(np.abs(y)>1e-7); sign[f]=np.sign(y[f]).astype(int); left&=~f; stall=0
        while left.any() and stall<4:
            g=np.zeros(s.n); g[left]=rng.normal(size=int(left.sum()))*1e3; st,y=s.solve(sign,cost,left,g); f=left&(np.abs(y)>1e-6); sign[f]=np.sign(y[f]).astype(int); left&=~f; stall=0 if f.any() else stall+1
        s.left=np.flatnonzero(left); return sign
    def run(s,core,weight,rounds=12,delta=1e-2,seed=0,flips=6):
        rng=np.random.default_rng(seed); w=np.where(core,1e-6,weight); sign=s.orient(core,w,rng); rev=core&s.up&s.dn; best=None; s.hist=[]
        for fl in range(flips+1):
            cost=w.copy(); stall=0; loc=None
            for q in range(rounds):
                st,y=s.solve(sign,cost)
                if st!="Optimal": break
                on=np.abs(y)>1e-9; p=float(weight[on&~core].sum())
                if loc is None or p<loc[0]-1e-9: loc=(p,on.copy(),y.copy()); stall=0
                else: stall+=1
                if stall>=2: break
                cost=np.where(core,1e-6,weight/(np.abs(y)+delta))
            if loc is None: sign=best[3].copy() if best else sign; continue
            s.hist.append(round(loc[0],1))
            if best is None or loc[0]<best[0]-1e-9: best=(*loc,sign.copy())
            if fl<flips:   # let a random third of the reversible core reactions choose their direction again
                sign=best[3].copy(); cand=np.flatnonzero(rev&(sign!=0)); fr=rng.choice(cand,len(cand)//3,replace=False) if len(cand) else cand; sg=sign.copy(); sg[fr]=0; st,y=s.solve(sg,np.where(core,1e-6,weight/(np.abs(best[2])+delta))); new=fr[np.abs(y[fr])>1e-7] if st=="Optimal" else fr[:0]; sg[new]=np.sign(y[new]).astype(int); left=np.zeros(s.n,bool); left[np.setdiff1d(fr,new)]=True; k=0
                while left.any() and k<4: g=np.zeros(s.n); g[left]=1e3*(sign[left]*rng.uniform(.2,1.8,int(left.sum()))); st,y=s.solve(sg,w,left,g); f=left&(np.abs(y)>1e-6); sg[f]=np.sign(y[f]).astype(int); left&=~f; k+=1
                sign=sg
        return best[1]|core
MUST=("MAR03964","MAR13082")   # ATP maintenance and growth have no gene rule: they must be named
def liver_network(h,expr=None,ref=1.0,seed=0,must=MUST,no_gene=2.0,exchange=0.1,flips=6):
    """-> boolean mask over h.rx, info. expr: gene -> TPM (default: liver, HPA consensus nTPM); ref: level that counts as expressed.
    core = reactions with score > 0, plus must. Then the fewest other reactions so that every core reaction can carry flux, then the fewest for the tasks (essential, whole list, phenylalanine, secretion), spontaneous reactions and exchanges of the extracellular metabolites that are left."""
    t0=time.time(); I=NS(); expr=hpa_liver() if expr is None else expr; alive=universe(h); d,_,_=blocked(h.S,h.lb,h.ub,np.flatnonzero(alive)); alive[d]=False; s=scores(h,expr,ref); n=len(h.rx); isex=np.zeros(n,bool); isex[h.ex]=True; F=Fill(h,alive); J=F.J
    core=(s[J]>0)|np.isin(h.rx[J],must); w=np.where(np.isfinite(s[J]),np.maximum(-s[J],0.1),no_gene); w[isex[J]]=exchange; k1=F.run(core,w,seed=seed,flips=flips); k2=k1.copy()
    T=read_tasks("metabolicTasks_Essential")+[t for t in read_tasks("metabolicTasks_Full") if t.id not in("180","239")]+pku_tasks()+secretion_tasks(h); I.added=Checker(h,J).fill(T,k2,np.where(isex[J],1e-6,w))
    for q in np.flatnonzero(k2&np.isin(J,blocked(h.S,h.lb,h.ub,J[k2])[0])):   # a task can end in a product without an exit: give it the cheapest one
        for g in (1,-1):
            if (F.up if g>0 else F.dn)[q]:
                z=np.zeros(F.n,int); z[q]=g; st,y=F.solve(z,np.where(k2,1e-6,w))
                if st=="Optimal": k2|=np.abs(y)>1e-9; break
    keep=np.zeros(n,bool); keep[J[k2]]=True; keep|=spontaneous(h)&alive; A=abs(h.S).tocsr(); exm=h.S.indices[h.S.indptr[h.ex]]; ext=np.array([h.mc[i]=="e" for i in exm]); need=np.isin(np.arange(n),J[k2])
    for _ in range(4):
        n0=int(keep.sum()); touched=np.asarray(A[:,np.flatnonzero(keep&~isex)].sum(1)).ravel()>0; keep[h.ex]=need[h.ex]|(ext&touched[exm]&alive[h.ex]); d,L,o=blocked(h.S,h.lb,h.ub,np.flatnonzero(keep)); keep[d]=False
        if not len(d) or int(keep.sum())==n0: break
    I.score=s; I.alive=alive; I.core=int(core.sum()); I.extra=int((k1&~core).sum()); I.lps=F.lps; I.no_direction=len(F.left); I.lost=[str(x) for x in h.rx[need&~keep]]; I.price=F.hist; I.seconds=time.time()-t0
    say(f"liver network, ref {ref}: {int(keep.sum())} reactions in {I.seconds:.0f}s; core {I.core}, extra for the core {I.extra} (price {I.price}), for {len(I.added)} tasks {sum(a[1] for a in I.added if isinstance(a[1],int))}, not possible {[a[0].what[:40] for a in I.added if not isinstance(a[1],int)]}, lost {I.lost}, core without direction {I.no_direction}, dimension {o.d}"); return keep,I
def only_absent_removed(h,keep,score):   # Human-GEM without drugs, peptides and the reactions whose genes are absent, except those that the liver network needs
    k=universe(h)&~(np.isfinite(score)&(score<=0)&~keep); d,_,_=blocked(h.S,h.lb,h.ub,np.flatnonzero(k)); k[d]=False; return k
def describe(h,keep,name=""):
    N=np.flatnonzero(keep); S=h.S[:,N]; d,L,o=blocked(h.S,h.lb,h.ub,N); ex=np.isin(np.arange(len(h.rx)),h.ex); exact=len(L.k)-exact_rank(S[:,L.k])[0]; lb2,ub2=h.lb.copy(),h.ub.copy(); lb2[h.ex]=ub2[h.ex]=0; dl,_,ol=blocked(h.S,lb2,ub2,N); C=Checker(h); out={}
    for nm,T in (("essential",read_tasks("metabolicTasks_Essential")),("full",read_tasks("metabolicTasks_Full")),("must fail",read_tasks("metabolicTasks_VerifyModel")),("phenylalanine",pku_tasks()),("secretion",secretion_tasks(h))): q=C.check(T,keep); out[nm]=(sum(a[1] for a in q),len(T),[a[0].what[:45] for a in q if not a[1]])
    genes=len({g for j in N for g in re.findall(r"ENSG\d+",h.gr[j])}); say(f"{name}: {len(N)} reactions ({int((keep&ex).sum())} exchanges), {int((np.diff(sp.csr_matrix(S).indptr)>0).sum())} metabolites, {genes} genes, {len(d)} blocked, dimension {o.d} (exact {exact}), loops: {len(np.setdiff1d(N,np.r_[dl,h.ex]))} reactions, dimension {ol.d}; tasks "+", ".join(f"{k} {v[0]}/{v[1]}" for k,v in out.items())+"; missing "+str({k:v[2] for k,v in out.items() if v[2]})); return out
# ---- 4. healthy and PKU problem in the stress medium
def pair(h,keep,frac=.5,atp=1.0,hi=.75,lo=.03):
    lb,ub=medium(h); N=np.flatnonzero(keep); S=h.S[:,N]; S=sp.csc_matrix(S[np.flatnonzero(np.diff(sp.csr_matrix(S).indptr)>0)]); lb,ub=lb[N],ub[N]; ix={h.rx[j]:q for q,j in enumerate(N)}; g,a,p=ix["MAR13082"],ix["MAR03964"],ix["MAR08539"]
    L0=LP(S,lb,ub); lb[g]=frac*L0.opt(g,1)[0]; L0.bound(g,lb[g],ub[g]); lb[a]=atp; L0.bound(a,lb[a],ub[a]); pm=L0.opt(p,1)[0]; H=(lb.copy(),ub.copy()); H[0][p]=hi*pm; K=(lb.copy(),ub.copy()); K[1][p]=lo*pm; return N,S,ix,dict(healthy=H,PKU=K)

