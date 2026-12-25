"""HepG2 cell from its measured growth and exchanges: the range of PAH that the data force, then healthy and PKU draws with the old sampler. Kept as written."""
globals().update({k:v for k,v in vars(__import__("lab")).items() if not k.startswith("__")})
# Tested with HGLAB HGMED HGCONE HGSAMPLE loaded and 3 threads; about 3.5 minutes. Reads two public files into memory, writes nothing.
import urllib.request
from scipy.sparse.linalg import splu
GEM22="https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/v2.2.0/model/Human-GEM.mat"  # CC-BY-4.0
HEPG2="https://raw.githubusercontent.com/SysBioChalmers/LiverCellMetabolismSimulation/HEAD/confidenceIntervalls/output/pooledData/hepg2-%s.tsv"  # MIT; doi 10.1073/pnas.1919250117
def web(u): return urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Mozilla/5.0 generic-research-client"}),timeout=120).read()
def load_gem(src):
    "same object as load_hg(), from any Human-GEM .mat (path or bytes in memory)"
    m=load_mat_model(src); h=HG(); h.S=sp.csc_matrix(m.S); h.lb=np.asarray(m.lb,float).copy(); h.ub=np.asarray(m.ub,float).copy(); h.rx=np.array(m.rxns); h.ix={r:i for i,r in enumerate(m.rxns)}
    h.nm=m.str_field("rxnNames"); h.mn=m.str_field("metNames"); cs=m.str_field("comps"); cp=np.asarray(m.fields["metComps"]).ravel().astype(int); h.mc=[cs[c-1] for c in cp]; h.gr=m.str_field("grRules"); h.ss=np.array(m.str_field("subSystems"))
    h.mi={(a,b):i for i,(a,b) in enumerate(zip(h.mn,h.mc))}; h.ex=np.flatnonzero(np.diff(h.S.indptr)==1); h.exof={h.S.indices[h.S.indptr[j]]:j for j in h.ex}; h.EX=lambda name,c="e":h.exof[h.mi[(name,c)]]; return h
def loops(h,lb,ub,seed=0):
    "reactions that can carry flux with every exchange closed (internal loops) and the dimension of that set"
    l=np.where(lb<0,-1000.,0.); u=np.where(ub>0,1000.,0.); l[h.ex]=u[h.ex]=0; L=conetight(h.S,l,u,verbose=False); k=L.k
    if len(k)==0: return k,0
    Q=sp.csr_matrix(h.S[:,k]); Q=sp.csc_matrix(Q[np.flatnonzero(np.diff(Q.indptr))]); A0,r,c=ruiz(Q); m,n=A0.shape; K=sp.bmat([[sp.identity(n),A0.T],[A0,-1e-11*sp.identity(m)]],format="csc")
    x=splu(K).solve(np.r_[np.random.default_rng(seed).normal(size=n),np.zeros(m)])[:n]; return k[np.abs(x)>1e-6],len(k)-exact_rank(Q)[0]
def loopfree(h,lb,ub,keep=(),seed=5,T=3):
    """convex, loop-free part of {S v=0, lb<=v<=ub}. (1) reference flux; (2) least total flux with the same exchanges: no loop; (3) potentials mu (linear program) for which every loop reaction in use runs downhill;
    (4) each reversible loop reaction keeps only its downhill direction, one-way loop reactions that would run uphill close: no loop can remain, because driving forces add up to zero around a loop; (5) every direction that reopens no loop is given back."""
    S=h.S; m,n=S.shape; J,dJ=loops(h,lb,ub); inJ=np.zeros(n,bool); inJ[J]=True; L=conetight(S,lb,ub,verbose=False); X=optima(S,lb,ub,L,48,np.random.default_rng(seed),T); vi=np.where(lb==ub,lb,0.0); vi[L.free]=L.v0; vr=.5*X.mean(0)+.5*vi
    it=np.setdiff1d(np.arange(n),h.ex); fx=np.zeros(n,bool); fx[list(keep)]=True; li=np.where(fx[it],vr[it],lb[it]); ui=np.where(fx[it],vr[it],ub[it]); Si=S[:,it]; rhs=-(S[:,h.ex]@vr[h.ex]); A0,r,c=ruiz(sp.hstack([Si,-Si],format="csc"))
    st,x,_=hsolve(A0,c*1.0,np.r_[np.maximum(li,0),np.maximum(-ui,0)]/c,np.r_[np.maximum(ui,0),np.maximum(-li,0)]/c,r*rhs-1e-10,r*rhs+1e-10,dict(solver="ipm",run_crossover="on",time_limit=200.0)); x=x*c; vs=vr.copy(); vs[it]=x[:len(it)]-x[len(it):]; act=np.abs(vs)>1e-9
    rev=(lb<0)&(ub>0); sg=np.where(ub<=0,-1.0,1.0); sg=np.where(rev&act,np.sign(vs),sg); hard=inJ&act; cols=np.flatnonzero(inJ&(act|~rev)); rows=np.unique(S[:,J].indices); D=sp.diags(-sg[cols])@sp.csc_matrix((S[:,cols].T.tocsr())[:,rows]); q=len(cols); p=len(rows)
    s2,x,_=hsolve(sp.hstack([D,sp.identity(q)],format="csc"),np.r_[np.zeros(p),np.where(hard[cols],100.0,1.0)],np.r_[np.full(p,-1e4),np.zeros(q)],np.r_[np.full(p,1e4),np.full(q,1e30)],np.ones(q),np.full(q,1e30),dict(solver="ipm",run_crossover="off",time_limit=200.0))
    mu=np.zeros(m); mu[rows]=x[:p]; d=-(S.T@mu); l2,u2=lb.copy(),ub.copy(); F=[]
    for j in J:
        if rev[j] and d[j]>0: l2[j]=0; F.append(j)
        elif rev[j]: u2[j]=0; F.append(j)
        elif sg[j]*d[j]<=0: l2[j]=u2[j]=0; F.append(j)
    SJ=sp.csc_matrix(sp.csr_matrix(S[:,J])[rows]); pos={j:i for i,j in enumerate(J)}; bl=np.where(l2[J]<0,-1.,0.); bu=np.where(u2[J]>0,1.,0.); Q=LP(SJ,bl,bu); back=0
    for j in np.random.default_rng(seed).permutation(F):
        i=pos[j]; a,b=(-1. if lb[j]<0 else 0.),(1. if ub[j]>0 else 0.); Q.bound(i,a,b)
        if all(not w or s*Q.opt(i,s)[0]<=1e-7 for s,w in ((-1,a<bl[i]),(1,b>bu[i]))): bl[i],bu[i]=a,b; l2[j],u2[j]=lb[j],ub[j]; back+=1
        else: Q.bound(i,bl[i],bu[i])
    ch=[j for j in F if (l2[j],u2[j])!=(lb[j],ub[j])]; say(f"loop-free set (seed {seed}): {st}/{s2}; loops {len(J)} reactions, dimension {dJ} -> {loops(h,l2,u2)[1]}; held to one direction {sum(1 for j in ch if rev[j])}, closed {sum(1 for j in ch if not rev[j])}, given back {back}"); return l2,u2
REDOX=[([("NADPH",c),("NAD+",c)],[("NADH",c),("NADP+",c)]) for c in "cmxr"]
def with_downhill(h,lb,ub,rules=REDOX):
    "adds one-way helper reactions that state a known driving force (NADPH + NAD+ => NADH + NADP+): a free route the other way then closes a loop, and loopfree() removes it"
    C=np.zeros((h.S.shape[0],len(rules)))
    for i,(sub,prod) in enumerate(rules):
        for a in sub: C[h.mi[a],i]-=1
        for a in prod: C[h.mi[a],i]+=1
    q=HG(); q.__dict__.update(h.__dict__); k=len(rules); q.S=sp.csc_matrix(sp.hstack([h.S,sp.csc_matrix(C)])); return q,np.r_[lb,np.zeros(k)],np.r_[ub,np.full(k,1000.)]
DEVEL_REMOVED="03120 03167 03168 03255 04007 04063 04552 04553 06456 06457 06458 06459 06460 06461 06605 06606 06607 06608 07627 07781 07898 07900 08619 09156 09173 09183 09184 09187 09450 09456 09457 09461 09642 09691 09820 09822 09827 09829 09834 09836 09837 09840 09841 09842 09845 09849 09850 09860 09862 09864 09866 09867 09927 10396 10441 11319 11349 11905 11906 12125".split()  # gone from the develop branch after 2.2.0 (pull requests 1206, 1207)
ONEWAY={"MAR04165":(0,1000),"MAR03925":(0,1000),"MAR04523":(0,1000),"MAR04686":(-1000,0),"MAR05303":(0,1000)}
def refine(h):
    "the corrections of Human-GEM 2.2.0 adopted here"
    for r in DEVEL_REMOVED: h.lb[h.ix["MAR"+r]]=h.ub[h.ix["MAR"+r]]=0
    for r,(a,b) in ONEWAY.items(): h.lb[h.ix[r]],h.ub[h.ix[r]]=a,b
    return h
def hepg2(cond="6"):
    "measured exchange rates of HepG2 cells: name -> (best estimate, low, high), mmol/gDW/h (95 % intervals), growth in 1/h"
    D={}
    for l in web(HEPG2%cond).decode().strip().split("\n")[1:]: a,f,x,y=l.split("\t"); a=a.replace("[s]",""); s=1.0 if a=="biomass" else 1e-3; D[a]=(float(f)*s,min(float(x),float(y))*s,max(float(x),float(y))*s)
    return D
def cellbounds(h,cond="6",o2=0.5,atp=1.0):
    "measured HepG2 intervals as bounds; every other uptake closed except vitamins, essential fats, water, phosphate, sulfate, iron; o2 = cap of O2 uptake, atp = maintenance (mmol/gDW/h)"
    D=hepg2(cond); lb,ub=h.lb.copy(),h.ub.copy(); lb[h.ex]=0
    for a in VIT: lb[h.EX(a)]=-0.01
    for a in FREE: lb[h.EX(a)]=-10.0
    lb[h.EX("O2")]=-o2; ub[h.EX("hydroxide")]=0; lb[h.ix["MAR03964"]]=atp
    for a,(f,x,y) in D.items(): j=h.ix["MAR13082"] if a=="biomass" else h.EX(a); lb[j],ub[j]=x,y
    return lb,ub,D
def closest(h,l,u,D,f=None):
    "feasible flux vector closest to the measured rates f (default: best estimates): first the smallest largest distance t (in half-widths of the 95 % intervals), then the smallest sum of distances"
    J=np.array([h.ix["MAR13082"] if a=="biomass" else h.EX(a) for a in D]); F=np.array([D[a][0] for a in D]) if f is None else np.asarray(f,float); w=np.array([(D[a][2]-D[a][1])/2 for a in D]); m,n=h.S.shape; k=len(J); E=sp.csc_matrix((1/w,(np.arange(k),J)),shape=(k,n))
    def lp(B,cap):
        q=B.shape[1]; A0,r,c=ruiz(sp.bmat([[h.S,None],[E,-B],[E,B]],format="csc")); lo=np.r_[np.zeros(m),np.full(k,-1e30),F/w]; hi=np.r_[np.zeros(m),F/w,np.full(k,1e30)]
        st,x,_=hsolve(A0,np.r_[np.zeros(n),np.ones(q)]*c,np.r_[l,np.zeros(q)]/c,np.r_[u,np.full(q,cap)]/c,np.where(lo>-1e29,lo*r,lo),np.where(hi<1e29,hi*r,hi),dict(solver="ipm",run_crossover="on",time_limit=200.0)); return st,x*c
    st,x=lp(sp.csc_matrix(np.ones((k,1))),1e3); t=float(x[n]); s2,x=lp(sp.identity(k,format="csc"),1.001*t+1e-6); return f"{st}/{s2}",J,w,x[:n],t
def at_rates(h,l,u,D,f=None,width=.02):
    "a slice: every measured rate held within +- width half-widths of the closest feasible value, so the volume can no longer push growth and uptakes to the walls"
    st,J,w,v,t=closest(h,l,u,D,f); a,b=l.copy(),u.copy(); a[J]=np.maximum(l[J],v[J]-width*w); b[J]=np.minimum(u[J],v[J]+width*w); F=np.array([D[x][0] for x in D]) if f is None else f; e=np.abs(v[J]-F)/w; say(f"closest feasible rates {st}: largest distance {t:.3f} half-widths, {(e<.01).sum()} of {len(J)} rates met"); return a,b
def table(R,l,u,h):
    big=np.abs(R.out).max((0,1))>1e-9; med=np.median(np.abs(R.v),1); print(f"   dimension {R.ok['dim']}; {int(big.sum())} groups with flux: ESS min {R.e[big].min():.0f} of {R.v.shape[1]}, R-hat max {R.r[big].max():.4f}; balance {R.ok['balance']:.1e}, violation {R.ok['violation']:.1e}; median |flux| > 10: {int((med>10).sum())}; largest |flux| in any draw {np.abs(R.v).max():.3g}")
    W={"growth (1/1000h)":h.ix["MAR13082"],"ATP hydrolysis":h.ix["MAR03964"],"PAH":h.ix["MAR08539"],"glucose":h.EX("glucose"),"lactate":h.EX("L-lactate"),"O2":h.EX("O2"),"phenylalanine":h.EX("phenylalanine"),"tyrosine":h.EX("tyrosine"),"phenylpyruvate":h.ix["MAR11438"],"phenyllactate":h.ix["MAR10440"],"phenylacetate":h.ix["MAR10439"],"phenylacetylgln":h.ix["MAR09391"],"2-OH-phenylacetate":h.ix["MAR11440"]}
    for a,j in W.items(): q=np.percentile(R.v[j],[5,50,95])*1000; print(f"      {a:18s} 5/50/95 % {q[0]:10.3f} {q[1]:10.3f} {q[2]:10.3f}  bounds [{1000*l[j]:.4g}, {1000*u[j]:.4g}] umol/gDW/h")
def main(seed=23,o2=0.5):
    h=refine(load_gem(io.BytesIO(web(GEM22)))); S=h.S; n=S.shape[1]; bm,pah,atp=h.ix["MAR13082"],h.ix["MAR08539"],h.ix["MAR03964"]; ty,ph=h.EX("tyrosine"),h.EX("phenylalanine"); lb,ub,D=cellbounds(h,o2=o2); wide=lb.copy(); wide[ty]=D["phenylalanine"][1]  # PKU cells may import as much tyrosine as phenylalanine
    l2,u2=(x[:n] for x in loopfree(*with_downhill(h,wide,ub),keep=[bm,atp,pah],seed=seed)); hl=l2.copy(); hl[ty]=lb[ty]; a,b=at_rates(h,hl,u2,D); L0=LP(S,a,b); print("   PAH range forced by the data",[round(1000*float(L0.opt(pah,s)[0]),3) for s in (-1,1)],"umol/gDW/h; O2 needed",round(-float(L0.opt(h.EX("O2"),1)[0]),4)); M={}
    for tag in ("healthy","PKU"):
        l,u=a.copy(),b.copy()
        if tag=="PKU": u[pah]=.03*float(np.median(M["healthy"][pah])); l[ph],u[ph]=l2[ph],u2[ph]; l[ty],u[ty]=wide[ty],u2[ty]
        R=sample2(S,l,u,h.rx,seed=1,label=tag,T=3,slow=False); table(R,l,u,h); M[tag]=R.v.astype(np.float32)
    return h,M
if __name__=="__main__": main()
