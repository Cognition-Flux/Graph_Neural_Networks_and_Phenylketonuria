"""Working library of the planning session (2026-12-25), kept as written: loading, corrections, liver bounds, virtual people, first sampler, loop removal.
One flat namespace: never assign its short global names from outside. `conetight` and `sample2` are superseded by `prep` and `sample3` in prep_fixed.py."""
import sys,os,io,json,re,time,subprocess,ctypes,threading,collections,numpy as np
# ---- sampler library, C++ kernel, compiled helpers
if __spec__: __spec__._initializing=False          # numba compiles in threads below; without this they wait for the import lock of this module and never return
import sys,os,io,json,time,subprocess,ctypes,threading,numpy as np
from lab_blocks import get as _get
exec(_get('ALL')); _k="np.round(np.log(np.abs(dt/dt[0])),7).tobytes()"; assert _new.count(_k)==1; _new=_new.replace(_k,"(np.round(np.log(np.abs(dt/dt[0])),7)+0.0).tobytes()")
exec(_get('ELIM2')); exec(_get('STAGED').split("def frees")[0]); exec(_get('RECENTRE').replace("X,_=gob(o,V,40,10,30,pack(o,B))","X,_=gob(o,V,40,10,30,pack(o,B),np.float64)")); exec(_get('COUPLE')); exec(_get('SLOW'))
import llvmlite.binding as ll
CPP='''#include <immintrin.h>
#include <cstdint>
static inline uint64_t xs(uint64_t&z){z^=z>>12;z^=z<<25;z^=z>>27;return z*2685821657736338717ULL;}
extern "C" void sweeps(double*V,const int64_t*seq,int64_t nseq,int64_t d,const int64_t*ptr,const int64_t*mid,const uint16_t*idx,const double*val,const double*LU,uint64_t*st){
 const double INV=1.0/9007199254740992.0;
 for(int64_t q=0;q<nseq;q++)for(int64_t j=seq[q]*d;j<(seq[q]+1)*d;j++){
  __m256d p0=_mm256_set1_pd(1e300),p1=p0,m0=_mm256_set1_pd(-1e300),m1=m0; const int64_t a0=ptr[j],am=mid[j],a1=ptr[j+1];
  for(int64_t p=a0;p<a1;p++){const int64_t i=idx[p];const double*x=V+8*i,*lu=LU+2*i;const __m256d iv=_mm256_set1_pd(1.0/val[p]);const bool neg=p>=am;
   const __m256d h=_mm256_broadcast_sd(lu+(neg?0:1)),g=_mm256_broadcast_sd(lu+(neg?1:0)),x0=_mm256_loadu_pd(x),x1=_mm256_loadu_pd(x+4);
   p0=_mm256_min_pd(_mm256_mul_pd(_mm256_sub_pd(h,x0),iv),p0);p1=_mm256_min_pd(_mm256_mul_pd(_mm256_sub_pd(h,x1),iv),p1);
   m0=_mm256_max_pd(_mm256_mul_pd(_mm256_sub_pd(g,x0),iv),m0);m1=_mm256_max_pd(_mm256_mul_pd(_mm256_sub_pd(g,x1),iv),m1);}
  alignas(32) double r[8];for(int k=0;k<8;k++)r[k]=(double)(xs(st[k])>>11)*INV;
  __m256d t0=_mm256_add_pd(m0,_mm256_mul_pd(_mm256_sub_pd(p0,m0),_mm256_load_pd(r))),t1=_mm256_add_pd(m1,_mm256_mul_pd(_mm256_sub_pd(p1,m1),_mm256_load_pd(r+4)));
  t0=_mm256_and_pd(t0,_mm256_cmp_pd(p0,m0,_CMP_GT_OQ));t1=_mm256_and_pd(t1,_mm256_cmp_pd(p1,m1,_CMP_GT_OQ));
  for(int64_t p=a0;p<a1;p++){double*x=V+8*(int64_t)idx[p];const __m256d w=_mm256_broadcast_sd(val+p);
   _mm256_storeu_pd(x,_mm256_fmadd_pd(t0,w,_mm256_loadu_pd(x)));_mm256_storeu_pd(x+4,_mm256_fmadd_pd(t1,w,_mm256_loadu_pd(x+4)));}}}'''
def native(src,name):
    r=subprocess.run(["g++",*"-O3 -march=native -std=c++20 -fPIC -fno-asynchronous-unwind-tables -fno-exceptions -fno-stack-protector -fcf-protection=none -S -o - -x c++ -".split()],input=src.encode(),capture_output=True,cwd="/"); assert not r.returncode,r.stderr.decode()[:2000]
    ll.initialize_native_target(); ll.initialize_native_asmprinter(); ll.initialize_native_asmparser(); esc=r.stdout.decode().replace("\\","\\5C").replace('"',"\\22").replace("\t"," ")
    ir='target triple = "%s"\n'%ll.get_process_triple()+"\n".join(f'module asm "{x}"' for x in esc.split("\n"))+f"\ndeclare void @{name}()\ndefine i64 @adr() {{ ret i64 ptrtoint (ptr @{name} to i64) }}"
    mod=ll.parse_assembly(ir); tm=ll.Target.from_default_triple().create_target_machine(cpu=ll.get_host_cpu_name(),features=ll.get_host_cpu_features().flatten(),opt=3,codemodel="large",jit=True); e=ll.create_mcjit_compiler(mod,tm); e.finalize_object(); native.keep=e; return ctypes.CFUNCTYPE(ctypes.c_int64)(e.get_function_address("adr"))()

G=8; P=lambda x:x.ctypes.data
FN=ctypes.CFUNCTYPE(None,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_int64,ctypes.c_int64,*([ctypes.c_void_p]*6))(native(CPP,"sweeps")); warm(); _g2["warm"](); fdiag(np.random.rand(20,8,3)); exact_rank(sp.csc_matrix(np.eye(3))); say("compiled")

# ---- the lab
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","src"))
from pku_wbm.io.matlab import load_mat_model
import highspy
class HG: pass
def load_hg():
    "Human-GEM 2.1.1 with readable names: h.S,h.lb,h.ub,h.rx,h.ix, h.eq(id), h.sym(id), h.ex (one-metabolite reactions), h.met('glucose','e')"
    m=load_mat_model(os.path.expanduser("~/data/pku_infant_wbm/raw/Human-GEM/model/Human-GEM.mat")); h=HG(); h.m=m; h.S=sp.csc_matrix(m.S); h.lb=np.asarray(m.lb,float).copy(); h.ub=np.asarray(m.ub,float).copy(); h.rx=np.array(m.rxns); h.ix={r:i for i,r in enumerate(m.rxns)}
    h.nm=m.str_field("rxnNames"); h.mn=m.str_field("metNames"); cs=m.str_field("comps"); cp=np.asarray(m.fields["metComps"]).ravel().astype(int); h.mc=[cs[c-1] for c in cp]; h.gr=m.str_field("grRules"); h.ss=np.array(m.str_field("subSystems")); g2=dict(zip(m.str_field("genes"),m.str_field("geneShortNames")))
    h.mi={(a,b):i for i,(a,b) in enumerate(zip(h.mn,h.mc))}; h.ex=np.flatnonzero(np.diff(h.S.indptr)==1); h.sym=lambda r:" ".join(sorted({g2.get(x,x) for x in re.findall(r"ENSG\d+",h.gr[h.ix[r]])}))
    def eq(r):
        j=h.ix[r]; a,b=h.S.indptr[j],h.S.indptr[j+1]; t=lambda neg:" + ".join((f"{abs(v):g} " if abs(v)!=1 else "")+h.mn[i]+"["+h.mc[i]+"]" for i,v in zip(h.S.indices[a:b],h.S.data[a:b]) if (v<0)==neg); return t(True)+(" <=> " if h.lb[j]<0 else " => ")+t(False)
    h.eq=eq; h.exof={h.S.indices[h.S.indptr[j]]:j for j in h.ex}; h.EX=lambda name,c="e":h.exof[h.mi[(name,c)]]; return h
class LP:
    "warm LP on S v=0, lb<=v<=ub: L.opt(j,sign) -> optimum of sign*v[j] (primal simplex, scaled); L.bound(j,l,u)"
    def __init__(s,S,lb,ub,threads=1):
        s.h=highspy.Highs(); s.h.setOptionValue("output_flag",False); s.h.setOptionValue("threads",threads); s.n=S.shape[1]; lp=highspy.HighsLp(); lp.num_col_=s.n; lp.num_row_=S.shape[0]; lp.col_cost_=np.zeros(s.n); lp.col_lower_=lb; lp.col_upper_=ub; lp.row_lower_=np.zeros(S.shape[0]); lp.row_upper_=np.zeros(S.shape[0]); lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=S.indptr; lp.a_matrix_.index_=S.indices; lp.a_matrix_.value_=S.data; s.h.passModel(lp); s.last=None
    def bound(s,j,l,u): s.h.changeColBounds(int(j),float(l),float(u))
    def opt(s,j,sign=1,first=False):
        s.h.setOptionValue("simplex_strategy",1 if s.last is None or first else 4)
        if s.last is not None: s.h.changeColCost(int(s.last),0.0)
        s.h.changeColCost(int(j),-float(sign)); s.last=j; s.h.run(); st=s.h.modelStatusToString(s.h.getModelStatus()); s.v=np.array(s.h.getSolution().col_value); return (s.v[j],st)
def sample(S,lb,ub,rx,seed=1,ST=160,SW=100,BURN=2500,slow=True,label="",T=8):
    "uniform draws of {v: S v=0, lb<=v<=ub}. Returns R: R.v (reactions x draws, float64), R.e/R.r (ESS, R-hat per group), R.o, R.L, R.ok. 64 chains, half started near vertices"
    R=HG(); T0=time.time(); tm={}; tk=[T0]; S=sp.csc_matrix(S); lb=np.asarray(lb,float).copy(); ub=np.asarray(ub,float).copy()
    def lap(k): t=time.time(); tm[k]=round(t-tk[0],1); tk[0]=t
    rng=np.random.default_rng(seed); L=robust(S,lb,ub); c1=clean(L); c2=certify(L,S,lb,ub); lap("lp"); rk={}; th=threading.Thread(target=lambda: rk.update(r=exact_rank(S[:,L.k])[0])); th.start()
    o,_=recentre(S,lb,ub,L,rng,rx); VX=vertices(o,32,rng,min(8,T)); lap("elimination, pilot, vertices"); V,w,PK=prepareb(o,G,48,rng,burn=0,verbose=False); lap("bases"); ptr,idx,val,ival,d,K=PK; vec=np.repeat(np.arange(len(ptr)-1),np.diff(ptr)); q=np.argsort(vec*2+(val<0),kind="stable"); I16=idx[q].astype(np.uint16); V2=val[q].copy(); mid=ptr[:-1]+np.bincount(vec,weights=(val>0),minlength=len(ptr)-1).astype(np.int64); LU=np.stack([o.lv,o.uv],1).copy()
    V=start(o,G)
    for a in range(4): V[4+a]=VX[a*8:a*8+8].T
    ss=np.random.SeedSequence([seed,3]).spawn(G); out=np.empty((ST,G*8,o.n))
    def chain(g):
        r=np.random.default_rng(ss[g]); x=V[g].copy(order="C"); st=r.integers(1,2**63,8).astype(np.uint64)
        def f(k): s=r.integers(0,K,k); FN(P(x),P(s),len(s),d,P(ptr),P(mid),P(I16),P(V2),P(LU),P(st))
        f(BURN); t=time.time()
        for s in range(ST): f(SW); out[s,g*8:g*8+8]=x.T
        return time.time()-t
    with ThreadPoolExecutor(T) as ex: tp=max(ex.map(chain,range(G)))
    lap("chains"); e,r,em=fdiag(out); th.join(); R.dim=o.d; R.exact=len(L.k)-rk['r']; N=ST*G*8; i=np.argsort(e)[:4]
    from scipy.sparse.linalg import lsqr
    k=L.k; base=full(o,o.vc); hw=np.minimum(base[k]-lb[k],ub[k]-base[k]); A_,rs,cs=ruiz(S[:,k]); D=sp.diags(np.maximum(hw,1e-12)/1.0); y=lsqr(S[:,k]@D,-(S@base),atol=1e-15,btol=1e-15,iter_lim=5000)[0]; b2=base.copy(); b2[k]+=D@y; good=bool(((b2[k]>lb[k])&(b2[k]<ub[k])).all()) and np.abs(S@b2).max()<np.abs(S@base).max(); b2=b2 if good else base
    Y=full(o,out.reshape(-1,o.n).T); Y[k]=b2[k][:,None]+o.N0@(Y[k][o.nb_]-b2[k][o.nb_][:,None]); viol=max((lb[:,None]-Y).max(),(Y-ub[:,None]).max()); bal=max(np.abs(S@Y[:,a:a+2000]).max() for a in range(0,N,2000)); lap("diagnostics, balance")
    R.v=Y; R.e=e; R.r=r; R.o=o; R.L=L; R.out=out; R.tm=tm; R.names=o.names; R.free=k; R.ok=dict(lp=L.status,clean=c1,certificate=c2[1],dim=o.d,exact=R.exact,ess=float(e.min()),rhat=float(r.max()),balance=float(bal),violation=float(viol),never=int((e==0).sum()))
    say(f"{label}: LP {L.way} {L.status} clean {c1}; dimension {o.d} (exact {R.exact}), {o.n} groups, always tight {int(L.tight.sum())}; {N} draws, {SW} sweeps apart: ESS min/p1/median {e.min():.0f}/{np.percentile(e,1):.0f}/{np.median(e):.0f}, R-hat max {r.max():.4f}, groups>=1.01 {(r>=1.01).sum()}, never moved {(e==0).sum()}; balance {bal:.1e}, violation {viol:.1e}; chains {tp:.0f}s, total {time.time()-T0:.0f}s {tm}; slowest {[(str(o.names[j]),int(e[j]),round(float(r[j]),4)) for j in i]}")
    if slow:
        tr=np.r_[0:16,32:48]; te=np.r_[16:32,48:64]; lam,W,F=slowdirs(o,out,tr); y,e2,r2=judge("   slow combinations",o,out,te,W,F,SW); R.ok.update(slow_ess=float(np.min(e2)),slow_rhat=float(np.max(r2)))
    z=(out[:,:32].mean((0,1))-out[:,32:].mean((0,1)))/np.sqrt((out[:,:32].mean(0).var(0,ddof=1)+out[:,32:].mean(0).var(0,ddof=1))/32); R.ok["start_z"]=float(np.sqrt((z**2).mean())); return R
AA=["arginine","histidine","lysine","methionine","phenylalanine","tryptophan","tyrosine","alanine","glycine","serine","threonine","aspartate","glutamate","asparagine","glutamine","isoleucine","leucine","proline","valine","cysteine"]
VIT=["thiamin","hypoxanthine","folate","biotin","pantothenate","choline","inositol","nicotinamide","pyridoxine","riboflavin","thymidine","aquacob(III)alamin","lipoic acid","linoleate","linolenate","retinoate","alpha-tocopherol","gamma-tocopherol"]
FREE=["H2O","Pi","sulfate","Fe2+"]
def medium(h,glc=1.0,o2=2.0,aa=0.1,vit=0.01):
    "stress medium: every uptake closed except Ham's list with caps in mmol/gDW/h; secretion open"
    lb=h.lb.copy(); ub=h.ub.copy(); sg=h.S[:,h.ex].sum(0).A1 if hasattr(h.S[:,h.ex].sum(0),"A1") else np.asarray(h.S[:,h.ex].sum(0)).ravel()
    for j,s in zip(h.ex,sg):
        if s<0: lb[j]=0
        else: ub[j]=0
    for n in AA: lb[h.EX(n)]=-aa
    for n in VIT: lb[h.EX(n)]=-vit
    for n in FREE: lb[h.EX(n)]=-1000
    lb[h.EX("glucose")]=-glc; lb[h.EX("O2")]=-o2
    return lb,ub
def fva(S,lb,ub,T=8,tol=1e-9,seed=0,verbose=True):
    "exact ranges by warm primal simplex on the equilibrated matrix; returns lo,hi (natural units), column scale c, average of all optimal points, number of programs"
    S=sp.csc_matrix(S); A0,r,c=ruiz(S); n=S.shape[1]; l=lb/c; u=ub/c; lo=np.where(l==u,l,np.inf); hi=np.where(l==u,l,-np.inf); lk=threading.Lock(); acc=np.zeros(n); st=dict(n=0,bad=0); A0=sp.csc_matrix(A0); t0=time.time()
    todo=np.random.default_rng(seed).permutation(np.flatnonzero(l<u)); nxt=iter([(int(j),s) for j in todo for s in (1,-1)])
    def work(_):
        h=highspy.Highs()
        for a,b in dict(output_flag=False,threads=1,primal_feasibility_tolerance=tol,dual_feasibility_tolerance=tol,simplex_scale_strategy=0).items(): h.setOptionValue(a,b)
        lp=highspy.HighsLp(); lp.num_col_=n; lp.num_row_=S.shape[0]; lp.col_cost_=np.zeros(n); lp.col_lower_=l; lp.col_upper_=u; lp.row_lower_=lp.row_upper_=np.zeros(S.shape[0]); lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=A0.indptr; lp.a_matrix_.index_=A0.indices; lp.a_matrix_.value_=A0.data; h.passModel(lp); h.run(); h.setOptionValue("simplex_strategy",4)
        while True:
            with lk:
                t=next(nxt,None)
                while t is not None and ((t[1]>0 and hi[t[0]]>=u[t[0]]-tol) or (t[1]<0 and lo[t[0]]<=l[t[0]]+tol)): t=next(nxt,None)
            if t is None: return
            j,s=t; h.changeColCost(j,-float(s)); h.run(); ok=h.getModelStatus()==highspy.HighsModelStatus.kOptimal; x=np.array(h.getSolution().col_value); h.changeColCost(j,0.0)
            with lk:
                st["n"]+=1
                if ok: np.minimum(lo,x,out=lo); np.maximum(hi,x,out=hi); np.add(acc,x,out=acc)
                else: st["bad"]+=1
    with ThreadPoolExecutor(T) as ex: list(ex.map(work,range(T)))
    if verbose: say(f"ranges: {st['n']} programs, {st['bad']} not optimal, {time.time()-t0:.1f}s")
    return lo*c,hi*c,c,acc/max(st["n"]-st["bad"],1)*c,st
def conetight(S,lb,ub,verbose=True,limit=120.0):
    """always-tight bounds and an interior point, with the scale-free part apart.
    (1) cone {S v=0, only the signs that the zero bounds impose}: a sign bound is always tight in the polytope exactly when it is always tight in this cone (if the nonzero bounds can all be slack at once); every flux that can move can reach 1, so the indicator is 0 or 1 whatever the units.
    (2) a point of the polytope with every NONZERO bound slack: a small linear program. (3) interior point = (2) + step * (1)."""
    S=sp.csc_matrix(S); n=S.shape[1]; free=np.flatnonzero(lb<ub); Sf=S[:,free]; l,u=lb[free],ub[free]; nf=len(free); A0,r,c=ruiz(Sf); t0=time.time(); fx=np.where(lb==ub,lb,0.0); rhs=-(S@fx)
    pos=np.flatnonzero(l==0); neg=np.flatnonzero(u==0); I=np.r_[pos,neg]; sg=np.r_[np.ones(len(pos)),-np.ones(len(neg))]; m=len(I); E=sp.csc_matrix((sg,(np.arange(m),I)),shape=(m,nf)); A=sp.bmat([[A0,None],[E,-sp.identity(m)]],format="csc")
    def solve(cross):
        st,x,inf=hsolve(A,np.r_[np.zeros(nf),-np.ones(m)],np.r_[np.where(l==0,0.0,-1e30),np.zeros(m)],np.r_[np.where(u==0,0.0,1e30),np.ones(m)],np.zeros(A.shape[0]),np.r_[np.zeros(S.shape[0]),np.full(m,1e30)],dict(solver="ipm",run_crossover=cross,time_limit=limit)); t=x[nf:]; return st,x[:nf],t
    way="interior point"; st,y,t=solve("off"); amb=int(((t>1e-6)&(t<.99)).sum())
    if st!="Optimal" or amb: way="with crossover"; st,y,t=solve("on"); amb=int(((t>1e-6)&(t<.99)).sum())
    ti=np.zeros(nf,bool); ti[I[t<=.5]]=True; t1=time.time()
    L=NS(status=st,way=way,free=free,tight=ti,amb=amb,gap=(float(t[t<=.5].max()) if (t<=.5).any() else 0.0,float(t[t>.5].min()) if (t>.5).any() else 1.0),ymax=float(np.abs(y).max()))
    # nonzero bounds: largest common relative slack
    k=np.flatnonzero(~ti); Ak=A0[:,k]; lk,uk,ck=l[k]/c[k],u[k]/c[k],c[k]; nl=np.flatnonzero((l[k]!=0)&np.isfinite(l[k])); nu=np.flatnonzero((u[k]!=0)&np.isfinite(u[k])); half=.5*(uk-lk); wl=np.minimum(half[nl],np.maximum(np.abs(lk[nl]),1e-12)); wu=np.minimum(half[nu],np.maximum(np.abs(uk[nu]),1e-12)); nk=len(k)
    B=sp.bmat([[Ak,sp.csc_matrix((S.shape[0],1))],[sp.csc_matrix((1/wl,(np.arange(len(nl)),nl)),shape=(len(nl),nk)),-sp.csc_matrix(np.ones((len(nl),1)))],[sp.csc_matrix((-1/wu,(np.arange(len(nu)),nu)),shape=(len(nu),nk)),-sp.csc_matrix(np.ones((len(nu),1)))]],format="csc"); rb=r*rhs
    st2,x2,inf=hsolve(B,np.r_[np.zeros(nk),-1.0],np.r_[lk,-1e30],np.r_[uk,1.0],np.r_[rb,lk[nl]/wl,-uk[nu]/wu],np.r_[rb,np.full(len(nl)+len(nu),1e30)],dict(solver="simplex",primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,time_limit=limit)); z=x2[-1]; x=np.clip(x2[:nk],lk,uk); yk=y[k]
    with np.errstate(divide="ignore",invalid="ignore"): room=np.r_[np.where(yk[nl]<0,(x[nl]-lk[nl])/-yk[nl],np.inf),np.where(yk[nu]>0,(uk[nu]-x[nu])/yk[nu],np.inf)]
    ep=.5*room.min(); v=(x+ep*yk)*ck; L.z=float(z); L.eps=float(ep); L.st2=st2; L.k=free[k]; L.l=lb[L.k]; L.u=ub[L.k]; L.v=v; L.Sk=S[:,L.k]; L.v0=np.where(l==0,0.0,np.where(u==0,0.0,0.0)); L.v0[k]=v; L.rhs=rhs; L.t1=np.ones(nf); L.t2=np.ones(nf); L.inside=bool(((v>L.l)&(v<L.u)).all()); L.scale=1.0; L.cs=np.ones(n); L.rs=r; L.om=np.ones(nf)
    if verbose: say(f"cone program: {st} {way} {t1-t0:.1f}s, always tight {int(ti.sum())} of {m} sign bounds, indicator gap {L.gap[0]:.1e} | {L.gap[1]:.3f}, ambiguous {amb}, largest flux in the cone point {L.ymax:.1e}; nonzero bounds: {st2}, common relative slack {z:.3g}, step {ep:.1e}, {time.time()-t1:.1f}s; strictly inside {L.inside}")
    return L
from scipy.sparse.linalg import lsqr as _lsqr
_err48=err48; _recentre=recentre
def polish(S,lb,ub,k,x):       # remove the balance error of a point by least squares in units of its slack; only accepted if it stays inside
    hw=np.minimum(x[k]-lb[k],ub[k]-x[k]); hw=np.maximum(hw,0); D=sp.diags(hw); A_,rs_,cs_=ruiz(S[:,k]); M=sp.diags(rs_)@S[:,k]@D; y=_lsqr(M,-(rs_*(S@x)),atol=1e-15,btol=1e-15,iter_lim=6000)[0]; z=x.copy(); z[k]+=D@y
    ok=bool(((z[k]>lb[k])&(z[k]<ub[k])).all()) and np.abs(S@z).max()<=np.abs(S@x).max(); return z if ok else x
def optima(S,lb,ub,L,m,rng,T):  # optimal points of random linear objectives on the equilibrated matrix, with the always-tight fluxes fixed exactly
    l,u=lb.copy(),ub.copy(); zt=L.free[L.tight]; l[zt]=u[zt]=np.where(lb[zt]==0,0.0,ub[zt]); A0,r,c=ruiz(S)
    def one(cost): st,x,_=hsolve(A0,cost,l/c,u/c,np.zeros(S.shape[0]),np.zeros(S.shape[0]),dict(solver="simplex",primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,time_limit=60.0)); return (x*c if st=="Optimal" else None)
    with ThreadPoolExecutor(T) as ex: X=[x for x in ex.map(one,[rng.normal(size=S.shape[1]) for _ in range(m)]) if x is not None]
    return np.array(X)
def sample2(S,lb,ub,rx,seed=1,ST=160,SW=100,BURN=2500,rounds=2,slow=True,label="",T=8,check=True,tilt=None):
    "uniform draws of {v: S v=0, lb<=v<=ub}; preparation with the scale-free cone program. R.v reactions x draws; R.ok the checks"
    R=HG(); T0=time.time(); tm={}; tk=[T0]; S=sp.csc_matrix(S); lb=np.asarray(lb,float).copy(); ub=np.asarray(ub,float).copy(); rng=np.random.default_rng(seed)
    def lap(k): t=time.time(); tm[k]=round(t-tk[0],1); tk[0]=t
    L=conetight(S,lb,ub,verbose=False); lap("cone"); rk={}; th=threading.Thread(target=lambda: rk.update(r=exact_rank(S[:,L.k])[0])); th.start(); fx=np.where(lb==ub,lb,0.0); fx[L.free]=L.v0
    X=optima(S,lb,ub,L,32,rng,T); k=L.k; x0=fx.copy(); x0[k]=.9*np.clip(X.mean(0)[k],lb[k],ub[k])+.1*fx[k]; x0=polish(S,lb,ub,k,x0); okp=bool(((x0[k]>lb[k])&(x0[k]<ub[k])).all()); L.v=x0[k]; L.v0=x0[L.free].copy(); L.v0[L.tight]=fx[L.free][L.tight]; lap("32 optima")
    hist=[]
    for q in range(rounds):
        o,L=_recentre(S,lb,ub,L,rng,rx); s_=np.minimum(o.vc-o.lv,o.uv-o.vc); hist.append(float(np.median(s_)))
    lap("eliminations and pilots"); V,w,PK=prepareb(o,G,48,rng,burn=0,verbose=False); lap("bases"); ptr,idx,val,ival,d,K=PK; vec=np.repeat(np.arange(len(ptr)-1),np.diff(ptr)); q=np.argsort(vec*2+(val<0),kind="stable"); I16=idx[q].astype(np.uint16); V2=val[q].copy(); mid=ptr[:-1]+np.bincount(vec,weights=(val>0),minlength=len(ptr)-1).astype(np.int64); LU=np.stack([o.lv,o.uv],1).copy()
    V=start(o,G); rep_=k[o.ri]; VX=np.array([np.clip(.999*x[rep_]+.001*o.vc,o.lv,o.uv) for x in X]); nv=min(4,len(VX)//8)
    for a in range(nv): V[4+a]=VX[a*8:a*8+8].T
    ss=np.random.SeedSequence([seed,3]).spawn(G); out=np.empty((ST,G*8,o.n))
    def chain(g):
        r=np.random.default_rng(ss[g]); x=V[g].copy(order="C"); st=r.integers(1,2**63,8).astype(np.uint64)
        def f(m): s=r.integers(0,K,m); FN(P(x),P(s),len(s),d,P(ptr),P(mid),P(I16),P(V2),P(LU),P(st))
        f(BURN); t=time.time()
        for s in range(ST): f(SW); out[s,g*8:g*8+8]=x.T
        return time.time()-t
    with ThreadPoolExecutor(T) as ex: tp=max(ex.map(chain,range(G)))
    lap("chains"); e,r,em=fdiag(out); th.join(); R.exact=len(k)-rk['r']; N=ST*G*8; b0=full(o,o.vc); b2=polish(S,lb,ub,k,b0); Y=full(o,out.reshape(-1,o.n).T); Y[k]=b2[k][:,None]+o.N0@(Y[k][o.nb_]-b2[k][o.nb_][:,None]); viol=max((lb[:,None]-Y).max(),(Y-ub[:,None]).max()); aS=abs(S); bal=0; rel=0
    for a in range(0,N,1000): Q=Y[:,a:a+1000]; e_=np.abs(S@Q); gf=aS@np.abs(Q); bal=max(bal,e_.max()); rel=max(rel,(e_/np.maximum(gf,1e-3)).max())
    lap("diagnostics, balance"); i=np.argsort(e)[:4]; R.v=Y; R.e=e; R.r=r; R.o=o; R.L=L; R.out=out; R.tm=tm; R.k=k; R.bas=(PK,w); R.sw=SW
    R.ok=dict(cone=L.status,way=L.way,gap=L.gap,z=L.z,dim=o.d,exact=R.exact,groups=o.n,tight=int(L.tight.sum()),ess=float(e.min()),rhat=float(r.max()),bad=int((r>=1.01).sum()),never=int((e==0).sum()),balance=float(bal),relative=float(rel),violation=float(viol),step_error=float(_err48(o,w)),exchange=float(max(p_[1] for p_ in o.pc)),pivots=(o.pvmin,o.rejmax),chains_s=round(tp,1),total_s=round(time.time()-T0,1))
    say(f"{label}: cone {L.status} {L.way}, slack {L.z:.2g}; dimension {o.d} (exact {R.exact}), {o.n} groups, always tight {int(L.tight.sum())}, pivots {o.pvmin:.0e}/{o.rejmax:.0e}; {N} draws, {SW} sweeps apart: ESS min/p1/median {e.min():.0f}/{np.percentile(e,1):.0f}/{np.median(e):.0f}, R-hat max {r.max():.4f}, groups>=1.01 {(r>=1.01).sum()}, never moved {(e==0).sum()}; balance {bal:.1e} (relative {rel:.1e}), violation {viol:.1e}, step error {R.ok['step_error']:.1e}, exchange {R.ok['exchange']:.2f}; chains {tp:.0f}s, total {time.time()-T0:.0f}s {tm}; slowest {[(str(o.names[j]),int(e[j]),round(float(r[j]),4)) for j in i]}")
    z=(out[:,:32].mean((0,1))-out[:,32:].mean((0,1)))/np.sqrt((out[:,:32].mean(0).var(0,ddof=1)+out[:,32:].mean(0).var(0,ddof=1))/32); R.ok["start_z"]=float(np.sqrt((z**2).mean())); R.ok["start_zmax"]=float(np.abs(z).max())
    if slow:
        tr=np.r_[0:16,32:48]; te=np.r_[16:32,48:64]; lam,W,F=slowdirs(o,out,tr); y,e2,r2=judge("   slow combinations",o,out,te,W,F,SW); R.ok.update(slow_ess=float(np.min(e2)),slow_rhat=float(np.max(r2)))
    say(f"   vertex against interior starts z {R.ok['start_z']:.3f} (max {R.ok['start_zmax']:.2f})"); return R
# Curation of Human-GEM 2.1.1 for sampling: 40 reactions. Needs the lab names load_hg, medium, LP, conetight, exact_rank, hsolve, ruiz, np, sp, collections.
CURATION=dict(                     # reaction: (new lb, new ub); None keeps the distributed bound
 # A. phenylalanine, tyrosine, BH4
 MAR07628=(0,0),MAR11224=(0,0),MAR08740=(0,0),MAR04541=(0,0),MAR04543=(0,0),MAR06729=(0,0),MAR03925=(0,None),MAR04523=(0,None),MAR04165=(0,None),MAR04686=(None,0),MAR04687=(None,0),
 # B. electrons that vanish; oxygen made from acetate; ATP made from sugar phosphates
 MAR03265=(0,0),MAR06393=(0,0),MAR01987=(0,None),MAR01960=(0,None),MAR04350=(None,0),MAR04595=(None,0),MAR04476=(None,0),
 # C. free conversion of NADH into NADPH
 MAR04344=(0,0),MAR08144=(0,0),MAR01685=(0,0),MAR20044=(0,0),MAR04332=(0,0),MAR04654=(0,0),MAR06675=(0,None),MAR01692=(0,None),MAR03995=(0,None),MAR03804=(0,None),MAR02188=(0,None),MAR02192=(0,None),MAR02196=(0,None),
 MAR06638=(None,0),MAR06644=(None,0),MAR04316=(None,0),MAR02003=(None,0),MAR07943=(None,0),MAR08653=(None,0),MAR04440=(None,0),MAR08097=(None,0),MAR07968=(-1000,0))
def curate(h):
    "S, lb, ub, log of the curated model; h itself is not changed"
    lb,ub=h.lb.copy(),h.ub.copy(); log=[]
    for r,(a,b) in CURATION.items():
        j=h.ix[r]; old=(float(lb[j]),float(ub[j])); lb[j]=lb[j] if a is None else a; ub[j]=ub[j] if b is None else b; log.append((r,old,(float(lb[j]),float(ub[j])),h.eq(r)))
    return h.S,lb,ub,log
def cone_flux(S,lo,hi,d):
    "largest t<=1 with S v = t d, only the signs of the bounds used (scale free): t=1 possible, t=0 impossible"
    A0,r,c=ruiz(S); m,n=A0.shape; z=np.zeros(m); A=sp.hstack([A0,sp.csc_matrix(-(r*d)[:,None])],format="csc")
    st,x,_=hsolve(A,np.r_[np.zeros(n),-1.0],np.r_[np.where(lo<0,-1e30,0.0),0],np.r_[np.where(hi>0,1e30,0.0),1.0],z,z,dict(solver="ipm",run_crossover="on",time_limit=200.0)); return round(float(x[-1]),3) if st=="Optimal" else st
def defects(h,lb,ub):
    "conversions that must be impossible with every exchange shut"
    l,u=lb.copy(),ub.copy(); l[h.ex]=u[h.ex]=0; T={f"NADH + NADP+ -> NAD+ + NADPH [{c}]":{f"NADH@{c}":-1,f"NADP+@{c}":-1,f"NAD+@{c}":1,f"NADPH@{c}":1} for c in "cmrx"}
    T.update({"NADH -> NAD+ + H+, no acceptor":{"NADH@c":-1,"NAD+@c":1,"H+@c":1},"acetate + H+ -> acetaldehyde + 1/2 O2":{"acetate@r":-1,"H+@r":-1,"acetaldehyde@r":1,"O2@r":.5},"xylulose-5-P + ADP -> xylulose + ATP":{"D-xylulose-5-phosphate@c":-1,"ADP@c":-1,"H+@c":-1,"D-xylulose@c":1,"ATP@c":1},"BH4 + NAD+ -> qBH2 + NADH":{"tetrahydrobiopterin@c":-1,"NAD+@c":-1,"dihydrobiopterin@c":1,"H+@c":1,"NADH@c":1},"ADP + Pi -> ATP":{"ADP@c":-1,"Pi@c":-1,"H+@c":-1,"ATP@c":1,"H2O@c":1}}); R={}
    for n,p in T.items():
        d=np.zeros(h.S.shape[0])
        for k,a in p.items(): d[h.mi[tuple(k.split("@"))]]+=a
        R[n]=cone_flux(h.S,l,u,d)
    return R
def state(h,lb0,ub0):
    "growth, PAH, yields, BH4 phenotype, dimensions of healthy and PKU on the stress medium"
    S=h.S; ix=h.ix; G,A,P=(ix[r] for r in ("MAR13082","MAR03964","MAR08539")); keep=(h.lb,h.ub); R={}; mx=lambda l,u,j:round(float(LP(S,l,u).opt(j,1)[0]),6)
    def shut(l,u,*rs):
        l,u=l.copy(),u.copy()
        for r in rs: l[ix[r]]=max(l[ix[r]],0) if r in PT else 0; u[ix[r]]=0
        return l,u
    PT=("MAR10495","MAR10496","MAR11957"); QD=("MAR03925","MAR04523")
    try: h.lb,h.ub=lb0.copy(),ub0.copy(); l,u=medium(h)
    finally: h.lb,h.ub=keep
    R["max growth"]=mx(l,u,G); R["max PAH"]=mx(l,u,P); R["max PAH, QDPR and pterin export shut"]=mx(*shut(l,u,*QD,*PT),P)
    a,b=shut(l,u,"MAR08539"); a[h.EX("tyrosine")]=0; S2=sp.hstack([S,sp.csc_matrix(([-1.0],([h.mi[("tyramine","c")]],[0])),shape=(S.shape[0],1))],format="csc"); R["tyramine from Phe, PAH and tyrosine shut"]=round(float(LP(S2,np.r_[a,0],np.r_[b,1000]).opt(S.shape[1],1)[0]),6)
    for ox in (True,False):
        a,b=lb0.copy(),ub0.copy(); a[h.ex]=0; a[[h.EX(n) for n in ("H2O","Pi","H+")]]=-1000; a[h.EX("glucose")]=-1; a[h.EX("O2")]=-1000 if ox else 0; R["ATP per glucose "+("with" if ox else "without")+" O2"]=mx(a,b,A)
    l[G]=.5*LP(S,l,u).opt(G,1)[0]; l[A]=1.0; p=LP(S,l,u).opt(P,1)[0]
    for n in ("healthy","PKU"):
        a,b=l.copy(),u.copy()
        if n=="healthy": a[P]=.75*p
        else: b[P]=.03*p
        L=conetight(S,a,b,verbose=False); R[n]=dict(status=L.status,dimension=int(len(L.k)-exact_rank(S[:,L.k])[0]),markers={k:mx(a,b,ix[r]) for k,r in dict(phenylpyruvate="MAR11438",phenyllactate="MAR10440",phenylacetate="MAR10439",PAG="MAR09391",hydroxyphenylacetate="MAR11440").items()})
    a,b=lb0.copy(),ub0.copy(); a[h.ex]=b[h.ex]=0; L=conetight(S,a,b,verbose=False); R["internal loops"]=dict(reactions=int(len(L.k)),dimension=int(len(L.k)-exact_rank(S[:,L.k])[0])); return R
def tasks(h,lb,ub,path):
    "the model's own task list in RAVEN format: (passed, total, failed names); exchanges shut, inputs and outputs as row bounds"
    import re
    S=h.S.tocsc(); m=S.shape[0]; up={}; [up.setdefault(f"{n}[{c}]".upper(),i) for (n,c),i in h.mi.items()]; T=[]; f=lambda x,d: float(x) if x.strip() else d; sp_=lambda s:[x.strip() for x in s.split(";") if x.strip()]
    for q in open(path,encoding="utf-8").read().splitlines()[1:]:
        c=(q.split("\t")+[""]*20)[:20]
        if q.startswith("#") or not any(x.strip() for x in c[1:16]): continue
        if c[1].strip() or c[2].strip(): T.append(dict(d=c[2].strip(),fail=c[3].strip().upper()=="TRUE",i=[],o=[],e=[],ch=[]))
        t=T[-1]; t["i"]+=[(n,f(c[5],0.),f(c[6],1000.)) for n in sp_(c[4])]; t["o"]+=[(n,f(c[8],0.),f(c[9],1000.)) for n in sp_(c[7])]; t["ch"]+=[(n,f(c[14],0.),f(c[15],1000.)) for n in sp_(c[13])]
        if c[10].strip(): t["e"].append((c[10],c[11],c[12]))
    def rows(n):
        g=re.match(r"ALLMETSIN\[(\w+)\]",n.upper()); return [i for i in range(m) if h.mc[i].upper()==g.group(1)] if g else list(range(m)) if n.upper()=="ALLMETS" else [up[n.upper()]] if n.upper() in up else []
    keep=np.ones(S.shape[1],bool); keep[h.ex]=False; K=np.flatnonzero(keep); bad=[]
    for t in T:
        rl=np.zeros(m); ru=np.zeros(m); l,u=lb.copy(),ub.copy(); C=[]; cl=[]; cu=[]
        for n,a,b in t["i"]:
            for i in rows(n): rl[i]=-b; ru[i]=-a if a else ru[i]
        for n,a,b in t["o"]:
            for i in rows(n): ru[i]=b; rl[i]=a if a>0 else rl[i]
        for n,a,b in t["ch"]: l[h.ix[n]]=a; u[h.ix[n]]=b
        for q,a,b in t["e"]:
            rev="<=>" in q; d=np.zeros(m)
            for side,sg in zip(q.split("<=>" if rev else "=>"),(-1,1)):
                for x in [y.strip() for y in side.split(" + ") if y.strip()]: g=re.match(r"^(\d+\.?\d*(?:[eE]-?\d+)?)\s+(.+)$",x); k,n=(float(g.group(1)),g.group(2)) if g else (1.,x); d[up[n.upper()]]+=sg*k
            C.append(d); cl.append(f(a,-1000. if rev else 0.)); cu.append(f(b,1000.))
        A=sp.hstack([S[:,K]]+([sp.csc_matrix(np.array(C).T)] if C else []),format="csc"); st,_,_=hsolve(A,np.zeros(A.shape[1]),np.r_[l[K],cl],np.r_[u[K],cu],rl,ru,dict(time_limit=60.0))
        if (st=="Optimal")==t["fail"]: bad.append(t["d"])
    return len(T)-len(bad),len(T),bad
PKU_NAMES="phenylalanine|phenylpyruvate|Phenyllactate|phenylacetate|phenylacetyl-CoA|phenylacetylglutamine|phenylacetylglycine|2-hydroxyphenylacetate|phenethylamine|tyrosine|tetrahydrobiopterin|4alpha-hydroxytetrahydrobiopterin|dihydrobiopterin|quinonoid dihydrobiopterin".split("|")
def phe_block(h,comps="cme"):
    "every reaction that touches the PKU metabolites: (metabolite, compartment, reaction, lb, ub, equation, genes, subsystem)"
    A=h.S.tocsr(); out=[]
    for n in PKU_NAMES:
        for c in comps:
            i=h.mi.get((n,c))
            if i is None: continue
            for j in A.indices[A.indptr[i]:A.indptr[i+1]]: out.append((n,c,str(h.rx[j]),float(h.lb[j]),float(h.ub[j]),h.eq(h.rx[j]),h.sym(h.rx[j]),str(h.ss[j])))
    return out

# Loops of Human-GEM: which reactions can loop, their removal from every draw, and sampling under a budget on total flux.
# Paste after the lab blocks HGLAB HGMED HGFVA HGCONE HGSAMPLE (same global names), then call demo().
FIX=[("MAR09386",0,0),("MAR04543",0,0),("MAR04544",0,0),("MAR04165",0,0),("MAR03925",0,1000),("MAR04523",0,1000)]
def healthy(h,fix=FIX):
    lb,ub=medium(h); ix=h.ix; lb[ix["MAR13082"]]=.5*0.1296311884782202; lb[ix["MAR03964"]]=1.0; lb[ix["MAR08539"]]=.75*0.08679571204834247
    for r,a,b in fix: lb[ix[r]]=a; ub[ix[r]]=b
    return lb,ub
def raycone(h,l,u): L=conetight(h.S,l,u,verbose=False); o=build_eq(h.S,l,u,h.rx,L=L); return o.c_of>=0,o.d   # who can move in {S v=0, signs}; dimension
def loopset(h,lb,ub): l=np.where(lb<0,-1.0,0.0); u=np.where(ub>0,1.0,0.0); l[h.ex]=u[h.ex]=0; return raycone(h,l,u)  # all exchanges closed
def unlimited(h,lb,ub): return raycone(h,np.where(lb<=-1000,-1.0,0.0),np.where(ub>=1000,1.0,0.0))                    # stopped only by the placeholder 1000
class Complete:
    """Loop-free fluxes of the loop-capable reactions J of one draw: min sum wt|w| with S_J w = S_J v_J, so exchanges and all other fluxes stay.
    keep=True: CycleFreeFlux (no reversal, never larger than the draw). keep=False: only the model's own bounds; the answer then depends on the loop-free fluxes alone.
    wt must be generic (no ties): with equal weights the optimum is not unique and depends on the starting basis."""
    def __init__(s,S,J,lb,ub,wt,keep):
        Sk=sp.csr_matrix(sp.csc_matrix(S)[:,J]); s.J=J; s.m=m=len(J); s.keep=keep; s.Sk=Sk[np.flatnonzero(np.diff(Sk.indptr)>0)]; A=sp.hstack([s.Sk,-s.Sk],format="csc"); s.n=A.shape[0]; s.ci=np.arange(2*m,dtype=np.int32); s.h=highspy.Highs()
        for a,b in dict(output_flag=False,threads=1,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9).items(): s.h.setOptionValue(a,b)
        lp=highspy.HighsLp(); lp.num_col_=2*m; lp.num_row_=s.n; lp.col_cost_=np.r_[wt,wt]; lp.col_lower_=np.zeros(2*m); lp.col_upper_=np.r_[np.maximum(ub[J],0),np.maximum(-lb[J],0)]; lp.row_lower_=lp.row_upper_=np.zeros(s.n); lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=A.indptr; lp.a_matrix_.index_=A.indices; lp.a_matrix_.value_=A.data; s.h.passModel(lp)
    def __call__(s,v):
        x=v[s.J]; b=s.Sk@x
        for i in range(s.n): s.h.changeRowBounds(i,float(b[i]),float(b[i]))
        if s.keep: s.h.changeColsBounds(2*s.m,s.ci,np.zeros(2*s.m),np.r_[np.maximum(x,0),np.maximum(-x,0)])
        s.h.run(); y=np.array(s.h.getSolution().col_value); return y[:s.m]-y[s.m:],s.h.getModelStatus()==highspy.HighsModelStatus.kOptimal
def completeall(S,J,lb,ub,Y,keep=False,wt=None,T=3):
    wt=1+.01*np.random.default_rng(11).random(len(J)) if wt is None else wt; W=np.zeros((len(J),Y.shape[1])); ok=np.zeros(Y.shape[1],bool); it=iter(range(Y.shape[1])); lk=threading.Lock(); t0=time.time()
    def work(_):
        c=Complete(S,J,lb,ub,wt,keep)
        while True:
            with lk: q=next(it,None)
            if q is None: return
            W[:,q],ok[q]=c(Y[:,q])
    with ThreadPoolExecutor(T) as ex: list(ex.map(work,range(T)))
    return W,ok,time.time()-t0
def shift(Y,ref,sel):   # |difference of means|/SD and ratio of SDs against a reference (mean, sd); two samples of one law with 10,000 effective draws give 0.0095 (median) and 0.023 (p90)
    m,s=Y.mean(1)[sel],Y.std(1)[sel]; a,b=ref[0][sel],ref[1][sel]; q=b>1e-9; d=np.abs(m-a)[q]/np.sqrt((s**2+b**2)[q]/2); return dict(reactions=int(q.sum()),median=round(float(np.median(d)),3),p90=round(float(np.quantile(d,.9)),3),above_half=round(float((d>.5).mean()),3),sd_ratio=np.quantile(s[q]/b[q],[.05,.5,.95]).round(3).tolist())
CPPB='''#include <immintrin.h>
#include <cstdint>
#include <cmath>
static inline uint64_t xs(uint64_t&z){z^=z>>12;z^=z<<25;z^=z>>27;return z*2685821657736338717ULL;}
// coordinate hit-and-run on {S v=0, l<=v<=u} with a budget g(v)=sum W|v|<=C (par[0]) and/or the density exp(-g/par[1]) (slice sampler).
// g(x+t a) is convex and piecewise linear: Newton steps from outside fall monotonically on the end of the chord, no sorting of breakpoints.
extern "C" void sweepsb(double*V,const int64_t*seq,int64_t nseq,int64_t d,const int64_t*ptr,const int64_t*mid,const uint16_t*idx,const double*val,const double*LU,uint64_t*st,const double*W,const double*par,int64_t n){
 const double INV=1.0/9007199254740992.0,C=par[0],il=par[1]; alignas(32) double g[8]; for(int k=0;k<8;k++)g[k]=0;
 for(int64_t i=0;i<n;i++)for(int k=0;k<8;k++)g[k]+=W[i]*std::fabs(V[8*i+k]);
 const __m256d SG=_mm256_set1_pd(-0.0),Z=_mm256_setzero_pd();
 for(int64_t q=0;q<nseq;q++)for(int64_t j=seq[q]*d;j<(seq[q]+1)*d;j++){
  __m256d pp[2],mm[2]; pp[0]=pp[1]=_mm256_set1_pd(1e300); mm[0]=mm[1]=_mm256_set1_pd(-1e300); const int64_t a0=ptr[j],am=mid[j],a1=ptr[j+1];
  for(int64_t p=a0;p<a1;p++){const int64_t i=idx[p];const double*x=V+8*i,*lu=LU+2*i;const __m256d iv=_mm256_set1_pd(1.0/val[p]);const bool neg=p>=am; const __m256d h=_mm256_broadcast_sd(lu+(neg?0:1)),e=_mm256_broadcast_sd(lu+(neg?1:0));
   for(int b=0;b<2;b++){const __m256d y=_mm256_loadu_pd(x+4*b); pp[b]=_mm256_min_pd(_mm256_mul_pd(_mm256_sub_pd(h,y),iv),pp[b]); mm[b]=_mm256_max_pd(_mm256_mul_pd(_mm256_sub_pd(e,y),iv),mm[b]);}}
  alignas(32) double r[8],rm[8],dg[8]; for(int k=0;k<8;k++){r[k]=(double)(xs(st[k])>>11)*INV; double a=C-g[k]; if(il>0){double e=-std::log(((double)(xs(st[k])>>11)+1.0)*INV)*il; if(e<a)a=e;} rm[k]=a>0?a:0;}
  for(int b=0;b<2;b++){ const __m256d R=_mm256_load_pd(rm+4*b); __m256d P=pp[b],M=mm[b];
   for(int it=0;it<200;it++){ __m256d fp=Z,sp=Z,fm=Z,sm=Z,sx=Z;
    for(int64_t p=a0;p<a1;p++){const int64_t i=idx[p];const __m256d a=_mm256_broadcast_sd(val+p),w=_mm256_broadcast_sd(W+i),wa=_mm256_mul_pd(w,a),x=_mm256_loadu_pd(V+8*i+4*b),ax=_mm256_andnot_pd(SG,x);
     __m256d y=_mm256_fmadd_pd(P,a,x); fp=_mm256_fmadd_pd(w,_mm256_sub_pd(_mm256_andnot_pd(SG,y),ax),fp); sp=_mm256_add_pd(sp,_mm256_xor_pd(wa,_mm256_and_pd(y,SG)));
     y=_mm256_fmadd_pd(M,a,x); fm=_mm256_fmadd_pd(w,_mm256_sub_pd(_mm256_andnot_pd(SG,y),ax),fm); sm=_mm256_add_pd(sm,_mm256_xor_pd(wa,_mm256_and_pd(y,SG))); sx=_mm256_fmadd_pd(w,ax,sx);}
    const __m256d lim=_mm256_add_pd(R,_mm256_fmadd_pd(_mm256_set1_pd(1e-13),sx,_mm256_mul_pd(_mm256_set1_pd(1e-11),R)));
    const __m256d cp=_mm256_and_pd(_mm256_cmp_pd(fp,lim,_CMP_GT_OQ),_mm256_cmp_pd(P,Z,_CMP_GT_OQ)),cm=_mm256_and_pd(_mm256_cmp_pd(fm,lim,_CMP_GT_OQ),_mm256_cmp_pd(M,Z,_CMP_LT_OQ)); if(!(_mm256_movemask_pd(cp)|_mm256_movemask_pd(cm)))break;
    P=_mm256_blendv_pd(P,_mm256_max_pd(Z,_mm256_sub_pd(P,_mm256_div_pd(_mm256_sub_pd(fp,R),sp))),cp); M=_mm256_blendv_pd(M,_mm256_min_pd(Z,_mm256_sub_pd(M,_mm256_div_pd(_mm256_sub_pd(fm,R),sm))),cm);}
   __m256d t=_mm256_add_pd(M,_mm256_mul_pd(_mm256_sub_pd(P,M),_mm256_load_pd(r+4*b))); t=_mm256_and_pd(t,_mm256_cmp_pd(P,M,_CMP_GT_OQ)); __m256d f=Z;
   for(int64_t p=a0;p<a1;p++){const int64_t i=idx[p];double*x=V+8*i+4*b;const __m256d o=_mm256_loadu_pd(x),y=_mm256_fmadd_pd(t,_mm256_broadcast_sd(val+p),o); _mm256_storeu_pd(x,y); f=_mm256_fmadd_pd(_mm256_broadcast_sd(W+i),_mm256_sub_pd(_mm256_andnot_pd(SG,y),_mm256_andnot_pd(SG,o)),f);}
   _mm256_store_pd(dg+4*b,f);}
  for(int k=0;k<8;k++)g[k]+=dg[k];}}'''
_keep=[native.keep]; _adr=native(CPPB,"sweepsb"); _keep.append(native.keep); FNB=ctypes.CFUNCTYPE(None,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_int64,ctypes.c_int64,*([ctypes.c_void_p]*8),ctypes.c_int64)(_adr)
class Budget:   # runs the kernel; w: weight per reaction, C: budget, lam: rate of the exponential law
    def __init__(s,w,C,lam,T): s.w=w; s.C=C; s.il=1/lam if lam>0 else 0.0; s.T=T
    def groups(s,o): q=o.c_of; m=q>=0; assert np.abs(o.c_b[m]).max()<1e-7; return np.bincount(q[m],weights=s.w[m]*np.abs(o.c_a[m]),minlength=o.n),float((s.w[~m]*np.abs(o.c_b[~m])).sum())
    def run(s,o,V,steps,sweeps,seed,PK,ty=np.float32,burn=0):
        W,g0=s.groups(o); par=np.array([min(s.C-g0,1e300),s.il]); ptr,idx,val,_,d,K=PK; ptr=ptr.astype(np.int64); vec=np.repeat(np.arange(len(ptr)-1),np.diff(ptr)); q=np.argsort(vec*2+(val<0),kind="stable"); mid=ptr[:-1]+np.bincount(vec,weights=(val>0),minlength=len(ptr)-1).astype(np.int64); I=idx[q].astype(np.uint16); A=val[q].copy(); LU=np.stack([o.lv,o.uv],1).copy(); g=V.shape[0]; ss=np.random.SeedSequence([seed,7]).spawn(g); out=np.empty((steps,g*8,o.n),ty); t0=time.time()
        def chain(c):
            r=np.random.default_rng(ss[c]); x=V[c].copy(order="C"); st=r.integers(1,2**63,8).astype(np.uint64)
            def f(m): z=r.integers(0,K,m); FNB(P(x),P(z),len(z),d,P(ptr),P(mid),P(I),P(A),P(LU),P(st),P(W),P(par),o.n)
            if burn: f(burn)
            for k in range(steps): f(sweeps); out[k,c*8:c*8+8]=x.T
            V[c]=x
        with ThreadPoolExecutor(s.T) as ex: list(ex.map(chain,range(g)))
        return out,time.time()-t0
def sampleb(S,lb,ub,rx,w,C=np.inf,lam=0.0,seed=1,ST=160,SW=40,BURN=1000,label="",T=3,nv=4):
    "10,240 draws of {S v=0, lb<=v<=ub, sum w|v|<=C}: uniform, or with density exp(-lam sum w|v|). R.v draws, R.g totals, R.gmin least total, R.e / R.r ESS and R-hat"
    global gob,slackw
    R=HG(); T0=time.time(); S=sp.csc_matrix(S); n=S.shape[1]; rng=np.random.default_rng(seed); tot=lambda v: float((w*np.abs(v)).sum()); B=Budget(w,C,lam,T); L=conetight(S,lb,ub,verbose=False); k=L.k; fx=np.where(lb==ub,lb,0.0); fx[L.free]=L.v0
    l,u=lb.copy(),ub.copy(); z=L.free[L.tight]; l[z]=u[z]=fx[z]; A0,_,c=ruiz(S); st,x,_=hsolve(sp.hstack([A0,-A0],format="csc"),np.r_[w*c+1e-9*c,w*c+1e-9*c],np.r_[np.maximum(l,0)/c,np.maximum(-u,0)/c],np.r_[np.maximum(u,0)/c,np.maximum(-l,0)/c],np.zeros(S.shape[0]),np.zeros(S.shape[0]),dict(solver="simplex",primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9)); vm=(x[:n]-x[n:])*c; R.gmin=tot(vm)
    e=min(.5,.5*((C if np.isfinite(C) else 1.01*R.gmin+.02*len(k)/max(lam,1e-300))-R.gmin)/max(tot(fx)-R.gmin,1e-300)); x0=polish(S,lb,ub,k,(1-e)*vm+e*fx); assert ((x0[k]>lb[k])&(x0[k]<ub[k])).all() and tot(x0)<C,"no interior start: budget below the least total flux?"; L.v=x0[k]; L.v0=x0[L.free].copy(); L.v0[L.tight]=fx[L.free][L.tight]; old=gob,slackw
    try:   # the lab's pilots and bases, run with the budgeted kernel
        gob=B.run
        def slackw(o,X): Xp=X.reshape(-1,o.n)[-4000:].astype(float); q=np.median(np.maximum(np.minimum(Xp-o.lv,o.uv-Xp),0),0); s=Xp.std(0); return np.maximum(np.minimum(q,s),1e-3*np.maximum(s,1e-12))
        for _ in range(2): o,L=recentre(S,lb,ub,L,rng,rx)
        V,_,PK=prepareb(o,G,48,rng,burn=0,verbose=False)
    finally: gob,slackw=old
    V=start(o,G); W,g0=B.groups(o); lim=.999*((C if np.isfinite(C) else 20*tot(full(o,o.vc)))-g0)
    for a,xv in enumerate(optima(S,lb,ub,L,nv*8,rng,T)[:nv*8]):   # half of the chains start near optima of random objectives, pulled inside the budget
        z=xv[k[o.ri]]-o.vc; z[o.B0]=o.T0@z[o.Nn0]
        with np.errstate(divide="ignore",invalid="ignore"): hi=min(1.0,.999*np.nanmin(np.where(z>0,(o.uv-o.vc)/z,np.where(z<0,(o.lv-o.vc)/z,np.inf))))
        lo=0.0; inside=lambda t:(W*np.abs(o.vc+t*z)).sum()<=lim
        if inside(hi): lo=hi
        else:
            for _ in range(60): q=(lo+hi)/2; lo,hi=(q,hi) if inside(q) else (lo,q)
        V[G-1-a//8][:,a%8]=o.vc+lo*z
    out,tp=B.run(o,V,ST,SW,seed+1000,PK,np.float64,burn=BURN); R.e,R.r,_=fdiag(out); N=ST*G*8; b2=polish(S,lb,ub,k,full(o,o.vc)); Y=full(o,out.reshape(-1,o.n).T); Y[k]=b2[k][:,None]+o.N0@(Y[k][o.nb_]-b2[k][o.nb_][:,None]); R.v=Y; R.o=o; R.g=(w[:,None]*np.abs(Y)).sum(0); mv_=out.reshape(-1,o.n).std(0)>1e-9
    say(f"{label}: dimension {o.d}, least total {R.gmin:.4g}, budget {C:.4g}, total {R.g.mean():.4g} (sd {R.g.std():.2g}); ESS min {R.e[mv_].min():.0f} of {N}, R-hat max {R.r[mv_].max():.4f}; balance {max(np.abs(S@Y[:,a:a+1000]).max() for a in range(0,N,1000)):.1e}, bound violation {max((lb[:,None]-Y).max(),(Y-ub[:,None]).max()):.1e}; chains {tp:.0f}s, all {time.time()-T0:.0f}s"); return R
def demo(C=250.0):
    h=load_hg(); l0,u0=healthy(h,[]); m0,d0=loopset(h,l0,u0); r0,e0=unlimited(h,l0,u0); lb,ub=healthy(h); lc,d=loopset(h,lb,ub); r1,e1=unlimited(h,lb,ub); J=np.flatnonzero(lc); it=np.ones(len(lb),bool); it[h.ex]=False; md=lambda A:np.median(np.abs(A),1)
    say(f"can loop: {m0.sum()} reactions, dimension {d0}; stopped only by 1000: {r0.sum()}, {e0}. After the six corrections: {len(J)}, {d}; {r1.sum()}, {e1}. PAH can loop: {bool(m0[h.ix['MAR08539']])}")
    R=sample2(h.S,lb,ub,h.rx,seed=1,label="uniform",T=3,slow=False); Y=R.v; ref=(Y.mean(1),Y.std(1)); q=np.abs(Y[it&~lc]).sum(0); say(f"typical |flux|>10: {(md(Y)>10).sum()} reactions; total internal flux {np.abs(Y[it]).sum(0).mean():.4g}")
    for keep in (True,False): W,ok,t=completeall(h.S,J,lb,ub,Y,keep); say(f"loops removed, directions of the draw kept={keep}: {t:.0f}s, optimal {ok.sum()}, typical |flux|>10: {(md(W)>10).sum()}, total internal {(q+np.abs(W).sum(0)).mean():.1f} (sd {(q+np.abs(W).sum(0)).std():.1f}), balance {np.abs(h.S[:,J]@(W-Y[J])).max():.1e}")
    w=it.astype(float); R=sampleb(h.S,lb,ub,h.rx,w,C=C,label="budget"); say(f"budget: typical |flux|>10: {(md(R.v)>10).sum()}; loop-free reactions against the uniform sample {shift(R.v,ref,~lc)}"); W,ok,t=completeall(h.S,J,lb,ub,R.v); say(f"budget, loops removed: total internal {(np.abs(R.v[it&~lc]).sum(0)+np.abs(W).sum(0)).mean():.1f}, optimal {ok.sum()}")
import urllib.request
from scipy.sparse.linalg import splu
GEM22="https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/v2.2.0/model/Human-GEM.mat"                       # CC-BY-4.0
HEPG2="https://raw.githubusercontent.com/SysBioChalmers/LiverCellMetabolismSimulation/HEAD/confidenceIntervalls/output/pooledData/hepg2-%s.tsv"  # MIT, PNAS 2020 doi 10.1073/pnas.1919250117
def web(u): return urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Mozilla/5.0 generic-research-client"}),timeout=120).read()
def load_gem(src):
    "same object as load_hg(), from any Human-GEM .mat (path or bytes in memory)"
    m=load_mat_model(src); h=HG(); h.S=sp.csc_matrix(m.S); h.lb=np.asarray(m.lb,float).copy(); h.ub=np.asarray(m.ub,float).copy(); h.rx=np.array(m.rxns); h.ix={r:i for i,r in enumerate(m.rxns)}
    h.nm=m.str_field("rxnNames"); h.mn=m.str_field("metNames"); cs=m.str_field("comps"); cp=np.asarray(m.fields["metComps"]).ravel().astype(int); h.mc=[cs[c-1] for c in cp]; h.gr=m.str_field("grRules"); h.ss=np.array(m.str_field("subSystems"))
    h.mi={(a,b):i for i,(a,b) in enumerate(zip(h.mn,h.mc))}; h.ex=np.flatnonzero(np.diff(h.S.indptr)==1); h.exof={h.S.indices[h.S.indptr[j]]:j for j in h.ex}; h.EX=lambda name,c="e":h.exof[h.mi[(name,c)]]
    def eq(r):
        j=h.ix[r]; a,b=h.S.indptr[j],h.S.indptr[j+1]; t=lambda neg:" + ".join((f"{abs(v):g} " if abs(v)!=1 else "")+h.mn[i]+"["+h.mc[i]+"]" for i,v in zip(h.S.indices[a:b],h.S.data[a:b]) if (v<0)==neg); return t(True)+(" <=> " if h.lb[j]<0 else " => ")+t(False)
    h.eq=eq; return h
def loops(h,lb,ub,seed=0):
    "reactions that can carry flux with every exchange closed (internal loops) and the dimension of that set"
    l=np.where(lb<0,-1000.,0.); u=np.where(ub>0,1000.,0.); l[h.ex]=u[h.ex]=0; L=conetight(h.S,l,u,verbose=False); k=L.k
    if len(k)==0: return k,0
    Q=sp.csr_matrix(h.S[:,k]); Q=sp.csc_matrix(Q[np.flatnonzero(np.diff(Q.indptr))]); A0,r,c=ruiz(Q); m,n=A0.shape; K=sp.bmat([[sp.identity(n),A0.T],[A0,-1e-11*sp.identity(m)]],format="csc")
    x=splu(K).solve(np.r_[np.random.default_rng(seed).normal(size=n),np.zeros(m)])[:n]; return k[np.abs(x)>1e-6],len(k)-exact_rank(Q)[0]
def loopfree(h,lb,ub,keep=(),seed=5,T=3):
    """convex, loop-free part of {S v=0, lb<=v<=ub}. (1) reference flux with all exchanges in use; (2) least total flux with the same exchanges: no loop; (3) potentials mu (linear program): every loop reaction in use runs downhill;
    (4) each reversible loop reaction keeps only its downhill direction, one-way loop reactions that would run uphill are closed: no loop can remain, because the driving forces add up to zero around a loop; (5) every direction that reopens no loop is given back."""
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
    nf=sum(1 for j in F if rev[j] and (l2[j],u2[j])!=(lb[j],ub[j])); nc=sum(1 for j in F if not rev[j] and (l2[j],u2[j])!=(lb[j],ub[j]))
    say(f"loop-free set (seed {seed}): {st}/{s2}; loops {len(J)} reactions, dimension {dJ} -> {loops(h,l2,u2)[1]}; reversible reactions held to one direction {nf}, one-way reactions closed {nc}, directions given back {back}"); return l2,u2
def hepg2(cond="6"):
    "measured exchange rates of HepG2 cells: name -> (best estimate, low, high) in mmol/gDW/h (95 % intervals), growth in 1/h"
    D={}
    for l in web(HEPG2%cond).decode().strip().split("\n")[1:]: a,f,x,y=l.split("\t"); a=a.replace("[s]",""); s=1.0 if a=="biomass" else 1e-3; D[a]=(float(f)*s,min(float(x),float(y))*s,max(float(x),float(y))*s)
    return D
def cellbounds(h,cond="6",o2=2.0,atp=1.0):
    "Human-GEM with the measured HepG2 intervals as bounds; o2 (cap, mmol/gDW/h) and atp (maintenance) are assumptions; every other uptake closed except vitamins, essential fats, water, phosphate, sulfate, iron"
    D=hepg2(cond); lb,ub=h.lb.copy(),h.ub.copy(); lb[h.ex]=0
    for a in VIT: lb[h.EX(a)]=-0.01
    for a in FREE: lb[h.EX(a)]=-10.0
    lb[h.EX("O2")]=-o2; ub[h.EX("hydroxide")]=0; lb[h.ix["MAR03964"]]=atp
    for a,(f,x,y) in D.items(): j=h.ix["MAR13082"] if a=="biomass" else h.EX(a); lb[j],ub[j]=x,y
    return lb,ub,D
def table(R,l,u,h,ids):
    med=np.median(np.abs(R.v),1); print("   ok:",{k:R.ok[k] for k in ("dim","exact","ess","rhat","bad","balance","violation")}); print(f"   median |flux| > 10: {int((med>10).sum())}, > 1: {int((med>1).sum())}, > 0.1: {int((med>.1).sum())}; largest |flux| in any draw {np.abs(R.v).max():.4g} mmol/gDW/h")
    for a,j in ids.items(): q=np.percentile(R.v[j],[5,50,95])*1000; print(f"      {a:18s} 5/50/95 % {q[0]:10.3f} {q[1]:10.3f} {q[2]:10.3f}  bounds [{1000*l[j]:.4g}, {1000*u[j]:.4g}] umol/gDW/h")
def watch(h): return {"growth (1/1000h)":h.ix["MAR13082"],"ATP hydrolysis":h.ix["MAR03964"],"PAH":h.ix["MAR08539"],"glucose":h.EX("glucose"),"lactate":h.EX("L-lactate"),"O2":h.EX("O2"),"phenylalanine":h.EX("phenylalanine"),"tyrosine":h.EX("tyrosine"),"phenylpyruvate":h.ix["MAR11438"],"phenyllactate":h.ix["MAR10440"],"phenylacetate":h.ix["MAR10439"],"phenylacetylgln":h.ix["MAR09391"],"2-OH-phenylacetate":h.ix["MAR11440"]}
DEVEL_REMOVED="03120 03167 03168 03255 04007 04063 04552 04553 06456 06457 06458 06459 06460 06461 06605 06606 06607 06608 07627 07781 07898 07900 08619 09156 09173 09183 09184 09187 09450 09456 09457 09461 09642 09691 09820 09822 09827 09829 09834 09836 09837 09840 09841 09842 09845 09849 09850 09860 09862 09864 09866 09867 09927 10396 10441 11319 11349 11905 11906 12125".split()  # gone from the develop branch after 2.2.0 (pull requests 1206, 1207)
# adult human liver, overnight fast; mmol per gram DRY liver per hour; uptake through an exchange is negative
import re,io,zipfile
KG,WET,DRY=70.0,1500.0,0.27                      # body kg; g wet liver (men 1561 PMID 22182984, women 1288 PMID 26108038); dry share = 1 - 0.734 water (PMC2661039)
GDW=WET*DRY; F=60.0/GDW                          # 405 gDW; 1 mmol/min per liver = 0.148 mmol/gDW/h
FKH=KG/GDW/1000; FKM=60*FKH                      # umol/kg/h and umol/kg/min -> mmol/gDW/h
GD=lambda g,mw:g/mw*1000/24/GDW                  # g/day per liver -> mmol/gDW/h
QB=1.5; CE=lambda uM:QB*uM/1000*F                # physical ceiling 1.5 L/min x plasma uM (splanchnic flow 0.66-1.33 PMID 16373281, 1.1 PMID 34330201; 1.5 = rounded up)
# fasting plasma, uM (Psychogios 2011 PMC3040193; glutamine PMID 2377079; citrulline, taurine, GSH, hypoxanthine from the HMDB blood table of the COBRA Toolbox)
PL=dict(arginine=114,histidine=131,lysine=179,methionine=30,tryptophan=54.5,glycine=325,serine=160,threonine=128,aspartate=21,glutamate=97,asparagine=82,glutamine=620,isoleucine=61,leucine=99,proline=198,valine=212,cysteine=33.5,cystine=63,citrulline=55,ornithine=67,taurine=50)
OT={"pyruvate":64,"acetate":42,"choline":14.5,"citrate":114,"betaine":72,"dimethylglycine":3.7,"L-carnitine":45.7,"O-acetylcarnitine":5.5,"inositol":23,"hypoxanthine":8,"formate":33,"GSH":4,"nicotinamide":0.45,"sulfate":300,"Pi":1100}
UP=["taurine","threonine","serine","glycine","lysine","histidine","arginine","citrulline"]     # measured net uptake (PMID 3193901, 17209193)
AAT=["alanine","phenylalanine","tyrosine"]+list(PL)
# six reactions of Human-GEM 2.1.1 that open routes a hepatocyte does not have: (lb, ub, why); None = leave as it is
FIX={"MAR06627":(0,None,"the dTDP copy of pyruvate kinase is reversible: it makes PEP from pyruvate and skips PEPCK; the other copies are irreversible"),"MAR04595":(None,0,"xylulokinase must not run backwards and make ATP"),
     "MAR20070":(0,0,"sedoheptulose bisphosphatase without a gene skips FBPase; in mammals it is a side activity of FBPase PMID 20624, 212415"),"MAR13087":(0,0,"cis-aconitate decarboxylase: ACOD1 has 0.0 nTPM in liver (HPA v26)"),
     "MAR07628":(0,0,"Phe to phenylacetamide: EPX has 0.2 nTPM in liver (HPA v26)"),"MAR04681":(0,0,"Phe decarboxylation closed: phenylacetate comes from gut microbes PMID 32142679 (judgement)")}
def refine(h):
    "what the fasted liver needs and Human-GEM 2.1.1 lacks, in memory: two balanced reactions and three rows that tie measured totals together"
    if "LIV_PYGL" in h.ix: return h
    def col(rid,cf,name):
        n=h.S.shape[1]; v=np.zeros(h.S.shape[0])
        for k,x in cf.items(): v[k]=x
        h.S=sp.csc_matrix(sp.hstack([h.S,sp.csc_matrix(v[:,None])])); h.rx=np.append(h.rx,rid); h.ix[rid]=n; h.nm.append(name); h.gr.append(""); h.ss=np.append(h.ss,"liver refinement"); h.lb=np.append(h.lb,0.0); h.ub=np.append(h.ub,1000.0)
    def total(rid,cf,name):
        r=np.zeros((1,h.S.shape[1]))
        for j,x in cf.items(): r[0,j]=x
        h.S=sp.csc_matrix(sp.vstack([h.S,sp.csc_matrix(r)])); h.mn.append(name); h.mc.append("total"); i=h.S.shape[0]-1; h.mi[(name,"total")]=i; col(rid,{i:-1.0},name)
    m=lambda n,c="c":h.mi[(n,c)]
    col("LIV_PYGL",{m("glycogen"):-1,m("Pi"):-1,m("glucose-1-phosphate"):1},"glycogen phosphorylase (generic glycogen)")
    col("LIV_VTAG",{m("NEFA blood pool in","e"):-3,m("sn-glycerol-3-phosphate"):-1,m("ATP"):-3,m("H2O"):-1,m("TAG-VLDL pool","r"):1,m("Pi"):1,m("AMP"):3,m("PPi"):3,m("H+"):3},"VLDL triacylglycerol from plasma NEFA (ACSL, GPAT, AGPAT, LPIN, DGAT, MTTP lumped)")
    total("LIV_AA",{h.EX(n):-1.0 for n in AAT},"total amino acid uptake"); total("LIV_KB",{h.EX("acetoacetate"):1.0,h.EX("(R)-3-hydroxybutanoate"):1.0},"total ketone output"); total("LIV_GNG",{h.EX("glucose"):1.0,h.EX("glycogen"):1.0},"gluconeogenesis = glucose output - glycogen used"); return h
def liver_bounds(h,condition="healthy",cap=10.0,ex=0.25,fix=True):
    "lb, ub for healthy, mild or pku. Exchanges not listed are closed. cap: limit of internal fluxes. ex: share of the flow ceiling where no exchange was measured. h.rows keeps (id, name, lb, ub, source)"
    refine(h); lb=np.clip(h.lb,-cap,cap); ub=np.clip(h.ub,-cap,cap); lb[h.ex]=0; ub[h.ex]=0; h.rows=[]
    def put(j,l,u,why): lb[j],ub[j]=l,u; h.rows.append((str(h.rx[j]),h.nm[j] or h.eq(h.rx[j]),l,u,why))
    IN=lambda n,lo,hi,why:put(h.EX(n),-hi,-lo,why); OUT=lambda n,lo,hi,why:put(h.EX(n),lo,hi,why); BOTH=lambda n,u,s,why:put(h.EX(n),-u,s,why); R=lambda r,lo,hi,why:put(h.ix[r],lo,hi,why)
    # 1 measured exchange (hepatic-vein catheters and tracers)
    IN("O2",1.41*F,2.77*F,"splanchnic O2, mmol/min: 2.18 (1.41-3.31) PMID 16373281; 2.35 PMID 7614813; 62 mL/min = 2.77 PMID 8177052")
    OUT("glucose",.53*F,.96*F,"glucose output, mmol/min: 0.53 PMID 3193901; 0.73 PMID 10831183; 0.96 PMID 10469012")
    IN("glycogen",.20*F,.50*F,"glycogenolysis 40 +- 10 % of 10 umol/kg/min PMID 10070020; upper end 52 % of 0.96 mmol/min"); R("LIV_GNG",.35*F,.53*F,"gluconeogenesis 54-60 % PMID 10070020, 64 +- 5 % PMID 1948033, of 0.73 mmol/min")
    IN("L-lactate",4.3*FKM,7.1*FKM,"lactate uptake 5.7 +- 0.7 umol/kg/min PMID 10831183"); IN("alanine",1.6*FKM,.168*F,"alanine uptake 1.8 +- 0.1 umol/kg/min PMID 10831183; 0.140 mmol/min + 20 % (COBRA Toolbox, after Frayn)")
    IN("glycerol",.049*F,.147*F,"glycerol uptake 0.7 umol/kg/min PMID 10831183 to 111 + 36 umol/min PMID 10329980")
    IN("NEFA blood pool in",.082*F,.35*F,"NEFA uptake 5.5-9.0 umol/100 mL/min PMID 17053033; upper end = sum of measured sinks (judgement)")
    R("LIV_KB",.149*F,.335*F,"ketone production 206 +- 57 and 294 +- 41 umol/min PMID 2336923"); OUT("acetoacetate",0,.225*F,"part of the ketone total, about equal shares PMID 4430728"); OUT("(R)-3-hydroxybutanoate",0,.225*F,"part of the ketone total, about equal shares PMID 4430728")
    OUT("urea",196*FKH,285*FKH,"urea production 224 +- 14 and 261 +- 12 umol/kg/h PMID 6742113"); IN("NH4+",.012*F,CE(80),"net splanchnic 12 umol/min PMID 4042572; ceiling flow x 80 uM (HMDB)")
    R("LIV_AA",.143*F,.319*F,"total amino acid uptake 231 +- 44 umol/min PMID 3193901")
    # 2 secreted products
    OUT("albumin",GD(5.2,69000),GD(16.2,69000),"albumin 74 mg/kg/day PMID 10642360 to 13.8 + 2.4 g/day PMID 16443881"); OUT("fibrinogen",GD(1.2,300000),GD(2.0,300000),"fibrinogen 1.6 +- 0.2 g/day PMID 16443881")
    OUT("[apotransferin]",GD(.42,79570),GD(.62,79570),"transferrin 7.4 +- 0.7 mg/kg/day PMID 11316861"); OUT("apoA1",GD(.46,28100),GD(1.11,28100),"apoA-I 11.2 +- 2.3 mg/kg/day PMID 10428988")
    OUT("antitrypsin",GD(.92,52000),GD(1.49,52000),"antitrypsin: 0.26-0.28 of the plasma pool per day PMID 301079, 307478 x 3 L x 1.48 +- 0.30 g/L PMID 10562938")
    OUT("VLDL",.0087*F/10385,.108*F/10385,"VLDL-TAG 2.9 umol/L/min x 3 L PMID 12475756 to 78 + 30 umol/min PMID 22752024; 10385 TAG per particle")
    OUT("urate",0,GD(.872,168.1),"uric acid turnover 612-872 mg/day PMID 1117839"); BOTH("cholesterol",GD(.6,386.65),GD(.6,386.65),"biliary cholesterol 600 mg/day PMID 8704015")
    for n in ["glycocholate","taurocholate","glycochenodeoxycholate","taurochenodeoxycholate"]: OUT(n,0,GD(.202,450),"bile acid synthesis: 17.6 mg/day is 8.7 % of the total PMID 10393204")
    # 3 measured internal fluxes, maintenance, closed routes
    R("MAR04145",.35*.06/DRY,.51*.06/DRY,"citrate synthase: TCA flux 0.43 +- 0.04 umol/g wet/min PMID 24317120"); R("MAR04143",.38*.06/DRY,.82*.06/DRY,"pyruvate carboxylase: anaplerosis 0.60 +- 0.11 umol/g wet/min PMID 24317120")
    R("MAR03964",.34,1.48,"ATP for pumps, contraction, protein turnover: 45-100 % of the ATP made from O2; shares from PMID 9234964 (judgement)"); R("MAR13082",0,0,"adult hepatocytes do not grow: secretion and maintenance replace biomass")
    for r in ["MAR00006","MAR00007","MAR00008"]: R(r,0,0,"lipoprotein lipase works on capillaries, not in the hepatocyte (LPL 0.7 nTPM in liver, HPA v26)")
    for r,(l,u,why) in (FIX if fix else {}).items(): j=h.ix[r]; put(j,lb[j] if l is None else l,ub[j] if u is None else u,why)
    # 4 exchange not measured: a share of flow x plasma (measured extraction: citrulline 8 %, arginine 12 % PMID 17209193; Phe 13 %, Tyr 20 % PMID 10655515)
    for n,c in PL.items(): BOTH(n,ex*CE(c),0 if n in UP else ex*CE(c),"%g x flow x plasma %g uM%s"%(ex,c,"; net uptake measured" if n in UP else ""))
    for n,c in OT.items(): BOTH(n,ex*CE(c),ex*CE(c),"%g x flow x plasma %g uM"%(ex,c))
    IN("guanidinoacetate",0,CE(2.4),"kidney to liver, plasma 2.4 uM PMID 17928413"); OUT("creatine",0,CE(2.4),"made from guanidinoacetate PMID 17928413")
    IN("linoleate",0,ex*CE(84),"essential; plasma 84 uM PMC3040193"); IN("linolenate",0,ex*CE(34.3),"essential; up to 34 uM (HMDB)")
    BOTH("H2O",2,2,"not limiting"); BOTH("H+",1,1,"not limiting"); OUT("CO2",0,1,"free; HCO3- closed so that CO2 carries the net flux")
    # 5 phenylalanine and tyrosine
    pah,phe,tyr,ta,pa=dict(healthy=((1.6*F/1000,6.33*FKH),(7.1,11.9),1.0,1.3,4.0),mild=((.95*FKH,5.3*FKH),(4.0,11.9+7*KG/60),53.3/64,7.0,4.0*2.6),pku=((.13*.37*FKH,.95*FKH),(4.0,11.9+14.7*KG/60),41.1/64,14.7,4.0*2.6))[condition]
    R("MAR08539",*pah,"PAH: healthy 3.0 - 1.4 umol/min splanchnic PMID 10655515 to 6.33 umol/kg/h whole body PMID 9637722; classic 0.13-0.95 umol/kg/h PMID 9637722; mild up to 5.3 PMID 2365821")
    IN("phenylalanine",phe[0]*F/1000,phe[1]*F/1000,"splanchnic Phe uptake 9.5 +- 1.2 umol/min PMID 10655515; PKU adds the transaminase capacity"); IN("tyrosine",11.7*tyr*F/1000,16.9*tyr*F/1000,"splanchnic Tyr uptake 14.3 +- 1.3 umol/min PMID 10655515, scaled by plasma Tyr 64 / 53.3 / 41.1 uM PMID 10870846")
    t=ta*FKH; R("MAR06725",0,t,"Phe transamination at plasma Phe 0.06 / 0.4 / 1.2 mM with Vmax 0.063 mmol/L/h, Km 1.37 mM PMC8298439"); R("MAR01616",0,0,"mitochondrial copy closed so that the rate is counted once")
    for n in ["phenylpyruvate","Phenyllactate","2-hydroxyphenylacetate"]: OUT(n,0,t,"at most the transamination flux")
    IN("phenylacetate",0,ex*CE(pa),"made by gut microbes, conjugated in the liver PMID 32142679; PKU x 2.6 PMC10343293"); OUT("phenylacetylglutamine",0,ex*CE(pa),"plasma up to 4 uM (HMDB); PKU x 2.6 PMC10343293")
    for n in ["4-hydroxyphenylpyruvate","4-hydroxyphenyllactate"]: OUT(n,0,ex*CE(1.0),"%g x flow x plasma 1 uM (HMDB)"%ex)
    return lb,ub
def measured(h,condition):
    "means and uncertainties, mmol/gDW/h: {reaction id: (mean, sd)}; same sources as liver_bounds"
    e=lambda n:str(h.rx[h.EX(n)]); ta=dict(healthy=1.3,mild=7.0,pku=14.7)[condition]*FKH
    M={e("O2"):(-2.0*F,.3*F),e("glucose"):(.73*F,.08*F),"LIV_GNG":(.43*F,.04*F),e("L-lactate"):(-5.7*FKM,.7*FKM),e("alanine"):(-1.8*FKM,.1*FKM),e("glycerol"):(-.08*F,.03*F),e("NEFA blood pool in"):(-.109*F,.06*F),"LIV_KB":(.25*F,.05*F),e("(R)-3-hydroxybutanoate"):(.125*F,.03*F),e("urea"):(242*FKH,19*FKH),"LIV_AA":(.231*F,.044*F),
       e("albumin"):(GD(10,69000),GD(2,69000)),e("fibrinogen"):(GD(1.6,300000),GD(.2,300000)),e("[apotransferin]"):(GD(.52,79570),GD(.05,79570)),e("antitrypsin"):(GD(1.2,52000),GD(.25,52000)),e("apoA1"):(GD(.78,28100),GD(.16,28100)),e("VLDL"):(.054*F/10385,.035*F/10385),
       "MAR04145":(.43*.06/DRY,.04*.06/DRY),"MAR04143":(.60*.06/DRY,.11*.06/DRY),"MAR06725":(.5*ta,.25*ta)}   # half of the whole-body transamination in the liver: judgement
    if condition=="healthy": M.update({"MAR08539":(3.0*F/1000,.7*F/1000),e("phenylalanine"):(-9.5*F/1000,1.2*F/1000),e("tyrosine"):(-14.3*F/1000,1.3*F/1000)})
    if condition=="pku": M.update({"MAR08539":(.4*FKH,.2*FKH),e("tyrosine"):(-14.3*41.1/64*F/1000,1.3*41.1/64*F/1000)})
    return M
def close_blocked(S,lb,ub,seed=0):
    "closes fluxes that the balances force to zero although their bounds allow both signs; certificate: the exact dimension does not change"
    from scipy.sparse.linalg import lsqr
    k=conetight(S,lb,ub,verbose=False).k; A=sp.csr_matrix(ruiz(S[:,k])[0]); rng=np.random.default_rng(seed); big=np.zeros(len(k))
    for _ in range(3): g=rng.normal(size=len(k)); big=np.maximum(big,np.abs(g-lsqr(A,A@g,atol=1e-14,btol=1e-14,iter_lim=20000)[0]))
    B=big<1e-7; d=(len(k)-exact_rank(S[:,k])[0],int((~B).sum())-exact_rank(S[:,k[~B]])[0]); l,u=lb.copy(),ub.copy()
    if d[0]==d[1]: l[k[B]]=0; u[k[B]]=0
    return l,u,int(B.sum()),d
def reconcile(h,S,lb,ub,M):
    "flux closest to all measured means (least sum of |v - mean|/sd): status, {id: (mean, sd, reconciled, z)}"
    ids=list(M); J=np.array([h.ix[r] for r in ids]); c=np.array([M[r][0] for r in ids]); sd=np.array([M[r][1] for r in ids]); m=len(J); n=S.shape[1]; A0,r,cs=ruiz(S)
    E=sp.csc_matrix((cs[J]/sd,(np.arange(m),J)),shape=(m,n)); A=sp.bmat([[sp.csc_matrix(A0),None,None],[E,sp.identity(m),-sp.identity(m)]],format="csc"); b=np.r_[np.zeros(S.shape[0]),c/sd]
    st,x,_=hsolve(A,np.r_[np.zeros(n),np.ones(2*m)],np.r_[lb/cs,np.zeros(2*m)],np.r_[ub/cs,np.full(2*m,1e3)],b,b,dict(solver="ipm",time_limit=100.0)); v=x[:n]*cs
    return st,{a:(b_,s,float(v[j]),float((v[j]-b_)/s)) for a,b_,s,j in zip(ids,c,sd,J)}
HPA=__import__("os").path.expanduser("~")+"/data/pku_infant_wbm/raw/HPA_v26/rna_tissue_consensus.tsv.zip"
def liver_genes(h,lb,ub,off=(),cut=1.0,keep=("MAR06916","MAR06914")):
    "optional: closes every reaction whose gene rule is false without the genes below `cut` nTPM in liver (HPA v26) and the genes `off`. ATP synthase and cytochrome oxidase stay open: their rules ask for isoforms that liver lacks"
    if not hasattr(h,"tpm"): z=zipfile.ZipFile(HPA); h.tpm={a[0]:float(a[3]) for a in (x.split("\t") for x in io.TextIOWrapper(z.open(z.namelist()[0]))) if a[2]=="liver"}
    dead=set(off)|{g for g in set(re.findall(r"ENSG\d+"," ".join(map(str,h.gr)))) if h.tpm.get(g,99)<cut}; l,u=lb.copy(),ub.copy(); n=0
    for j,g in enumerate(h.gr):
        if "ENSG" in str(g) and h.rx[j] not in keep and not eval(re.sub(r"ENSG\d+",lambda q:str(q.group(0) not in dead),str(g))): n+=int(l[j]<u[j]); l[j]=u[j]=0
    return l,u,n
IEM=dict(PCK1="ENSG00000124253",PCK2="ENSG00000100889",PC="ENSG00000173599",FBP1="ENSG00000165140",CPS1="ENSG00000021826",OTC="ENSG00000036473",ASS1="ENSG00000130707",ASL="ENSG00000126522",SLC25A15="ENSG00000102743",HMGCS2="ENSG00000134240",HMGCL="ENSG00000117305",CPT1A="ENSG00000110090",CPT2="ENSG00000157184",SLC25A20="ENSG00000178537",ETFDH="ENSG00000171503",APOB="ENSG00000084674")
def inborn(h,fix=True,cut=1.0):
    "inborn-error test in the healthy fasted liver: with the enzyme lost, a faithful model must be infeasible. Returns {gene: status}"
    lb,ub=liver_bounds(h,"healthy",fix=fix); out={}
    for nm in ["none","PCK1+PCK2"]+[g for g in IEM if g!="PCK2"]+["G6PC1"]:
        l,u,_=liver_genes(h,lb,ub,{IEM[g] for g in nm.split("+") if g in IEM},cut)
        if nm=="G6PC1": l[h.ix["MAR04521"]]=u[h.ix["MAR04521"]]=0      # the isozyme G6PC3 does not rescue patients
        out[nm]=conetight(h.S,l,u,verbose=False).st2
    return out
def prepare(h,condition,w=.5,cap=10.0,genes=False):
    "bounds ready to sample. w=None: the full measured ranges; otherwise the reconciled means +- w sd. genes=True adds the liver expression filter"
    lb,ub=liver_bounds(h,condition,cap); lb,ub,ng=liver_genes(h,lb,ub) if genes else (lb,ub,0); l,u,nb,d=close_blocked(h.S,lb,ub); st,T=reconcile(h,h.S,l,u,measured(h,condition))
    if w is not None:
        for r,(b,s,v,z) in T.items(): j=h.ix[r]; l[j],u[j]=max(l[j],v-w*s),min(u[j],v+w*s)
    L=conetight(h.S,l,u,verbose=False); return l,u,dict(cone=L.st2,slack=round(L.z,3),inside=L.inside,dimension=d,blocked=nb,closed_by_genes=ng,reconcile=st,moved={r:round(x[3],2) for r,x in T.items() if abs(x[3])>.01})

def relax(h,lb,ub):
    "smallest total relative change of the bounds in h.rows that restores feasibility: (total, [(id, lb, ub, flux needed)]); total 0 = feasible"
    ids=[r[0] for r in h.rows if lb[h.ix[r[0]]]<ub[h.ix[r[0]]] and r[0] not in FIX]; J=np.array([h.ix[r] for r in ids]); sc=np.maximum(np.abs(lb[J]),np.abs(ub[J])); m=len(J); S=h.S; n=S.shape[1]; A0,_,cs=ruiz(S); l,u=lb.copy(),ub.copy(); l[J]=np.minimum(h.lb[J],lb[J]); u[J]=np.maximum(h.ub[J],ub[J])
    E=sp.csc_matrix((cs[J]/sc,(np.arange(m),J)),shape=(m,n)); A=sp.bmat([[sp.csc_matrix(A0),None,None],[E,sp.identity(m),-sp.identity(m)]],format="csc"); z=np.zeros(S.shape[0])
    st,x,_=hsolve(A,np.r_[np.zeros(n),np.ones(2*m)],np.r_[l/cs,np.zeros(2*m)],np.r_[u/cs,np.full(2*m,1e4)],np.r_[z,lb[J]/sc],np.r_[z,ub[J]/sc],dict(solver="simplex",time_limit=100.0))
    if st!="Optimal": return None,[st]
    v=x[:n]*cs; e=x[n:n+m]+x[n+m:]; return float(e.sum()),[(ids[i],float(lb[J[i]]),float(ub[J[i]]),float(v[J[i]])) for i in np.argsort(-e) if e[i]>1e-6]
def inborn(h,fix=True,cut=1.0):
    "inborn-error test in the healthy fasted liver: without the enzyme a faithful model must lose a measured function. {gene: [] if nothing is lost, else what is lost}"
    lb,ub=liver_bounds(h,"healthy",fix=fix); out={}
    for nm in ["none","PCK1+PCK2"]+[g for g in IEM if g!="PCK2"]+["G6PC1"]:
        l,u,_=liver_genes(h,lb,ub,{IEM[g] for g in nm.split("+") if g in IEM},cut)
        if nm=="G6PC1": l[h.ix["MAR04521"]]=u[h.ix["MAR04521"]]=0      # the isozyme G6PC3 does not rescue patients
        t,V=relax(h,l,u); out[nm]=V if t is None else [h.nm[h.ix[r]].replace("Exchange of ","")+" %.3g instead of %.3g..%.3g"%(v,a,b) for r,a,b,v in V] if t>1e-6 else []
    return out
import csv
FLIPPED=("MAR04687","MAR08097")          # written the other way round in 2.2.0 and already one-way in the right direction
def curate22(h):
    lb,ub=h.lb.copy(),h.ub.copy(); n=[]
    for r,(a,b) in CURATION.items():
        if r not in h.ix or r in FLIPPED: continue
        j=h.ix[r]; q=(lb[j] if a is None else float(a),ub[j] if b is None else float(b))
        if q!=(lb[j],ub[j]): n.append(r); lb[j],ub[j]=q
    return lb,ub,n
def add_row(h,rid,cf,name,lo=0.0,hi=1000.0):   # a linear constraint lo <= sum(cf v) <= hi, as one row and one extra column
    r=np.zeros((1,h.S.shape[1]))
    for j,x in cf.items(): r[0,j]=x
    h.S=sp.csc_matrix(sp.vstack([h.S,sp.csc_matrix(r)])); c=np.zeros(h.S.shape[0]); c[-1]=-1; h.S=sp.csc_matrix(sp.hstack([h.S,sp.csc_matrix(c[:,None])])); h.mn.append(name); h.mc.append("total"); h.mi[(name,"total")]=h.S.shape[0]-1; h.ix[rid]=len(h.rx); h.rx=np.append(h.rx,rid); h.nm.append(name); h.gr.append(""); h.ss=np.append(h.ss,"liver refinement"); h.lb=np.append(h.lb,lo); h.ub=np.append(h.ub,hi)
DGM="https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/v2.2.0/data/thermodynamics/reactionDeltaG.tsv"
CONC={"ATP":(1,8),"ADP":(.05,2),"AMP":(.005,.5),"GTP":(.1,1),"GDP":(.01,.3),"UTP":(.1,1),"UDP":(.02,.4),"CTP":(.05,.5),"CDP":(.01,.2),"Pi":(1,10),"PPi":(.0005,.02),"CO2":(.5,2),"HCO3-":(5,30),"O2":(.005,.2),"CoA":(.005,3),"acetyl-CoA":(.005,1),"pyruvate":(.02,.5),"PEP":(.02,.5),"L-lactate":(.3,5),"glucose":(1,10),"glutamate":(1,20),"AKG":(.05,2),"OAA":(.0005,.05),"glutamine":(1,10),
 "NAD+":(.1,1),"NADH":(1e-4,2e-3),"NADP+":(1e-4,.01),"NADPH":(.03,.5)}            # mM; working ranges for this test, to be replaced by a sourced table
MITO={"NAD+":(.1,5),"NADH":(.01,1),"NADP+":(1e-4,.05)}; ER={"NADP+":(1e-4,.1)}
def directions(h,rows,default=(.001,10.0),sdmax=10.0,RT=2.579):
    "one-way reactions: the whole range of dG' over the concentration ranges has one sign (two sd of margin)"
    out=[]
    for q in rows:
        r=q["reaction"]
        if r not in h.ix or q["type"]!="single": continue
        j=h.ix[r]; sd=float(q["sd_kJ_per_mol"]); g=float(q["dGm_kJ_per_mol"])
        if not (h.lb[j]<0<h.ub[j]) or sd>sdmax: continue
        a,b=h.S.indptr[j],h.S.indptr[j+1]; lo=hi=g
        for i,x in zip(h.S.indices[a:b],h.S.data[a:b]):
            n,c=h.mn[i],h.mc[i]
            if n in ("H2O","H+"): continue
            u,w=(MITO if c=="m" else ER if c=="r" else {}).get(n) or CONC.get(n) or default; lo+=RT*min(x*np.log(u),x*np.log(w)); hi+=RT*max(x*np.log(u),x*np.log(w))
        if hi+2*sd<0: out.append((r,1,g))
        elif lo-2*sd>0: out.append((r,-1,g))
    return out
def person22(h,cond,seed=None,w=.5,reach=2.0,genes=True):
    "bounds ready to sample. seed None: the average person (reconciled means +- w sd). Otherwise a virtual person: each measured flux drawn from its mean and sd (within +-reach sd), the same draw in every condition; nearest feasible values; +- w sd around them"
    lb,ub=liver_bounds(h,cond,cap=1000.0); ng=0
    if genes: lb,ub,ng=liver_genes(h,lb,ub)
    lb,ub,nb,d=close_blocked(h.S,lb,ub); M=measured(h,cond)
    if seed is not None:
        r=np.random.default_rng([seed,7]); z={k:float(np.clip(r.normal(),-reach,reach)) for k in sorted(set(measured(h,"healthy"))|set(measured(h,"pku")))}; M={k:(m+z[k]*s,s) for k,(m,s) in M.items()}
    st,T=reconcile(h,h.S,lb,ub,M); l,u=lb.copy(),ub.copy()
    for r,(b,s,v,z) in T.items(): j=h.ix[r]; l[j],u[j]=max(l[j],v-w*s),min(u[j],v+w*s)
    return l,u,dict(reconcile=st,closed_by_genes=ng,blocked=nb,dimension=d,moved={r:round(x[3],2) for r,x in T.items() if abs(x[3])>.05})
VITE=("MAR06500","MAR20189","MAR20221")                               # vitamin E quinone cycle that replaces half of the respiratory chain
def union22():
    "refined liver-ready Human-GEM 2.2.0: every correction together. h.log keeps (reaction, reason, old bounds, new bounds)"
    h=load_gem(io.BytesIO(web(GEM22))); h.sym=lambda r:h.gr[h.ix[r]][:20]; h.log=[]
    def put(r,l,u,why):
        if r not in h.ix: return
        j=h.ix[r]; o=(float(h.lb[j]),float(h.ub[j])); q=(o[0] if l is None else float(l),o[1] if u is None else float(u))
        if q!=o: h.lb[j],h.ub[j]=q; h.log.append((r,why,o,q))
    for r,(a,b) in CURATION.items():
        if r not in FLIPPED: put(r,a,b,"defect test")
    for r in VITE: put(r,0,0,"vitamin E bypass")
    for r in DEVEL_REMOVED: put("MAR"+r,0,0,"removed on develop after 2.2.0")
    put("MAR04544",0,0,"lumped copy of two PCBD1 steps"); put("MAR05303",0,None,"one-way on develop")
    rows=list(csv.DictReader(io.StringIO(web(DGM).decode()),delimiter="\t"))
    for r,s,g in directions(h,rows): put(r,0 if s>0 else None,None if s>0 else 0,"direction from the energy table (%.0f kJ/mol)"%g)
    refine(h); add_row(h,"LIV_ATPM",{h.ix["MAR03964"]:1.0,h.ix["MAR06916"]:-0.45},"maintenance ATP above 45 % of the ATP synthase"); return h
RELEASE_THERMO="https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/data/thermodynamics/"
def directions(h,rows,default=(.001,10.0),sdmax=10.0,RT=2.579):
    "one-way reactions that the release's own energies decide for ANY concentration between 1 uM and 10 mM (two sd of margin); reactions on the release's list of unreliable estimates are never touched"
    skip={q["reaction"] for q in csv.DictReader(io.StringIO(web(RELEASE_THERMO+"reversibilityExceptions.tsv").decode()),delimiter="\t")}; out=[]
    for q in rows:
        r=q["reaction"]
        if r not in h.ix or q["type"]!="single" or r in skip: continue
        j=h.ix[r]; sd=float(q["sd_kJ_per_mol"]); g=float(q["dGm_kJ_per_mol"])
        if not (h.lb[j]<0<h.ub[j]) or sd>sdmax: continue
        a,b=h.S.indptr[j],h.S.indptr[j+1]; w=sum(abs(x) for i,x in zip(h.S.indices[a:b],h.S.data[a:b]) if h.mn[i] not in ("H2O","H+"))
        # with every reactant between default[0] and default[1], dG' moves at most RT ln(range) per molecule around 1 mM
        lo=hi=g
        for i,x in zip(h.S.indices[a:b],h.S.data[a:b]):
            if h.mn[i] in ("H2O","H+"): continue
            lo+=RT*min(x*np.log(default[0]),x*np.log(default[1])); hi+=RT*max(x*np.log(default[0]),x*np.log(default[1]))
        if hi+2*sd<0: out.append((r,1,g))
        elif lo-2*sd>0: out.append((r,-1,g))
    return out
