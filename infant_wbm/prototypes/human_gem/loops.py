# Reference copy of one agent's code, as delivered; it expects the names of lab.py in the same namespace.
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
demo()
# known answer: total of the loop cone (dimension d, only signs) follows C*Beta(d,1) under a budget and Gamma(d, rate) under the exponential law
def check():
    h=load_hg(); lb,ub=healthy(h,[]); l=np.where(lb<0,-1e6,0.0); u=np.where(ub>0,1e6,0.0); l[h.ex]=u[h.ex]=0; w=np.ones(len(lb))
    for kw in (dict(C=1000.0),dict(lam=2.0)): R=sampleb(h.S,l,u,h.rx,w,ST=60,SW=20,BURN=400,label=f"loop cone {kw}",**kw); d=R.o.d; print("   total",R.g.mean().round(3),"sd",R.g.std().round(3),"exact",(round(1000*d/(d+1),3),round(1000*(d/((d+1)**2*(d+2)))**.5,3)) if "C" in kw else (d/2,round(d**.5/2,3)))
check()
