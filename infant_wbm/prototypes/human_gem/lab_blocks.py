"""Source blocks of the first sampler library, kept as written. lab.py runs them in its own namespace, some after a small text change; get(tag) returns one."""
BLOCKS = {}

BLOCKS['ALL'] = r'''#ALL-BEGIN-v1
import logging
exec(_get('SBSLIB')); exec(_get('POLY')); exec(_get('MODEL')); exec(_get('OPTI')); exec(_get('HARD')); exec(_get('ECOLI')); exec(_get('LPFIX')); exec(_get('GEO')); exec(_get('EXACT')); exec(_get('ELIM')); logging.getLogger("cobra").setLevel(logging.ERROR)
def massbal(o,V,S,lb,ub): y=full(o,V.transpose(1,0,2).reshape(o.n,-1)); r=np.abs(S@y); g=abs(S)@np.abs(y); return f"mass-balance residual {r.max():.1e} (relative to the metabolite's gross flow {(r/np.maximum(g,1e-9)).max():.1e}), bound violation {max((lb[:,None]-y).max(),(y-ub[:,None]).max()):.1e}"
'''

BLOCKS['ELIM2'] = r'''#ELIM2-BEGIN-v1
_e2=_get('ELIM'); _n2=_new
_a="Fs=sp.csr_matrix(Sk).multiply(Dm).tocsr(); fm=np.asarray(np.abs(Fs).max(1).todense()).ravel(); Fs=sp.csr_matrix(sp.diags(1/fm[fm>0])@Fs[fm>0]); F=Fs.toarray(); t=time.time()"
assert _n2.count(_a)==1
_n2=_n2.replace(_a,"A_,rs_,De=EQ(Sk); F=sp.csr_matrix(A_).toarray(); t=time.time()")              # equilibrated matrix instead of the width-scaled one
_n2=_n2.replace("rref(F,np.argsort(-Dm,kind=\"stable\"),1e-9)","rref(F,np.argsort(-Dm/De,kind=\"stable\"),PIVTOL)").replace("co.data*Dm[bas[co.row]]/Dm[nb_[co.col]]","co.data*De[bas[co.row]]/De[nb_[co.col]]")
_g2={"EQ":ruiz,"PIVTOL":1e-9}; exec(_n2,_g2); build_eq=_g2["build"]
'''

BLOCKS['STAGED'] = r'''#STAGED-BEGIN-v1
_a1="    for q in range(n):\n        j=order[q]; b=0.0; p=-1"
assert _n2.count(_a1)==1
_n3=_n2.replace(_a1,"    used=np.zeros(n,np.int8)\n    for q in range(n*len(TOLS)):\n        j=order[q%n]; b=0.0; p=-1; tol=TOLS[q//n]\n        if used[j]: continue").replace("        piv[r]=j; r+=1","        piv[r]=j; r+=1; used[j]=1; rej[j]=0.0")
_g3={"EQ":ruiz,"PIVTOL":1e-9,"TOLS":(3e-1,1e-1,1e-2,1e-3,1e-4,1e-6,1e-9)}; exec(_n3,_g3); build_st=_g3["build"]
def steperr(o,b,step):  # largest absolute mass-balance error when each free flux moves by its typical slack; one packed basis in class coordinates
    X=sp.csc_matrix((b[2],b[1],b[0]),shape=(o.n,o.d)); k=o.L.k; q=o.c_of[k]; A=sp.csr_matrix(o.S[:,k])@sp.diags(np.where(q>=0,o.c_a[k],0)); P=sp.csr_matrix((np.ones((q>=0).sum()),(np.flatnonzero(q>=0),q[q>=0])),shape=(len(k),o.n)); AX=((A@P)@X).tocsc(); m=np.zeros(o.d); np.maximum.at(m,np.repeat(np.arange(o.d),np.diff(AX.indptr)),np.abs(AX.data)); return m*step
def frees(o,b): X=b; first=np.zeros(o.d,int); return None
'''

BLOCKS['RECENTRE'] = r'''#RECENTRE-BEGIN-v1
def err48(o,w):
    def err(b):
        X=sp.csc_matrix((b[2],b[1],b[0]),shape=(o.n,o.d)); cnt=np.diff(X.tocsr().indptr); fr=np.zeros(o.d,int)
        for j in range(o.d): i=b[1][b[0][j]:b[0][j+1]]; c_=i[(cnt[i]==1)&(b[2][b[0][j]:b[0][j+1]]==1)]; fr[j]=c_[0]
        return steperr(o,b,w[fr]).max()
    return max(err(b) for b in o.L48[::6])
def recentre(S,lb,ub,L,rng,rx=None):   # pilot on the first elimination, then the elimination again at the average of the pilot draws
    o=build_eq(S,lb,ub,rx,L=L); V=start(o,2); X,_=gob(o,V,30,10,20,plain(o)); w=slackw(o,X[10:]); B,_=bases(o,w,4,.7,2.0,rng); X,_=gob(o,V,40,10,30,pack(o,B)); x=full(o,X[10:].reshape(-1,o.n).astype(float).mean(0)); L2=NS(**vars(L)); L2.v=x[L.k]; L2.v0=x[L.free]; L2.v0[L.tight]=L.v0[L.tight]; assert ((L2.v>L2.l)&(L2.v<L2.u)).all(); return build_eq(S,lb,ub,rx,L=L2),L2
'''

BLOCKS['COUPLE'] = r'''#COUPLE-BEGIN-v1
@nb.njit(parallel=True,error_model="numpy")
def swcrn(V,l,u,out,ptr,idx,val,ival,d,Kb,sweeps,seed):   # as swb, but the eight chains of a group receive the SAME random numbers; out: draws x groups x 8 x n
    Gp=V.shape[0]; K=out.shape[0]
    for g in nb.prange(Gp):
        np.random.seed(seed+g); st=np.empty(8,np.uint64); z0=np.uint64(np.random.randint(1,2**62))
        for b in range(8): st[b]=z0
        for s in range(K):
            for q in range(sweeps):
                b=np.random.randint(0,Kb); gb8(V[g],ptr,b*d,(b+1)*d,idx,val,ival,l,u,st)
            for b in range(8):
                for i in range(V.shape[1]): out[s,g,b,i]=V[g,i,b]
def couple(o,V,steps,sweeps,seed,PK):
    out=np.empty((steps,V.shape[0],8,o.n)); t=time.time(); swcrn(V,o.lv,o.uv,out,*PK,sweeps,seed); return out,time.time()-t
def vertices(o,m,rng,nt=None,pull=1e-3):     # m points next to random vertices, in class coordinates
    S,lb,ub=o.S,o.L_lb if hasattr(o,'L_lb') else o.lb,o.ub; k=o.L.k; rep_=k[o.ri]
    def one(c): st,x=lpopt(S,lb,ub,c); return x[rep_]
    cs=[rng.normal(size=S.shape[1]) for _ in range(m)]
    with ThreadPoolExecutor(nt or NTH) as ex: R=list(ex.map(one,cs))
    return np.array([np.clip((1-pull)*x+pull*o.vc,o.lv,o.uv) for x in R])
'''

BLOCKS['SLOW'] = r'''#SLOW-BEGIN-v1
from scipy.sparse.linalg import eigsh,LinearOperator
def slowdirs(o,X,train,k=20,shrink=.05,lag=1):   # slowest linear combinations of the free fluxes, learned on the training chains
    F=o.Nn0; Y=X[:,train][:,:,F].astype(np.float64); N,C,d=Y.shape; mu=Y.mean((0,1)); sd=Y.std((0,1)); sd[sd==0]=1; Y=(Y-mu)/sd
    A=Y.reshape(-1,d); C0=A.T@A/len(A); a=Y[:-lag].reshape(-1,d); b=Y[lag:].reshape(-1,d); C1=a.T@b/len(a); C1=(C1+C1.T)/2; C0[np.diag_indices(d)]+=shrink; L=np.linalg.cholesky(C0)
    M=sl.solve_triangular(L,C1,lower=True,check_finite=False); M=sl.solve_triangular(L,M.T,lower=True,check_finite=False); M=(M+M.T)/2; lam,U=eigsh(M,k=k,which='LA',tol=1e-3); W=sl.solve_triangular(L.T,U[:,::-1],lower=False,check_finite=False); return lam[::-1],W/sd[:,None],F
def judge(tag,o,X,test,W,F,SW):
    y=np.einsum('sci,ik->sck',X[:,test][:,:,F].astype(np.float64),W,optimize=True); e,r,_=fdiag(y); M=y.shape[0]*y.shape[1]; say(f"{tag}: on the held-out chains, sweeps per effective draw {(M*SW/e).round(0).astype(int).tolist()[:12]}, largest R-hat {r.max():.4f}, smallest ESS {e.min():.0f} of {M} draws"); return y,e,r
'''

BLOCKS['SBSLIB'] = r'''#SBSLIB-BEGIN-v1
import json,sys,os,time,warnings,numpy as np,scipy.sparse as sp,scipy.linalg as sl,numba as nb,highspy
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import rankdata,norm,kstest
from types import SimpleNamespace as NS
T00=time.time(); NTH=int(os.environ.get("NUMBA_NUM_THREADS","4"))
def say(*a): print(f"[{time.time()-T00:6.1f}s]",*a,flush=True)
# ---- step 1: the prototype's linear program, same formulation and options
def lptight(S,lb,ub):
    nm,nr=S.shape; free=np.flatnonzero(lb!=ub); nf=len(free); Sf=S[:,free]; l,u=lb[free],ub[free]; I=sp.identity(nf,format="csc"); fixd=np.flatnonzero(lb==ub); bf=-(S[:,fixd]@lb[fixd])
    A=sp.bmat([[Sf,None,None,sp.csc_matrix(-bf[:,None])],[I,-I,None,sp.csc_matrix(-l[:,None])],[-I,None,-I,sp.csc_matrix(u[:,None])]],format="csc"); M=A.shape[0]
    h=highspy.Highs()
    for a,b in dict(output_flag=False,threads=1,solver="ipm",run_crossover="off").items(): h.setOptionValue(a,b)
    lp=highspy.HighsLp(); lp.num_col_=A.shape[1]; lp.num_row_=M; lp.col_cost_=np.r_[np.zeros(nf),-np.ones(2*nf),0.0]; lp.col_lower_=np.r_[np.full(nf,-1e30),np.zeros(2*nf),1.0]; lp.col_upper_=np.r_[np.full(nf,1e30),np.ones(2*nf),1e30]
    lp.row_lower_=np.zeros(M); lp.row_upper_=np.r_[np.zeros(nm),np.full(2*nf,1e30)]; lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=A.indptr; lp.a_matrix_.index_=A.indices; lp.a_matrix_.value_=A.data
    h.passModel(lp); h.run(); st=h.modelStatusToString(h.getModelStatus()); x=np.array(h.getSolution().col_value); t1,t2=x[nf:2*nf],x[2*nf:3*nf]; tight=(t1<1e-6)|(t2<1e-6)
    v0=x[:nf]/x[-1]; v0[tight]=np.where(t1[tight]<1e-6,l[tight],u[tight]); k=free[~tight]; Sk=S[:,k]; v=v0[~tight].copy(); rhs=bf-(S[:,free[tight]]@v0[tight])
    return NS(status=st,free=free,tight=tight,k=k,l=lb[k],u=ub[k],v=v,Sk=Sk,rhs=rhs,t1=t1,t2=t2,v0=v0,scale=x[-1])
@nb.njit(parallel=True,error_model="numpy")
def rref(M,order,tol):
    m,n=M.shape; piv=np.full(m,-1); r=0; pv=np.zeros(m); rej=np.zeros(n)
    for q in range(n):
        j=order[q]; b=0.0; p=-1
        for i in range(r,m):
            if abs(M[i,j])>b: b=abs(M[i,j]); p=i
        if b<=tol: rej[j]=b; continue
        if p!=r:
            for c in range(n): x=M[p,c]; M[p,c]=M[r,c]; M[r,c]=x
        pv[r]=b; x=1/M[r,j]
        nzc=np.flatnonzero(M[r])
        for c in nzc: M[r,c]*=x
        M[r,j]=1.0
        for i in nb.prange(m):
            f=M[i,j]
            if i!=r and f!=0.0:
                for c in nzc: M[i,c]-=f*M[r,c]
                M[i,j]=0.0
        piv[r]=j; r+=1
        if r==m: break
    return r,piv,pv,rej
def csc(X_):
    X_=sp.csc_matrix(X_); X_.sort_indices(); return X_.indptr.astype(np.int64),X_.indices.astype(np.int32),X_.data.copy()
# ---- step 2: elimination, constant fluxes, merging of proportional fluxes (same formulas)
def build(S,lb,ub,names=None,L=None):
    o=NS(); S=sp.csc_matrix(S); lb=np.asarray(lb,float); ub=np.asarray(ub,float); t=time.time()
    L=L or lptight(S,lb,ub); o.L=L; o.t_lp=time.time()-t; k,l,u,v,Sk=L.k,L.l,L.u,L.v,L.Sk; o.S=S; o.lb=lb; o.ub=ub
    Dm=1/np.sqrt(1/(v-l)**2+1/(u-v)**2); o.Dm=Dm
    Fs=sp.csr_matrix(Sk).multiply(Dm).tocsr(); fm=np.asarray(np.abs(Fs).max(1).todense()).ravel(); Fs=sp.csr_matrix(sp.diags(1/fm[fm>0])@Fs[fm>0]); F=Fs.toarray(); t=time.time()
    r,piv,pv,rej=rref(F,np.argsort(-Dm,kind="stable"),1e-9); o.t_el=time.time()-t; o.r=r
    bas=piv[:r]; nb_=np.setdiff1d(np.arange(len(k)),bas); T=-F[:r][:,nb_]; o.smallT=int(((np.abs(T)<1e-10)&(T!=0)).sum()); o.maxT=float(np.abs(T).max()) if T.size else 0; T[np.abs(T)<1e-10]=0; co=sp.coo_matrix(T)
    N0=sp.csr_matrix((np.r_[co.data*Dm[bas[co.row]]/Dm[nb_[co.col]],np.ones(len(nb_))],(np.r_[bas[co.row],nb_],np.r_[co.col,np.arange(len(nb_))])),shape=(len(k),len(nb_))); d=len(nb_); del F
    o.pvmin=float(pv[:r].min()); o.rejmax=float(rej.max()); o.N0=N0; o.nb_=nb_; o.d=d
    gr=defaultdict(list); alpha=np.zeros(len(k))
    for i in range(len(k)):
        a_,b_=N0.indptr[i],N0.indptr[i+1]
        if b_>a_:
            o_=np.argsort(N0.indices[a_:b_]); ix_=N0.indices[a_:b_][o_]; dt=N0.data[a_:b_][o_]; gr[(ix_.tobytes(),np.round(np.log(np.abs(dt/dt[0])),7).tobytes(),np.sign(dt/dt[0]).tobytes())].append(i); alpha[i]=dt[0]
    isn=np.zeros(len(k),bool); isn[nb_]=True
    cls=[sorted(c,key=lambda z:(not isn[z],z)) for c in gr.values()]; n=len(cls); ri=np.array([c[0] for c in cls]); lv=np.empty(n); uv=np.empty(n)
    for q_,c in enumerate(cls):
        a_=alpha[c]/alpha[c[0]]; b_=v[c]-a_*v[c[0]]; x_=(l[c]-b_)/a_; y_=(u[c]-b_)/a_; lv[q_]=np.minimum(x_,y_).max(); uv[q_]=np.maximum(x_,y_).min()
    o.cls=cls; o.alpha=alpha; o.n=n; o.ri=ri; o.lv=lv; o.uv=uv; o.vc=v[ri].copy(); o.names=(np.array(names)[k[ri]] if names is not None else np.array([str(q) for q in k[ri]])); o.csize=np.array([len(c) for c in cls])
    NR=sp.csr_matrix(N0[ri]); cn={int(a):q for q,a in enumerate(ri)}; o.Nn0=np.array([cn.get(int(a),-1) for a in nb_]); assert (o.Nn0>=0).all(); o.B0=np.setdiff1d(np.arange(n),o.Nn0); o.T0=NR[o.B0].toarray(); o.NR=NR
    o.c_of=np.full(S.shape[1],-1); o.c_a=np.zeros(S.shape[1]); o.c_b=np.zeros(S.shape[1]); fl=np.where(lb==ub,lb,0.0); fl[L.free]=L.v0; o.c_b=fl.copy()
    for q_,c in enumerate(cls): j=k[c]; o.c_of[j]=q_; a_=alpha[c]/alpha[c[0]]; o.c_a[j]=a_; o.c_b[j]=v[c]-a_*v[c[0]]
    return o
def flux(o,X,j):  # draws of the original reaction j
    q=o.c_of[j]; return np.full(X.shape[:2],o.c_b[j]) if q<0 else o.c_b[j]+o.c_a[j]*X[:,:,q].astype(float)
def full(o,x):    # one class-level point (n,) or (n,m) to all reactions
    y=x[np.maximum(o.c_of,0)]; a=o.c_a if x.ndim==1 else o.c_a[:,None]; b=o.c_b if x.ndim==1 else o.c_b[:,None]; return b+a*y
# ---- chain kernels, identical to the prototype
def gen(W,ty):
    R=range(W); s=f"def gb(V,ptr,j0,j1,idx,val,ival,l,u,st):\n  for j in range(j0,j1):\n"
    s+="    "+"; ".join(f"p{b}=BIG; m{b}=-BIG" for b in R)+"\n    a0=ptr[j]; a1=ptr[j+1]\n    for p in range(a0,a1):\n      i=idx[p]; iv=ival[p]\n      if iv>0: h=u[i]; g=l[i]\n      else: h=l[i]; g=u[i]\n"
    s+="".join(f"      x{b}=V[i,{b}]\n" for b in R)+"".join(f"      a{b}_=(h-x{b})*iv\n" for b in R)+"".join(f"      c{b}_=(g-x{b})*iv\n" for b in R)+"".join(f"      p{b}=min(p{b},a{b}_)\n" for b in R)+"".join(f"      m{b}=max(m{b},c{b}_)\n" for b in R)
    for b in R: s+=f"    z=st[{b}]; z^=z>>U12; z^=z<<U25; z^=z>>U27; st[{b}]=z; r{b}=TY((z*MUL)>>U11)*INV\n"
    s+="".join(f"    t{b}=m{b}+(p{b}-m{b})*r{b} if p{b}>m{b} else ZERO\n" for b in R)
    s+="    for p in range(a0,a1):\n      i=idx[p]; w=val[p]\n"+"".join(f"      V[i,{b}]+=t{b}*w\n" for b in R)
    g_=dict(BIG=ty(1e30),TY=ty,INV=ty(1.0/2**53),ZERO=ty(0),U12=np.uint64(12),U25=np.uint64(25),U27=np.uint64(27),U11=np.uint64(11),MUL=np.uint64(2685821657736338717)); exec(s,g_); return nb.njit(fastmath=True,error_model="numpy",boundscheck=False)(g_["gb"])
gb8=gen(8,np.float64)
@nb.njit(parallel=True,error_model="numpy")
def swb(V,l,u,out,ptr,idx,val,ival,d,Kb,sweeps,seed):
    Gp=V.shape[0]; K=out.shape[0]
    for g in nb.prange(Gp):
        np.random.seed(seed+g); st=np.empty(8,np.uint64)
        for b in range(8): st[b]=np.uint64(np.random.randint(1,2**62))
        for s in range(K):
            for q in range(sweeps):
                b=np.random.randint(0,Kb); gb8(V[g],ptr,b*d,(b+1)*d,idx,val,ival,l,u,st)
            for b in range(8):
                for i in range(V.shape[1]): out[s,g*8+b,i]=V[g,i,b]
@nb.njit(error_model="numpy",nogil=True)
def mv(T,B,Nn,w,tol,maxp):
    m,d=T.shape; np_=0; worst=0.0; sweep=0
    for sweep in range(60):
        ch=0; worst=0.0
        for j in range(d):
            b=0.0; p=-1
            for i in range(m):
                x=abs(T[i,j])*w[Nn[j]]/w[B[i]]
                if x>b: b=x; p=i
            if b>worst: worst=b
            if b>tol and np_<maxp:
                pvv=T[p,j]; np_+=1; ch+=1
                rows=np.flatnonzero(T[:,j]); cols=np.flatnonzero(T[p,:])
                for i in rows:
                    if i!=p:
                        f=T[i,j]/pvv
                        for c in cols:
                            if c!=j:
                                g=f*T[p,c]; x=T[i,c]-g; T[i,c]=x if abs(x)>1e-11*max(abs(g),abs(T[i,c])) else 0.0
                        T[i,j]=f
                for c in cols:
                    if c!=j: T[p,c]=-T[p,c]/pvv
                T[p,j]=1/pvv; x=B[p]; B[p]=Nn[j]; Nn[j]=x
        if ch==0: break
    return np_,worst,sweep
def tab2csc(o,T,B,Nn):
    X=np.zeros((o.n,o.d)); X[B]=T; X[Nn,np.arange(o.d)]=1; return csc(X)
def pack(o,L):
    of=np.cumsum([0]+[len(b[1]) for b in L]); v_=np.concatenate([b[2] for b in L]); return np.concatenate([b[0][:-1]+q for b,q in zip(L,of)]+[of[-1:]]),np.concatenate([b[1] for b in L]),v_,1/v_,o.d,len(L)
def bases(o,wt,K,sig,tol,rng,nt=None,maxp=20000):
    ws=[wt*np.exp(rng.normal(0,sig,o.n)) for _ in range(K)]
    def one(w):
        T=o.T0.copy(); B=o.B0.copy(); Nn=o.Nn0.copy(); a=mv(T,B,Nn,w,tol,maxp); return tab2csc(o,T,B,Nn),a
    with ThreadPoolExecutor(nt or NTH) as ex: R=list(ex.map(one,ws))
    return [x[0] for x in R],[x[1] for x in R]
def gob(o,V,steps,sweeps,seed,PK,ty=np.float32):
    o_=np.empty((steps,V.shape[0]*8,o.n),ty); t=time.time(); swb(V,o.lv,o.uv,o_,*PK,sweeps,seed); return o_,time.time()-t
def slackw(o,X):
    Xp=X.reshape(-1,o.n)[-4000:].astype(float); w=np.median(np.maximum(np.minimum(Xp-o.lv,o.uv-Xp),0),0); s=Xp.std(0); return np.maximum(w,1e-3*np.maximum(s,1e-12))
def start(o,Gp,x=None): return np.repeat(np.repeat((o.vc if x is None else x)[None,:,None],Gp,0),8,2).copy()
def plain(o): return pack(o,[tab2csc(o,o.T0,o.B0,o.Nn0)])
def prepareb(o,Gp,K,rng,burn=50,V=None,verbose=True,sig=.7,tol=2.0):   # the prototype's two pilots, bases and burn-in
    V=start(o,Gp) if V is None else V; t=time.time(); X,_=gob(o,V,30,10,20,plain(o)); w=slackw(o,X[10:]); L,_=bases(o,w,4,sig,tol,rng); X,_=gob(o,V,40,10,30,pack(o,L)); w=slackw(o,X[10:]); L,pc=bases(o,w,K,sig,tol,rng); PK=pack(o,L); o.t_pil=time.time()-t; o.L48=L; o.pc=pc; t=time.time()
    if burn: gob(o,V,burn,16,40,PK)
    o.t_burn=time.time()-t; o.w=w; return V,w,PK
def warm():      # compile everything on a tiny problem
    S=sp.csc_matrix(np.r_[np.ones(6),-1.0][None,:]); o=build(S,np.r_[np.zeros(6),1.0],np.r_[np.ones(6),1.0]); V,w,PK=prepareb(o,1,2,np.random.default_rng(0),burn=1); return o
# ---- diagnostics, identical to the prototype
def bulk(z):
    N,C,J=z.shape; h=N//2; y=np.concatenate([z[:h],z[-h:]],1); mu=y.mean(0); W=y.var(0,ddof=1).mean(0); B=h*mu.var(0,ddof=1); vp=(h-1)/h*W+B/h; rh=np.sqrt(vp/W)
    f=np.fft.rfft(y-mu,2*h,axis=0); ac=np.fft.irfft(f*np.conj(f),axis=0)[:h].mean(1)/h; rho=1-(W-ac*h/(h-1))/vp; rho[0]=1
    P=rho[:h//2*2].reshape(h//2,2,J).sum(1); P=np.minimum.accumulate(np.where(np.minimum.accumulate(P>0,0),P,0),0); tau=np.maximum(-1+2*P.sum(0),1/np.log10(2*C*h)); return 2*C*h/tau,rh
def rn(x):
    N,C,J=x.shape; r=rankdata(x.reshape(N*C,J),axis=0); return norm.ppf((r-.375)/(N*C+.25)).reshape(N,C,J)
def diag(y):
    E=[];R=[]
    for a in range(0,y.shape[2],400):
        x=y[:,:,a:a+400].astype(np.float64); e,r1=bulk(rn(x)); _,r2=bulk(rn(np.abs(x-np.median(x,axis=(0,1))))); E.append(e); R.append(np.maximum(r1,r2))
    return np.concatenate(E),np.concatenate(R)
def zchain(q,ex):   # t statistic from independent chain averages; q: draws x chains x quantities
    m=q.mean(0); C=m.shape[0]; return (m.mean(0)-ex)/(m.std(0,ddof=1)/np.sqrt(C))
warnings.filterwarnings("ignore")
'''

BLOCKS['POLY'] = r'''#POLY-BEGIN-v1
from scipy.special import betaln
def block(rows,n):   # rows: list of dicts column->coefficient
    r=[];c=[];v=[]
    for i,q in enumerate(rows):
        for a,b in q.items(): r.append(i); c.append(a); v.append(b)
    return sp.csc_matrix((v,(r,c)),shape=(len(rows),n))
def P_simplex(n,T=1.0):   # x_1..x_n >=0, sum = fixed flux T
    return block([{**{i:1.0 for i in range(n)},n:-1.0}],n+1),np.r_[np.zeros(n),T],np.r_[np.full(n,T),T]
def P_prod(B,n,T):        # B simplices of n fluxes, totals T[b]
    N=B*n; return block([{**{b*n+i:1.0 for i in range(n)},N+b:-1.0} for b in range(B)],N+B),np.r_[np.zeros(N),T],np.r_[np.repeat(T,n),T]
def P_slab(n,m,c,eps):    # simplex, sum of the first m fluxes inside [c,c+eps]
    return block([{**{i:1.0 for i in range(n)},n:-1.0},{**{i:1.0 for i in range(m)},n+1:-1.0}],n+2),np.r_[np.zeros(n),1.0,c],np.r_[np.ones(n),1.0,c+eps]
def slab_exact(n,m,c,eps,w=None):
    s=np.linspace(c,c+eps,20001); lf=(m-1)*np.log(s)+(n-m-1)*np.log1p(-s); f=np.exp(lf-lf.max()); f[[0,-1]]*=.5; f/=f.sum(); E=lambda g:(f*g).sum(); e=NS(); e.s1=E(s); e.s2=E(s*s)
    e.m1=E(s)/m; e.q1=2*E(s*s)/(m*(m+1)); e.m0=E(1-s)/(n-m); e.q0=2*E((1-s)**2)/((n-m)*(n-m+1)); e.t=lambda x:E(np.where(s>x,(1-x/s)**(m-1),0)); 
    if w is not None:
        a,b=w[:m],w[m:]; mu=s*a.mean()+(1-s)*b.mean(); va=s*s*(np.mean(a*a)-a.mean()**2)/(m+1)+(1-s)**2*(np.mean(b*b)-b.mean()**2)/(n-m+1); e.w1=E(mu); e.w2=E(va+mu*mu)
    return e
def rep(tag,q,ex,quiet=False):
    z=zchain(q,np.asarray(ex)); say(f"   {tag}: max|z| {np.abs(z).max():.2f}, rms z {np.sqrt((z**2).mean()):.3f}, {z.size} quantities"); return z
def allflux(o,X): return np.stack([flux(o,X,j) for j in range(o.S.shape[1])],2)
'''

BLOCKS['MODEL'] = r'''#MODEL-BEGIN-v1
sys.path.insert(0,"src")
def load_red(frac=.5,r0399=(0,5),scale_uptake=1.0,edit=None):    # the prototype's "redhuman" condition; frac = lower bound of biomass as a fraction of 31.10405
    from pku_wbm.io.matlab import load_mat_model
    m=load_mat_model("../COBRA_models/GEM_Recon3_thermocurated_redHUMAN_AA.mat"); S=sp.csc_matrix(m.S); rx=np.array(m.rxns); lb=np.asarray(m.lb,float).copy(); ub=np.asarray(m.ub,float).copy()
    ix={r:i for i,r in enumerate(rx)}; mi={x:i for i,x in enumerate(m.mets)}; SR=S.tocsr()
    for r in ("biomass_maintenance","PHETHPTOX2"): lb[ix[r]]=ub[ix[r]]=0
    for x in ("tyr_L_e","dhbpt_e","thbpt_e"): lb[SR[mi[x]].indices]=0; ub[SR[mi[x]].indices]=0
    lb[ix["biomass"]],ub[ix["biomass"]]=frac*31.10405056075393,100; lb[ix["r0399"]],ub[ix["r0399"]]=r0399
    for r in ["DHPR2","THBPT4ACAMDASE","r0403","DHPR","r0398","HMR_6728"]: lb[ix[r]],ub[ix[r]]=0,33.5
    if edit: edit(S,rx,ix,lb,ub)
    return S,lb,ub,rx,ix
# fast parallel version of the same diagnostics; a flux that never moves gets R-hat = inf and 0 effective draws
@nb.njit(parallel=True)
def _fd(X,zt):
    N,C,J=X.shape; M=N*C; h=N//2; E=np.zeros(J); R=np.zeros(J); K=2*C; EM=np.zeros(J)
    for j in nb.prange(J):
        x0=np.empty(M)
        for s in range(N):
            for c in range(C): x0[s*C+c]=X[s,c,j]
        lo=x0.min(); hi=x0.max()
        if not hi>lo: E[j]=0.0; R[j]=np.inf; continue
        for pas in range(3):
            if pas==1: md=np.median(x0); x=np.abs(x0-md)
            else: x=x0.copy()
            z=np.empty(M)
            if pas<2:
                o=np.argsort(x); i=0
                while i<M:
                    k=i
                    while k+1<M and x[o[k+1]]==x[o[i]]: k+=1
                    for q in range(i,k+1): z[o[q]]=zt[i+k+2]
                    i=k+1
            else: z=x
            y=np.empty((K,h)); 
            for c in range(C):
                for s in range(h): y[c,s]=z[s*C+c]; y[C+c,s]=z[(N-h+s)*C+c]
            mu=np.empty(K); W=0.0
            for c in range(K):
                mu[c]=y[c].mean(); 
                for s in range(h): y[c,s]-=mu[c]; W+=y[c,s]**2
            W/=K*(h-1); mm=mu.mean(); B=0.0
            for c in range(K): B+=(mu[c]-mm)**2
            B=B/(K-1)*h; vp=(h-1)/h*W+B/h; rh=np.sqrt(vp/W) if W>0 else np.inf
            if pas<2: R[j]=max(R[j],rh)
            if pas==1: continue
            tau=-1.0; prev=1e300; t=0
            while t+1<h//2*2:
                a0=0.0;a1=0.0
                for c in range(K):
                    for s in range(h-t): a0+=y[c,s]*y[c,s+t]
                    for s in range(h-t-1): a1+=y[c,s]*y[c,s+t+1]
                r0=1.0 if t==0 else 1-(W-a0/K/h*h/(h-1))/vp; r1=1-(W-a1/K/h*h/(h-1))/vp; P=r0+r1
                if P<=0: break
                P=min(P,prev); prev=P; tau+=2*P; t+=2
            tau=max(tau,1/np.log10(K*h)); e=K*h/tau
            if pas==0: E[j]=e
            else: EM[j]=e
    return E,R,EM
def fdiag(X):
    M=X.shape[0]*X.shape[1]; r=np.arange(2*M+2)/2.0; zt=norm.ppf(np.clip((r-.375)/(M+.25),1e-12,1-1e-12)); return _fd(X,zt)
def report(tag,X,cs,o,SW):
    e,rh,em=fdiag(X); q=[e.min(),np.percentile(e,1),np.percentile(e,5),np.median(e)]; C=X.shape[1]; i=np.argsort(e)[:6]
    say(f"{tag}: draws {X.shape[0]*C} ({SW} sweeps apart, {C} chains) core-s {cs:.1f} | effective draws min/p1/p5/median {q[0]:.0f}/{q[1]:.0f}/{q[2]:.0f}/{q[3]:.0f} | per core-second {q[0]/cs:.2f}/{q[1]/cs:.2f}/{q[2]/cs:.2f}/{q[3]/cs:.2f} | R-hat max {rh.max():.4f}, fluxes >=1.01: {int((rh>=1.01).sum())} of {len(rh)}, never moved {int((e==0).sum())} | sweeps per effective draw of the slowest flux {X.shape[0]*SW*C/max(q[0],1e-9):.0f}"); say("     slowest",[(str(o.names[j]),int(e[j]),round(float(rh[j]),3)) for j in i]); return e,rh
'''

BLOCKS['OPTI'] = r'''#OPTI-BEGIN-v1
def lpopt(S,lb,ub,c):     # simplex optimum of a linear objective
    h=highspy.Highs()
    for a,b in dict(output_flag=False,threads=1,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9).items(): h.setOptionValue(a,b)
    S=sp.csc_matrix(S); lp=highspy.HighsLp(); lp.num_col_=S.shape[1]; lp.num_row_=S.shape[0]; lp.col_cost_=np.asarray(c,float); lp.col_lower_=lb; lp.col_upper_=ub; lp.row_lower_=lp.row_upper_=np.zeros(S.shape[0]); lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=S.indptr; lp.a_matrix_.index_=S.indices; lp.a_matrix_.value_=S.data
    h.passModel(lp); h.run(); return h.modelStatusToString(h.getModelStatus()),np.array(h.getSolution().col_value)
def restrict(L,S,lb,ub,ib,lo,xopt,pos=.5):   # relative interior point of {base polytope, flux ib >= lo} as a convex combination of the base interior point and an optimal point
    full_=np.where(lb==ub,lb,0.0); full_[L.free]=L.v0; bi=full_[ib]; bo=xopt[ib]; target=lo+pos*(bo-lo); th=(bo-target)/(bo-bi); y=(1-th)*xopt+th*full_
    l2=lb.copy(); l2[ib]=lo; M=NS(**vars(L)); M.l=l2[L.k]; M.v=y[L.k]; M.v0=y[L.free]; M.v0[L.tight]=L.v0[L.tight]; M.theta=th; assert ((M.v>M.l)&(M.v<M.u)).all(); return M,l2
'''

BLOCKS['HARD'] = r'''#HARD-BEGIN-v1
def P_slabcube(n,m,c,eps,s=None):     # box [0,s_i], sum of the first m scaled fluxes in [c,c+eps]
    s=np.ones(n) if s is None else s; return block([{**{i:1.0/s[i] for i in range(m)},n:-1.0}],n+1),np.r_[np.zeros(n),c],np.r_[s,c+eps]
def ih(m,s):   # density of a sum of m uniforms at s
    t=np.linspace(0,60/np.sqrt(m/12),20001); sc=np.where(t>0,np.sin(t/2)/np.where(t>0,t/2,1),1.0)**m; return np.array([np.trapezoid(sc*np.cos(t*(q-m/2)),t)/np.pi for q in np.atleast_1d(s)])
def slabcube_exact(m,c,eps):
    s=np.linspace(c,c+eps,9); x=np.linspace(0,1,2001); f=ih(m,s); q=np.array([np.trapezoid(x*x*ih(m-1,a-x),x) for a in s[[0,4,8]]])/f[[0,4,8]]; w=f*np.r_[.5,np.ones(7),.5]; w/=w.sum(); e=NS(); e.m=(w*s).sum()/m; e.q=np.interp((w*s).sum(),s[[0,4,8]],q); return e
def P_bio(P,K,c,g,U,lo):  # columns: routes r_pk, waste w_p, rest, biomass ; rows: routes feed biomass, resource balance
    C=(g*c).sum(); nR=P*K; rows=[{**{p*K+k:1.0 for k in range(K)},nR+P+1:-c[p]} for p in range(P)]
    # uptake u_p = c_p bio + w_p explicit fluxes
    rows+=[{nR+P+2+p:1.0,nR+p:-1.0,nR+P+1:-c[p]} for p in range(P)]; rows+=[{**{nR+P+2+p:g[p] for p in range(P)},nR+P:1.0,nR+2*P+2:-1.0}]
    n=nR+2*P+3; lb=np.zeros(n); ub=np.full(n,1000.0); lb[nR+P+1]=lo; ub[nR+P+1]=1000.0; lb[-1]=ub[-1]=U; ub[nR:nR+P+1]=1e4; ub[nR+P+2:n-1]=1e4; return block(rows,n),lb,ub
def bio_exact(P,K,c,g,U,lo):
    C=(g*c).sum(); hi=U/C; b=np.linspace(lo,hi,200001); lf=P*(K-1)*np.log(b)+P*np.log(np.maximum(U-C*b,1e-300)); f=np.exp(lf-lf.max()); f/=f.sum(); E=lambda q:(f*q).sum(); R=U-C*b; return NS(b1=E(b),b2=E(b*b),R1=E(R),R2=E(R*R),hi=hi)
def P_tree(L,a):          # 2^L fluxes in [0,1]; every dyadic block sum of size 2^l within a[l] of its middle
    n=2**L; rows=[]; lb=[np.zeros(n)]; ub=[np.ones(n)]; prev=np.arange(n); nxt=n
    for l in range(1,L+1):
        cur=[]
        for b in range(len(prev)//2): rows.append({int(prev[2*b]):1.0,int(prev[2*b+1]):1.0,nxt:-1.0}); cur.append(nxt); nxt+=1
        lb.append(np.full(len(cur),2**(l-1)-a[l])); ub.append(np.full(len(cur),2**(l-1)+a[l])); prev=np.array(cur)
    return block(rows,nxt),np.concatenate(lb),np.concatenate(ub)
def tree_exact(L,a,G=2000):   # messages on a grid of centred sums, step h
    from scipy.signal import fftconvolve
    h=.5/G; up=[np.ones(2*G+1)]; up[0][[0,-1]]=.5
    for l in range(1,L+1):
        c=fftconvolve(up[-1],up[-1]); mid=(len(c)-1)//2; r=int(round(a[l]/h)); r=min(r,mid); q=np.maximum(c[mid-r:mid+r+1],0); 
        if r<mid: q[[0,-1]]*=.5
        up.append(q/q.max())
    P=[None]*(L+1); P[L]=up[L]/up[L].sum(); dn=np.ones_like(up[L])
    for l in range(L,0,-1):   # marginal of a child: child(x) * sum_y child(y) down(x+y)
        full_=np.zeros(2*(len(up[l-1])-1)+1); mid=(len(full_)-1)//2; r=(len(dn)-1)//2; full_[mid-r:mid+r+1]=dn; w=np.ones(2*r+1); 
        if r<mid: w[[0,-1]]=.5; full_[mid-r]*=.5; full_[mid+r]*=.5
        conv=fftconvolve(full_,up[l-1]); k=(len(up[l-1])-1)//2; m2=(len(conv)-1)//2; dn=np.maximum(conv[m2-k:m2+k+1],0); dn/=dn.max(); p=up[l-1]*dn; P[l-1]=p/p.sum()
    v=[(q*((np.arange(len(q))-(len(q)-1)//2)*h)**2).sum() for q in P]; return v
def P_dense(d,m,rng):     # x free, m random facets |a_k x| <= 1
    A=rng.normal(size=(m,d))/np.sqrt(d); return sp.csc_matrix(np.c_[A,-np.eye(m)]),np.r_[np.full(d,-1000.0),-np.ones(m)],np.r_[np.full(d,1000.0),np.ones(m)]
def go(tag,S,lb,ub,rng,st=300,sw=10,Gp=4,K=48,burn=50,seed=50,sig=.7,quiet=False):
    t0=time.time(); o=build(S,lb,ub); V,w,PK=prepareb(o,Gp,K,rng,burn=burn,sig=sig); X,t=gob(o,V,st,sw,seed,PK,np.float64); e,rh,em=fdiag(X); o.PK=PK; o.V=V; o.w=w
    say(f"{tag}: LP {o.L.status}, tight {int(o.L.tight.sum())}, d {o.d}, classes {o.n}, pivot min {o.pvmin:.0e} / rejected max {o.rejmax:.0e}, entries per vector {len(PK[1])/o.d/K:.1f}, pivots {min(p[0] for p in o.pc)}-{max(p[0] for p in o.pc)}, worst ratio {max(p[1] for p in o.pc):.2f}, coefficients {np.abs(PK[2]).min():.0e} to {np.abs(PK[2]).max():.0e}; {st*Gp*8} draws, R-hat max {rh.max():.4f}, ESS min {e.min():.0f} median {np.median(e):.0f}, SWEEPS PER EFFECTIVE DRAW {st*sw*Gp*8/max(e.min(),1e-9):.0f} (slowest) {st*sw*Gp*8/np.median(e):.0f} (median), total {time.time()-t0:.1f}s"); return o,X,e,rh
'''

BLOCKS['ECOLI'] = r'''#ECOLI-BEGIN-v1
def load_cobra(name):
    import cobra,gzip,os
    from cobra.io import read_sbml_model
    p=os.path.join(os.path.dirname(cobra.__file__),"data",name); m=read_sbml_model(p); S=sp.csc_matrix(cobra.util.array.create_stoichiometric_matrix(m)); rx=np.array([r.id for r in m.reactions]); lb=np.array([r.lower_bound for r in m.reactions],float); ub=np.array([r.upper_bound for r in m.reactions],float); return m,S,lb,ub,rx,{r:i for i,r in enumerate(rx)}
'''

BLOCKS['LPFIX'] = r'''#LPFIX-BEGIN-v1
def ruiz(S,it=30):       # equilibrate rows and columns to largest entry 1
    A=sp.csc_matrix(S).copy(); r=np.ones(A.shape[0]); c=np.ones(A.shape[1])
    for _ in range(it):
        B=abs(A); rm=np.asarray(B.max(1).todense()).ravel(); cm=np.asarray(B.max(0).todense()).ravel(); a=1/np.sqrt(np.where(rm>0,rm,1)); b=1/np.sqrt(np.where(cm>0,cm,1)); A=sp.csc_matrix(sp.diags(a)@A@sp.diags(b)); r*=a; c*=b
    return A,r,c
def hsolve(A,cost,cl,cu,rl,ru,opts):
    h=highspy.Highs(); 
    for a,b in {**dict(output_flag=False,threads=1),**opts}.items(): h.setOptionValue(a,b)
    A=sp.csc_matrix(A); lp=highspy.HighsLp(); lp.num_col_=A.shape[1]; lp.num_row_=A.shape[0]; lp.col_cost_=cost; lp.col_lower_=cl; lp.col_upper_=cu; lp.row_lower_=rl; lp.row_upper_=ru; lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=A.indptr; lp.a_matrix_.index_=A.indices; lp.a_matrix_.value_=A.data; h.passModel(lp); h.run(); return h.modelStatusToString(h.getModelStatus()),np.array(h.getSolution().col_value),h.getInfo()
def lpscaled(S,lb,ub,crossover="off",tol=1e-6,limit=60.0):   # same linear program, but on the equilibrated matrix and with every slack measured in the flux's own unit
    nm,nr=S.shape; A0,r,c=ruiz(S); free=np.flatnonzero(lb!=ub); nf=len(free); fixd=np.flatnonzero(lb==ub); cf=c[free]; l,u=lb[free]/cf,ub[free]/cf; Sf=A0[:,free]; bf=-(r*(S[:,fixd]@lb[fixd])); om=np.minimum(1.0,u-l); I=sp.identity(nf,format="csc"); Om=sp.diags(om)
    A=sp.bmat([[Sf,None,None,sp.csc_matrix(-bf[:,None])],[I,-Om,None,sp.csc_matrix(-l[:,None])],[-I,None,-Om,sp.csc_matrix(u[:,None])]],format="csc")
    st,x,inf=hsolve(A,np.r_[np.zeros(nf),-np.ones(2*nf),0.0],np.r_[np.full(nf,-1e30),np.zeros(2*nf),1.0],np.r_[np.full(nf,1e30),np.ones(2*nf),1e30],np.zeros(A.shape[0]),np.r_[np.zeros(nm),np.full(2*nf,1e30)],dict(solver="ipm",run_crossover=crossover,time_limit=limit))
    t1,t2=x[nf:2*nf],x[2*nf:3*nf]; tight=(t1<tol)|(t2<tol); v0=x[:nf]/x[-1]*cf; v0[tight]=np.where(t1[tight]<tol,lb[free][tight],ub[free][tight]); k=free[~tight]; b=-(S[:,fixd]@lb[fixd])-S[:,free[tight]]@v0[tight]
    return NS(status=st,free=free,tight=tight,k=k,l=lb[k],u=ub[k],v=v0[~tight].copy(),Sk=S[:,k],rhs=b,t1=t1,t2=t2,v0=v0,scale=x[-1],cs=c,rs=r,om=om)
def clean(L): g=np.minimum(L.t1,L.t2); return L.status=="Optimal" and int(((g>1e-9)&(g<.999)).sum())==0
def certify(L,S,lb,ub):   # (a) no flux declared tight can move; (b) an exact interior point exists for all the others
    A0,r,c=ruiz(S); z=L.free[L.tight]; low=L.t1[L.tight]<1e-6; cost=np.zeros(S.shape[1]); cost[z]=np.where(low,-1.0,1.0)
    st,x,inf=hsolve(A0,cost,lb/c,ub/c,np.zeros(S.shape[0]),np.zeros(S.shape[0]),dict(solver="simplex",primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9)); off=np.abs(x[z]-np.where(low,lb[z],ub[z])/c[z]) if len(z) else np.zeros(1); return st,float(off.max()),int((off>1e-6).sum())
def interior_ok(o):       # recompute the dependent fluxes from the free ones; are all fluxes still strictly inside?
    L=o.L; N=o.N0; k=len(L.k); fr=o.nb_; dep=np.setdiff1d(np.arange(k),fr); Sd=o.S[:,L.k]; res=L.rhs-Sd@L.v; r=np.abs(res).max(); sl=np.minimum(L.v-L.l,L.u-L.v); y,*_=sp.linalg.lsqr(Sd@sp.diags(o.Dm),res,atol=1e-14,btol=1e-14,iter_lim=3000)[:1],0; w=L.v+o.Dm*y[0]; s2=np.minimum(w-L.l,L.u-w); return r,float(sl.min()),int((s2<=0).sum()),float((s2/np.maximum(sl,1e-300)).min())
'''

BLOCKS['GEO'] = r'''#GEO-BEGIN-v1
def ruiz(S,it=30):       # geometric-mean scaling of the nonzeros first, then largest entry 1
    A=sp.csc_matrix(S).copy(); r=np.ones(A.shape[0]); c=np.ones(A.shape[1])
    for q in range(it):
        B=abs(A); 
        if q<20:
            L=B.copy(); L.data=np.log(L.data); nr_=np.maximum(np.diff(sp.csr_matrix(B).indptr),1); a=np.exp(-np.asarray(L.sum(1)).ravel()/nr_); B2=sp.csc_matrix(sp.diags(a)@B); L=B2.copy(); L.data=np.log(L.data); nc_=np.maximum(np.diff(B2.indptr),1); b=np.exp(-np.asarray(L.sum(0)).ravel()/nc_)
        else:
            rm=np.asarray(B.max(1).todense()).ravel(); cm=np.asarray(B.max(0).todense()).ravel(); a=1/np.sqrt(np.where(rm>0,rm,1)); b=1/np.sqrt(np.where(cm>0,cm,1))
        A=sp.csc_matrix(sp.diags(a)@A@sp.diags(b)); r*=a; c*=b
    return A,r,c
def robust(S,lb,ub,limit=60.0):   # scaled LP; if it is not clean, the same LP with crossover
    L=lpscaled(S,lb,ub); L.way="interior point"
    if not clean(L): L=lpscaled(S,lb,ub,crossover="on",limit=limit); L.way="interior point with crossover"
    return L
'''

BLOCKS['EXACT'] = r'''#EXACT-BEGIN-v1
from fractions import Fraction
@nb.njit
def _rankmod(M,p):
    m,n=M.shape; r=0; piv=np.full(m,-1)
    for j in range(n):
        q=-1
        for i in range(r,m):
            if M[i,j]!=0: q=i; break
        if q<0: continue
        if q!=r:
            for c in range(n): x=M[q,c]; M[q,c]=M[r,c]; M[r,c]=x
        a=M[r,j]; e=p-2; inv=np.int64(1); b=a      # inverse by Fermat
        while e>0:
            if e&1: inv=inv*b%p
            b=b*b%p; e>>=1
        nz=np.flatnonzero(M[r]); 
        for c in nz: M[r,c]=M[r,c]*inv%p
        for i in range(r+1,m):
            f=M[i,j]
            if f!=0:
                for c in nz: M[i,c]=(M[i,c]-f*M[r,c])%p
        piv[r]=j; r+=1
        if r==m: break
    return r,piv
def exact_rank(S,p=2147483629):   # coefficients read as the decimal numbers written in the model file
    C=sp.coo_matrix(S); M=np.zeros(S.shape,np.int64)
    for i,j,v in zip(C.row,C.col,C.data):
        f=Fraction(repr(float(v))); M[i,j]=(M[i,j]+f.numerator%p*pow(f.denominator%p,p-2,p))%p
    return _rankmod(M,p)
def basis_error(S,k,N,Dm):   # mass-balance error of every null-space vector, when the free flux moves by its own width; relative to the gross flow through the metabolite
    A=S[:,k]; R=np.abs(A@N); G=abs(A)@abs(N); d=N.shape[1]; return R,G
'''

BLOCKS['ELIM'] = r'''#ELIM-BEGIN-v1
_lib=_get('SBSLIB')
_new=_lib.replace("for c in nzc: M[i,c]-=f*M[r,c]","for c in nzc: g=f*M[r,c]; y=M[i,c]-g; M[i,c]=y if abs(y)>1e-11*max(abs(g),abs(M[i,c])) else 0.0")   # scale-free rounding test inside the elimination
_new=_new.replace("T[np.abs(T)<1e-10]=0","T[np.abs(T)<0]=0")                                                                                                       # and no absolute threshold afterwards
assert _new.count("g=f*M[r,c]")==1 and _new.count("T[np.abs(T)<0]=0")==1
_g={}; exec(_new,_g); build_fix=_g["build"]; rref_fix=_g["rref"]
def relerr(o,PK_or_N):    # largest relative mass-balance error of any basis vector: |S n| / (|S| |n|), row by row
    A=o.S[:,o.L.k]; 
    if sp.issparse(PK_or_N): N=PK_or_N
    a=abs(A); R=np.abs(A@N); G=(a@abs(N)).tocsr(); R=R.tocsr(); R.sort_indices(); G.sort_indices(); gm=G.multiply(1); q=R.tocoo(); gv=np.asarray(G[q.row,q.col]).ravel(); x=np.where(gv>0,q.data/np.maximum(gv,1e-300),0); return float(x.max()) if len(x) else 0.0
def class_basis(o,b): # one packed basis (indptr, indices, data) in class coordinates to the kept fluxes
    X=sp.csc_matrix((b[2],b[1],b[0]),shape=(o.n,o.d)).tocsr(); k=o.L.k; q=o.c_of[k]; M=sp.diags(np.where(q>=0,o.c_a[k],0))@X[np.maximum(q,0)]; return sp.csr_matrix(M)
'''


def get(tag, who=None):
    return BLOCKS[tag]
