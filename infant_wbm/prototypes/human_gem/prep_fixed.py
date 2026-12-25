"""Corrected preparation, exact proof and sampler (independent reviewer, 2026-12-25), kept as written. Start with sample3() and prep()."""
globals().update({k:v for k,v in vars(__import__("lab")).items() if not k.startswith("__")})          # every name, also those with a leading underscore; this module keeps its own list of compiled kernels
if __spec__: __spec__._initializing=False          # as in lab.py: numba may compile in threads during the import
# Corrected preparation (prep), exact cleaning and proof (exact_clean, prove) and sampler (sample3) for Human-GEM. Run after the lab library; computes only in memory.
import heapq,zlib
from fractions import Fraction
from scipy.sparse.linalg import splu
class Refused(ValueError): "the polytope is not well posed, or a numerical guarantee is missing; the message names the bounds"
_keep=[native.keep]
def native2(src,name): f=native(src,name); _keep.append(native.keep); return f          # native() keeps only its last module alive: compiling a second kernel freed the first one (segmentation fault)
def tidy(S): S=sp.csc_matrix(S,dtype=float).copy(); S.sum_duplicates(); S.eliminate_zeros(); return S          # a stored zero turns the scaling into not-a-number
def lpx(A,cost,cl,cu,rl,ru,**opts):      # one linear program: status, solution, multipliers of rows and columns
    q=highspy.Highs()
    for a,b in {**dict(output_flag=False,threads=1,small_matrix_value=1e-12),**opts}.items(): q.setOptionValue(a,b)
    A=sp.csc_matrix(A); lp=highspy.HighsLp(); lp.num_col_=A.shape[1]; lp.num_row_=A.shape[0]; lp.col_cost_=np.asarray(cost,float); lp.col_lower_=cl; lp.col_upper_=cu; lp.row_lower_=rl; lp.row_upper_=ru; lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=A.indptr; lp.a_matrix_.index_=A.indices; lp.a_matrix_.value_=A.data
    q.passModel(lp); q.run(); s=q.getSolution(); return NS(st=q.modelStatusToString(q.getModelStatus()),x=np.array(s.col_value),rd=np.array(s.row_dual),cd=np.array(s.col_dual))
def sure(A,cost,cl,cu,rl,ru,limit=300.0):          # simplex; interior point with crossover when simplex ends without an answer
    for how in (dict(solver="simplex",primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9),dict(solver="ipm",run_crossover="on")):
        Q=lpx(A,cost,cl,cu,rl,ru,time_limit=limit,**how)
        if Q.st in ("Optimal","Infeasible"): break
    return Q
def _room(A0,c,rb,l,u,limit):
    "largest common relative slack z of the nonzero bounds (z<0: by how much of their size all of them must give way), solution, positions, weights of the bounds in the conflict (sum 1), costs of the zero bounds"
    L_=np.flatnonzero((l!=0)&np.isfinite(l)); U_=np.flatnonzero((u!=0)&np.isfinite(u)); nf=len(l); half=.5*(u-l); wl=np.minimum(half[L_],np.abs(l[L_])); wu=np.minimum(half[U_],np.abs(u[U_])); one=lambda k:sp.csc_matrix(np.ones((k,1)))
    B=sp.bmat([[A0,sp.csc_matrix((A0.shape[0],1))],[sp.csc_matrix((c[L_]/wl,(np.arange(len(L_)),L_)),shape=(len(L_),nf)),-one(len(L_))],[sp.csc_matrix((-c[U_]/wu,(np.arange(len(U_)),U_)),shape=(len(U_),nf)),-one(len(U_))]],format="csc")
    Q=sure(B,np.r_[np.zeros(nf),-1.0],np.r_[np.where(l==0,0.0,-np.inf),-np.inf],np.r_[np.where(u==0,0.0,np.inf),1.0],np.r_[rb,l[L_]/wl,-u[U_]/wu],np.r_[rb,np.full(len(L_)+len(U_),np.inf)],limit); m=A0.shape[0]; n=len(L_)+len(U_)
    return Q.st,Q.x[:nf],(float(Q.x[-1]) if len(Q.x) else np.nan),L_,U_,(np.abs(Q.rd[m:]) if len(Q.rd)==m+n else np.zeros(n)),(np.abs(Q.cd[:nf]) if len(Q.cd)>=nf else np.zeros(nf))
def prep(S,lb,ub,names=None,room=1e-5,tighten=False,limit=300.0,dust=1e-12,verbose=True):
    """always-tight bounds and a strictly interior point of {S v=0, lb<=v<=ub}; replaces conetight.
    Fixed nonzero fluxes enter the cone through a homogenising column; nonzero bounds that force one another, contradictions, unbounded bodies, crossed or dusty bounds are refused with their names (tighten=True: the forced ones are fixed instead); every status is checked"""
    t0=time.time(); S=tidy(S); m,n=S.shape; lb=np.array(lb,float).ravel(); ub=np.array(ub,float).ravel(); nm=np.arange(n).astype(str) if names is None else np.asarray(names).astype(str)
    show=lambda J:"; ".join(f"{nm[j]} [{lb[j]:.6g}, {ub[j]:.6g}]" for j in list(J)[:8])+(f"; and {len(J)-8} more" if len(J)>8 else "")
    if lb.shape!=(n,) or ub.shape!=(n,): raise Refused("bounds and matrix have different sizes")
    if np.isnan(lb).any() or np.isnan(ub).any() or not np.isfinite(S.data).all(): raise Refused("not a number in the bounds or the matrix: "+show(np.flatnonzero(np.isnan(lb)|np.isnan(ub))))
    lb[lb<=-1e15]=-np.inf; ub[ub>=1e15]=np.inf; J=np.flatnonzero((lb>ub)|(lb==np.inf)|(ub==-np.inf))
    if len(J): raise Refused("lower bound above upper bound: "+show(J))
    J=np.flatnonzero(((lb!=0)&(np.abs(lb)<dust))|((ub!=0)&(np.abs(ub)<dust))|((lb<ub)&(ub-lb<1e-9*np.minimum(np.abs(lb),np.abs(ub)))))
    if len(J): raise Refused("bounds that are rounding dust (write 0, or equal bounds): "+show(J))
    forced=[]; released=[]; signs=0
    for turn in range(100):
        free=np.flatnonzero(lb<ub); nf=len(free)
        if nf==0: raise Refused("every flux is fixed")
        fx=np.where(lb==ub,lb,0.0); rhs=-(S@fx); Sf=S[:,free]; l,u=lb[free],ub[free]; hasb=bool(np.any(rhs!=0))
        if hasb: A1,r,c=ruiz(sp.hstack([Sf,sp.csc_matrix(-rhs[:,None])])); A1=sp.csc_matrix(A1); A0=A1[:,:nf]; rb=-A1[:,[nf]].toarray().ravel(); c=c[:nf]/c[nf]          # equilibrated together with the right-hand side: fixed fluxes of very different size stay visible
        else: A0,r,c=ruiz(Sf); rb=np.zeros(m)
        # (1) cone {S y = theta*rhs, signs of the zero bounds}: a zero bound is always tight in the body exactly when it is always tight here, PROVIDED some point has every nonzero bound slack; (2) checks that
        pos=np.flatnonzero(l==0); neg=np.flatnonzero(u==0); I=np.r_[pos,neg]; sg=np.r_[np.ones(len(pos)),-np.ones(len(neg))]; mI=len(I); E=sp.csc_matrix((sg,(np.arange(mI),I)),shape=(mI,nf)); A=sp.vstack([sp.hstack([A0,sp.csc_matrix(-rb[:,None]),sp.csc_matrix((m,mI))]),sp.hstack([E,sp.csc_matrix((mI,1)),-sp.identity(mI)])],format="csc"); tl=np.inf if hasb else 0.0; way="interior point"
        for cross in ("off","on"):
            Q=lpx(A,np.r_[np.zeros(nf+1),-np.ones(mI)],np.r_[np.where(l==0,0.0,-np.inf),-tl,np.zeros(mI)],np.r_[np.where(u==0,0.0,np.inf),tl,np.ones(mI)],np.zeros(m+mI),np.r_[np.zeros(m),np.full(mI,np.inf)],solver="ipm",run_crossover=cross,time_limit=limit); t=Q.x[nf+1:] if len(Q.x) else np.zeros(mI); amb=(t>1e-6)&(t<.99)
            if Q.st=="Optimal" and not amb.any(): break
            way="with crossover"
        if Q.st!="Optimal" or amb.any(): raise Refused(f"the cone program did not decide: {Q.st}, {int(amb.sum())} bounds between 0 and 1: "+show(free[I[amb]]))
        y,th=Q.x[:nf],float(Q.x[nf]); ti=np.zeros(nf,bool); ti[I[t<=.5]]=True; k=np.flatnonzero(~ti)
        st2,x,z,*_=_room(A0[:,k],c[k],rb,l[k],u[k],limit)
        if st2=="Optimal" and z>=room: break
        st3,x3,z3,L3,U3,w3,c3=_room(A0,c,rb,l,u,limit); J=np.r_[L3,U3]; low=np.r_[np.ones(len(L3),bool),np.zeros(len(U3),bool)]; q=np.argsort(-w3); q=q[w3[q]>1e-7]          # the proviso fails: ask again with every free flux, so that the answer does not rest on the cone
        what="; ".join(f"{nm[free[J[a]]]} {'>=' if low[a] else '<='} {(l if low[a] else u)[J[a]]:.6g} (weight {w3[a]:.2g})" for a in q[:8])+(f"; and {len(q)-8} more" if len(q)>8 else "")
        if st3=="Infeasible": raise Refused("infeasible whatever the caps: the fixed fluxes contradict the irreversible reactions or one another: "+show(np.flatnonzero((lb==ub)&(lb!=0))))
        if st3!="Optimal": raise Refused(f"the program for the nonzero bounds ended with: {st3}")
        if z3<-1e-7: raise Refused(f"infeasible: the bounds contradict one another and would all have to give way by {-z3:.2g} of their size: {what}")
        if z3>=room: raise Refused("the fixed fluxes agree with the mass balance only within rounding; give them values that satisfy it exactly, or fix fewer: "+show(np.flatnonzero((lb==ub)&(lb!=0))) if hasb else f"internal contradiction: room {z3:.2g} with all fluxes, {st2} {z:.2g} after the cone program")
        if not tighten: raise Refused(f"the bounds leave a common relative room of only {abs(z3):.0e} (at least {room:g} is needed); they force one another: {what}. Loosen one of them, or fix the fluxes")
        zb=np.flatnonzero(((l==0)|(u==0))&(c3>1e-7)); lb[free[zb]]=ub[free[zb]]=0.0; signs+=len(zb); j=free[J[q[0]]]; lb[j],ub[j]=-np.inf,np.inf; released.append(int(j))          # the multipliers prove sum(weight*slack)+sum(cost*|flux|)=z: fix every participant, release the heaviest bound, which now follows
        for a in q[1:]: j=free[J[a]]; lb[j]=ub[j]=(l if low[a] else u)[J[a]]; forced.append(int(j))
    else: raise Refused("more than 100 rounds of forced bounds")
    K=free[k]; lk,uk=l[k],u[k]; vx=np.clip(x*c[k],lk,uk); Y=y[k]*c[k]; J=np.flatnonzero(~np.isfinite(lk)|~np.isfinite(uk))
    if len(J):                                           # is there a direction that never meets a wall?
        g=np.random.default_rng(0).normal(size=len(k)); cl=np.where(np.isfinite(lk),0.0,-1.0); cu=np.where(np.isfinite(uk),0.0,1.0)
        for s_ in (1,-1):
            Q2=sure(A0[:,k],s_*g,cl,cu,np.zeros(m),np.zeros(m),limit)
            if Q2.st!="Optimal" or np.abs(Q2.x).max()>1e-3: raise Refused("the body is unbounded; give finite bounds to some of: "+show(K[np.abs(Q2.x)>1e-3] if len(Q2.x) else K[J]))
    with np.errstate(divide="ignore",invalid="ignore"):          # (3) v=(x+e*y)/(1+e*theta): fixed fluxes keep their values
        a1=np.where(np.isfinite(lk)&(lk!=0),Y-th*lk,np.inf); a2=np.where(np.isfinite(uk)&(uk!=0),th*uk-Y,np.inf); e=min(np.min(np.where(a1<0,(vx-lk)/-a1,np.inf),initial=np.inf),np.min(np.where(a2<0,(uk-vx)/-a2,np.inf),initial=np.inf),(1/-th if th<0 else np.inf))
    e=.5*e if np.isfinite(e) else 1.0; v=(vx+e*Y)/(1+e*th)
    if not ((v>lk)&(v<uk)).all(): raise Refused("no strictly interior point was found: "+show(K[(v<=lk)|(v>=uk)]))
    L=NS(status=Q.st,way=way,free=free,tight=ti,gap=(float(t[t<=.5].max(initial=0)),float(t[t>.5].min(initial=1))),z=z,k=K,l=lk,u=uk,v=v,Sk=S[:,K],rhs=rhs,t1=np.ones(nf),t2=np.ones(nf),scale=1.0,cs=np.ones(n),rs=r,om=np.ones(nf),lb=lb,ub=ub,forced=forced,released=released,signs=signs,turns=turn+1,sys=(A0[:,k],rb,c[k]),inside=True); L.v0=np.zeros(nf); L.v0[k]=v
    if verbose: say(f"prep: always tight {int(ti.sum())} of {mI} zero bounds ({way}, gap {L.gap[0]:.0e} | {L.gap[1]:.2f}), room of the nonzero bounds {z:.3g}, forced {len(forced)}, {time.time()-t0:.1f}s")
    return L
def optima2(L,m,g,T):          # optimal points of random linear objectives, in the scaling of prep; rows: kept fluxes in natural units
    A,b,c=L.sys; n=len(c); l=L.l/c; u=L.u/c
    def one(cost): Q=sure(A,cost,l,u,b,b); return Q.x*c if Q.st=="Optimal" else None
    with ThreadPoolExecutor(T) as ex: X=[x for x in ex.map(one,[g.normal(size=n) for _ in range(m)]) if x is not None]
    return np.array(X)
# ---- exact arithmetic: the elimination modulo a prime decides rank, zero pattern and groups; rational numbers prove the classification
P1=2147483629
def _res(v,p=P1): f=Fraction(repr(float(v))); return f.numerator%p*pow(f.denominator%p,p-2,p)%p
def modmat(S,p=P1):          # coefficients read as the decimals written in the model file
    C=sp.coo_matrix(S); M=np.zeros(S.shape,np.int64); w,at=np.unique(C.data,return_inverse=True); r=np.array([_res(v) for v in w],np.int64)
    if len(w): np.add.at(M,(C.row,C.col),r[at])
    return M%p
@nb.njit(parallel=True)
def rrefmod(M,nb1,p):        # full elimination modulo p on the first nb1 columns, sparsest pivot row first; where[j]: row that carries column j, or -1
    m,n=M.shape; where=np.full(nb1,-1); used=np.zeros(m,np.int8)
    for j in range(nb1):
        q=-1; best=1<<60
        for i in range(m):
            if used[i]==0 and M[i,j]!=0:
                c=0
                for t in range(j,n): c+=(M[i,t]!=0)
                if c<best: best=c; q=i
        if q<0: continue
        used[q]=1; where[j]=q; a=M[q,j]; e=p-2; inv=np.int64(1); b=a
        while e>0:
            if e&1: inv=inv*b%p
            b=b*b%p; e>>=1
        nz=np.flatnonzero(M[q])
        for c in nz: M[q,c]=M[q,c]*inv%p
        for i in nb.prange(m):
            f=M[i,j]
            if i!=q and f!=0:
                for c in nz: M[i,c]=(M[i,c]-f*M[q,c])%p
    return where
def exact_clean(o,S,L,safe,p=P1):
    """checks and cleans the floating point basis: exact rank, exact zero pattern (rounding debris removed), exact groups, constant fluxes exactly constant (0 without fixed fluxes).
    v = o.t0 + o.N @ v_free for every point of the body. The centre is put on the mass balance; if that leaves the body it moves towards `safe`, the accurate point of prep"""
    k=L.k; nk=len(k); fr=o.nb_; d=len(fr); bas=np.setdiff1d(np.arange(nk),fr); nbs=len(bas); fz=np.flatnonzero((L.lb==L.ub)&(L.lb!=0)); q=np.zeros((S.shape[0],1),np.int64); F=modmat(S[:,fz],p)
    for a,j in enumerate(fz): q[:,0]=(q[:,0]-F[:,a]*_res(L.lb[j]))%p
    M=np.hstack([modmat(S[:,k[np.r_[bas,fr]]],p),q]); w=rrefmod(M,nbs,p); rest=np.ones(M.shape[0],bool); rest[w[w>=0]]=False
    if (w<0).any() or M[rest][:,:-1].any(): raise Refused(f"the floating point elimination chose a wrong rank: {nbs} basic fluxes, {int((w<0).sum())} dependent among them, {int(M[rest][:,:-1].any(1).sum())} independent rows left over (a matrix rescaled or merged in floating point is no longer exact: redo that with decimals)")
    if M[rest].any(): raise Refused("the values of the fixed fluxes contradict one another (often by rounding); release one of: "+", ".join(str(o.rx[j]) for j in fz[:12]))
    TX=M[w][:,nbs:-1]; tX=M[w][:,-1]; T=sp.csr_matrix(o.N0)[bas].toarray(); lost=int(((T==0)&(TX!=0)).sum()); bi,bj=np.nonzero((T!=0)&(TX==0)); bv=np.abs(T[bi,bj])
    if lost: raise Refused(f"the floating point elimination lost {lost} entries of the basis")
    T[bi,bj]=0; N=np.zeros((nk,d)); N[bas]=T; N[fr,np.arange(d)]=1; t0=np.zeros(nk); o.bas,o.rows=bas,w
    if len(fz):                                        # constant part, from a sparse factorisation of the scaled basis
        A0,r_,c_=ruiz(S[:,k[bas]]); B=sp.csc_matrix(sp.csr_matrix(A0)[w]); b=(r_*L.rhs)[w]; lu=splu(B); y=lu.solve(b)
        for _ in range(3): y+=lu.solve(b-B@y)
        t0[bas]=np.where(tX!=0,y*c_,0.0)
    X_=np.zeros((nk,d),np.int64); X_[bas]=TX; X_[fr,np.arange(d)]=1; nz=(X_!=0).any(1); first=np.argmax(X_!=0,1); key={}; cl=np.full(nk,-1)
    for i in np.flatnonzero(nz): c=np.flatnonzero(X_[i]); cl[i]=key.setdefault((c.tobytes(),(X_[i,c]*pow(int(X_[i,first[i]]),p-2,p)%p).tobytes()),len(key))
    Ns=sp.csr_matrix(N); l,u=L.l,L.u; big=np.maximum(np.where(np.isfinite(l),np.abs(l),0),np.where(np.isfinite(u),np.abs(u),0)); tol=1e-9*np.maximum(1,big)
    for pull in (0,.1,.3,.6,.9,1.0):
        v=t0+Ns@((1-pull)*L.v[fr]+pull*safe[fr]); ok=np.where(nz,(v>l)&(v<u),(t0>=l-tol)&(t0<=u+tol))
        if ok.all(): break
    else: raise Refused(f"no centre on the mass balance: {int((~ok).sum())} fluxes leave their bounds, for example "+", ".join(str(o.rx[j]) for j in k[np.flatnonzero(~ok)[:6]]))
    slack=np.minimum(u-v,v-l); slack=np.where(np.isfinite(slack),slack,1.0); size=np.where(nz,slack,np.where(big>0,big,1.0)); o.debris=(len(bv),float(np.max(bv*slack[fr][bj]/size[bas[bi]],initial=0.0)))          # removed entries: number, largest effect in units of the slack of the flux they moved
    if o.debris[1]>1e-6: raise Refused(f"an entry that is zero in exact arithmetic moves a flux by {o.debris[1]:.0e} of its slack: rounding is out of control")
    isn=np.zeros(nk,bool); isn[fr]=True; cls=[[] for _ in key]
    for i in np.flatnonzero(nz): cls[cl[i]].append(i)
    cls=[sorted(c,key=lambda q:(not isn[q],q)) for c in cls]; n=len(cls); ri=np.array([c[0] for c in cls],dtype=np.int64); al=np.zeros(nk); al[nz]=N[np.flatnonzero(nz),first[nz]]; lv=np.empty(n); uv=np.empty(n); o.c_of=np.full(S.shape[1],-1); o.c_a=np.zeros(S.shape[1]); f0=np.where(L.lb==L.ub,L.lb,0.0); f0[k]=v; o.c_b=f0.copy()
    for q,c in enumerate(cls):
        c=np.array(c); a=al[c]/al[c[0]]; x1=v[c[0]]+(l[c]-v[c])/a; x2=v[c[0]]+(u[c]-v[c])/a; lv[q]=np.minimum(x1,x2).max(); uv[q]=np.maximum(x1,x2).min(); o.c_of[k[c]]=q; o.c_a[k[c]]=a; o.c_b[k[c]]=v[c]-a*v[c[0]]
    o.pulled=pull; o.cls=cls; o.alpha=al; o.n=n; o.ri=ri; o.lv=lv; o.uv=uv; o.vc=v[ri].copy(); o.names=o.rx[k[ri]]; o.N=o.N0=Ns; NR=sp.csr_matrix(N[ri]); at={int(a):q for q,a in enumerate(ri)}; o.Nn0=np.array([at[int(a)] for a in fr],dtype=np.int64); o.B0=np.setdiff1d(np.arange(n),o.Nn0); o.T0=NR[o.B0].toarray(); o.NR=NR; o.t0=t0; o.tr=t0[ri]; o.base=v; o.const=~nz; o.d=d; o.f0=f0; return o
def fsolve(rows,b,limit=300.0):          # exact solution of a square sparse system; rows: list of {column: Fraction}; sparsest row first
    rows=[dict(r) for r in rows]; b=list(b); cols={}; hp=[(len(r),i) for i,r in enumerate(rows)]; heapq.heapify(hp); done=[False]*len(rows); order=[]; t0=time.time()
    for i,r in enumerate(rows):
        for j in r: cols.setdefault(j,set()).add(i)
    while len(order)<len(rows):
        c,i=heapq.heappop(hp)
        if done[i] or c!=len(rows[i]): continue
        if c==0 or time.time()-t0>limit: raise ArithmeticError("singular system" if c==0 else "time limit of the exact solution")
        j=min(rows[i],key=lambda q:len(cols[q])); done[i]=True; order.append((i,j)); pv=rows[i][j]
        for q in list(cols[j]):
            if done[q]: continue
            f=rows[q].pop(j)/pv
            for a,v in rows[i].items():
                if a==j: continue
                x=rows[q].get(a,0)-f*v
                if x==0:
                    if a in rows[q]: del rows[q][a]; cols[a].discard(q)
                else: rows[q][a]=x; cols[a].add(q)
            b[q]-=f*b[i]; heapq.heappush(hp,(len(rows[q]),q))
    x={}
    for i,j in reversed(order): x[j]=(b[i]-sum(v*x[a] for a,v in rows[i].items() if a!=j))/rows[i][j]
    return x
def dualvector(S,L,limit=300.0):
    "y with y.S_j=0 for every kept flux, y.rhs=0 and sign*y.S_j>0 for every flux declared always zero (floating point); ratio = smallest margin / largest residual, both relative to |y|.|S_j|"
    S=sp.csc_matrix(S); Z=L.free[L.tight]; K=L.k; nz=len(Z); m=S.shape[0]; sg=np.where(L.lb[Z]==0,1.0,-1.0); A0,r,c=ruiz(S[:,np.r_[K,Z]]); A=sp.csr_matrix(A0.T); nk=len(K); rb=r*L.rhs; q=np.abs(rb).max(); eq=sp.vstack([A[:nk]]+([sp.csr_matrix(rb[None,:]/q)] if q>0 else [])); e=eq.shape[0]; B=sp.bmat([[eq,None],[sp.diags(sg)@A[nk:],-sp.identity(nz)]],format="csc"); best=NS(ratio=0.0,y=np.zeros(m))
    for o_ in (dict(solver="ipm",run_crossover="on"),dict(solver="simplex"),dict(solver="ipm",run_crossover="off")):
        Q=lpx(B,np.r_[np.zeros(m),-np.ones(nz)],np.r_[np.full(m,-np.inf),np.zeros(nz)],np.r_[np.full(m,np.inf),np.ones(nz)],np.zeros(e+nz),np.r_[np.zeros(e),np.full(nz,np.inf)],primal_feasibility_tolerance=1e-9,time_limit=limit,**o_)
        if Q.st!="Optimal": continue
        for cut in (0,1e-13,1e-11,1e-9,1e-7):          # noise entries of y are set to zero; every candidate is judged on the original matrix
            y=np.where(np.abs(Q.x[:m])>cut*np.abs(Q.x[:m]).max(),Q.x[:m],0.0)*r; a=np.abs(S[:,K].T@y); ga=abs(S[:,K]).T@np.abs(y); b=sg*(S[:,Z].T@y); gb=abs(S[:,Z]).T@np.abs(y); t=float((b/np.maximum(gb,1e-300)).min())/max(float((a/np.maximum(ga,1e-300)).max()),1e-17)
            if t>best.ratio: best=NS(ratio=t,y=y)
        if best.ratio>=1e6: break
    return best
def prove(S,L,o):
    """proof in rational arithmetic, coefficients and bounds read as decimals: (interior) S v=0 exactly and every kept bound strictly slack; (dual) y.S_j=0 exactly for every kept flux and strictly signed for every flux declared always zero.
    Both true: the always-zero list and the dimension are a theorem, not a tolerance"""
    S=sp.csc_matrix(S); K=L.k; Z=L.free[L.tight]; m=S.shape[0]; lb,ub=L.lb,L.ub; fq=lambda v:Fraction(repr(float(v))); SR=sp.csr_matrix(S); fr,bas,w=o.nb_,o.bas,o.rows; ib={int(K[b]):a for a,b in enumerate(bas)}
    R_=[{int(j):fq(x) for j,x in zip(SR.indices[SR.indptr[i]:SR.indptr[i+1]],SR.data[SR.indptr[i]:SR.indptr[i+1]])} for i in range(m)]; val={int(j):fq(lb[j]) for j in np.flatnonzero(lb==ub)}; fixed=list(val); val.update({int(K[f]):Fraction(float(o.base[f])) for f in fr})
    x=fsolve([{ib[j]:x for j,x in R_[i].items() if j in ib} for i in w],[-sum((x*val.get(j,0) for j,x in R_[i].items() if j not in ib),Fraction(0)) for i in w]); val.update({int(K[b]):x[a] for a,b in enumerate(bas)})
    interior=all(sum((x*val.get(j,0) for j,x in r.items()),Fraction(0))==0 for r in R_) and all((not np.isfinite(lb[j]) or fq(lb[j])<val[int(j)] or o.const[i]) and (not np.isfinite(ub[j]) or val[int(j)]<fq(ub[j]) or o.const[i]) for i,j in enumerate(K))
    if not len(Z): return NS(interior=interior,dual=True,ratio=np.inf,margin=1.0)
    q=dualvector(S,L); rest=np.setdiff1d(np.arange(m),w); y={int(i):Fraction(float(q.y[i])).limit_denominator(10**9) for i in rest}; B_=[{} for _ in bas]; cb=[Fraction(0)]*len(bas)
    for a,i in enumerate(w):
        for j,x in R_[i].items():
            if j in ib: B_[ib[j]][a]=x
    for i in rest:
        if y[int(i)]!=0:
            for j,x in R_[i].items():
                if j in ib: cb[ib[j]]-=x*y[int(i)]
    x=fsolve(B_,cb); y.update({int(i):x[a] for a,i in enumerate(w)}); dot=lambda j:sum((fq(S.data[p])*y[int(S.indices[p])] for p in range(S.indptr[j],S.indptr[j+1])),Fraction(0)); mg=[dot(j)*(1 if lb[j]==0 else -1) for j in Z]
    return NS(interior=interior,dual=all(dot(j)==0 for j in K) and sum((dot(j)*val[j] for j in fixed),Fraction(0))==0 and min(mg)>0,ratio=q.ratio,margin=float(min(mg)))
def classify(S,lb,ub,rx,**kw):          # preparation, exact elimination and exact proof without sampling
    S=tidy(S); L=prep(S,lb,ub,rx,verbose=False,**kw); safe=L.v.copy(); o=build_eq(S,L.lb,L.ub,rx,L=L); o.rx=np.asarray(rx); o=exact_clean(o,S,L,safe); return L,o,prove(S,L,o)
# ---- the sampler
@nb.njit(parallel=True,error_model="numpy")
def _chord(X,l,u,ptr,idx,val):      # X: draws x groups; one row per direction: position of the draw inside its chord, chord length
    m=len(ptr)-1; N=X.shape[0]; R=np.empty((m,N)); C=np.empty((m,N))
    for q in nb.prange(m):
        for s in range(N):
            hi=1e300; lo=-1e300
            for p in range(ptr[q],ptr[q+1]):
                i=idx[p]; w=val[p]; a=(u[i]-X[s,i])/w; b=(l[i]-X[s,i])/w
                if w<0: a,b=b,a
                if a<hi: hi=a
                if b>lo: lo=b
            C[q,s]=hi-lo; R[q,s]=-lo/(hi-lo) if hi>lo else np.nan
    return R,C
def onhull(o,x): y=(o.tr if x.ndim==1 else o.tr[:,None])+o.NR@x[o.Nn0]; y[o.Nn0]=x[o.Nn0]; return y          # dependent groups recomputed from the free ones
def onhull_err(o,b,w):       # largest inconsistency of one packed basis, in units of the typical slack, every vector scaled to its own longest step
    X=sp.csc_matrix((b[2],b[1],b[0]),shape=(o.n,o.d)).tocsr(); q=sp.diags(1/w); D=sp.csr_matrix(q@(o.NR@X[o.Nn0]-X)); m=np.asarray(abs(q@X).max(0).todense()).ravel(); return float(np.max(np.abs((D@sp.diags(1/m)).tocsc().data),initial=0.0))
def chordcheck(o,w,out,m=600,q=3,seed=0,draws=2560,sig=1.5):
    """exact property of the uniform law: along ANY fixed direction the position of a draw inside its chord is uniform on (0,1). Directions: sums of q vectors of new bases, which the chains never use.
    It finds wrong walls or a wrong kernel (walls off by 0.1 % of the typical distance), NOT missing convergence: that is the task of R-hat and of the comparison of starts"""
    g=np.random.default_rng(seed+77); B_,_=bases(o,w,2,sig,2.0,g,nt=2); X=sp.hstack([sp.csc_matrix((b[2],b[1],b[0]),shape=(o.n,o.d)) for b in B_]).tocsc(); C=out.shape[1]; x=out.reshape(-1,o.n)[-(draws//C*C):] if draws<out.shape[0]*C else out.reshape(-1,o.n); J=g.integers(0,X.shape[1],(m,q)); sc=np.maximum.reduceat(np.abs(X.data)/w[X.indices],X.indptr[:-1])
    lam=g.normal(size=(m,q))/sc[J]; W=sp.csc_matrix(X@sp.csc_matrix((lam.ravel(),(J.ravel(),np.repeat(np.arange(m),q))),shape=(X.shape[1],m))); r,_=_chord(np.ascontiguousarray(x),o.lv,o.uv,W.indptr.astype(np.int64),W.indices.astype(np.int64),W.data)
    y=r.reshape(m,-1,C).mean(1); z=(y.mean(1)-.5)/(y.std(1,ddof=1)/np.sqrt(C)); y2=((r-.5)**2).reshape(m,-1,C).mean(1); z2=(y2.mean(1)-1/12)/(y2.std(1,ddof=1)/np.sqrt(C)); return dict(mean=float(np.nanmean(r)),spread=float(12*np.nanmean((r-.5)**2)),rms_z=float(np.sqrt(np.nanmean(z**2))),rms_z2=float(np.sqrt(np.nanmean(z2**2))),dead=int(np.isnan(r).any(1).sum()))
_fn32=[]
def FN32():                  # the same kernel with 32-bit group numbers, compiled only when a model has more than 65,536 groups
    if not _fn32: _fn32.append(ctypes.CFUNCTYPE(None,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_int64,ctypes.c_int64,*([ctypes.c_void_p]*6))(native2(CPP.replace("const uint16_t*idx","const uint32_t*idx").replace("void sweeps(","void sweeps32("),"sweeps32")))
    return _fn32[0]
def setup(S,lb,ub,rx,seed=1,rounds=1,K=12,T=3,room=1e-5,tighten=False,nopt=32,paired=False):
    """preparation, exact cleaning, recentring, bases and starting points; everything the chains need.
    The random numbers depend on the seed AND on the body: with the seed alone, healthy and PKU draws of the same index were correlated up to 1.0 (paired=True keeps that on purpose)"""
    R=HG(); R.tm={}; tk=[time.time()]; S=tidy(S); rx=np.asarray(rx); R.key=0 if paired else zlib.crc32(b"".join(np.asarray(a,float).tobytes() for a in (S.data,lb,ub))); g=np.random.default_rng([seed,R.key]); s32=lambda:int(g.integers(1,2**31-1000))
    def lap(k): t=time.time(); R.tm[k]=round(t-tk[0],1); tk[0]=t
    L=prep(S,lb,ub,rx,room=room,tighten=tighten,verbose=False); lb,ub=L.lb,L.ub; k=L.k; safe=L.v.copy(); lap("prep"); X=optima2(L,nopt,g,T)
    if len(X)<nopt//2 or not np.isfinite(X).all(): raise Refused(f"only {len(X)} of {nopt} random optima were found")
    if (np.ptp(X,axis=0)<=1e-7*np.maximum(np.abs(X).max(0),1e-12)).all() and exact_rank(S[:,k])[0]==len(k): e=Refused("the body is a single point (attribute point): nothing to sample"); e.point=np.where(lb==ub,lb,0.0); e.point[k]=X.mean(0); raise e
    def elim(v):                     # pivots chosen at v; in a narrow body rounding can push the centre of that basis out: then nearer to the accurate point of prep
        for a in (0,.5,.9,1.0):
            L.v=(1-a)*v+a*safe; L.v0=np.zeros(len(L.free)); L.v0[~L.tight]=L.v; o=build_eq(S,lb,ub,rx,L=L); o.rx=rx
            try: o=exact_clean(o,S,L,safe); break
            except Refused:
                if a==1.0: raise
        L.v=o.base; return o
    v=.9*np.clip(X.mean(0),L.l,L.u)+.1*safe; inside=(v>L.l)&(v<L.u); v[~inside]=safe[~inside]; lap("optima"); o=elim(v)
    def pilot(V): Z,_=gob(o,V,30,10,s32(),plain(o),np.float64); B,_=bases(o,slackw(o,Z[10:]),4,.7,2.0,g,nt=T); Z,_=gob(o,V,40,10,s32(),pack(o,B),np.float64); return Z[10:]
    for q in range(rounds): o=elim(o.t0+o.N@pilot(start(o,2)).reshape(-1,o.n).mean(0)[o.Nn0])          # the elimination again at the average of a pilot
    lap("eliminations"); w=slackw(o,pilot(start(o,G))); B,pc=bases(o,w,K,.7,2.0,g,nt=T); PK=pack(o,B); val=PK[2]
    if not (np.isfinite(val).all() and (val!=0).all() and np.isfinite(w).all() and (w>0).all() and (o.lv<o.uv).all()): raise Refused("a basis vector or a group interval is not a finite number")
    with ThreadPoolExecutor(T) as ex: R.step_error=max(ex.map(lambda b:onhull_err(o,b,w),B))          # all bases, not a sample of them
    ptr,idx,val,_,d,_=PK; vec=np.repeat(np.arange(len(ptr)-1),np.diff(ptr)); q=np.argsort(vec*2+(val<0),kind="stable"); wide=o.n>65536; Ix=idx[q].astype(np.uint32 if wide else np.uint16); assert (Ix==idx[q]).all(); R.kern=FN32() if wide else FN; R.pk=(ptr,ptr[:-1]+np.bincount(vec,weights=(val>0),minlength=len(ptr)-1).astype(np.int64),Ix,val[q].copy(),np.stack([o.lv,o.uv],1).copy()); R.K=K; VX=[]
    for x in X:                      # starting points next to vertices, on the mass balance and strictly inside
        for pull in (.001,.003,.01,.03,.1,.3):
            y=o.vc.copy(); y[o.Nn0]+=(1-pull)*(x[o.ri][o.Nn0]-o.vc[o.Nn0]); y=onhull(o,y)
            if ((y>o.lv)&(y<o.uv)).all(): VX.append(y); break
    lap("bases, starts"); R.VX=np.array(VX); R.o=o; R.L=L; R.k=k; R.w=w; R.lb,R.ub=lb,ub; R.S=S; R.exchange=float(max(p[1] for p in pc)); R.nv=0; return R
def chains(R,ST,SW,BURN,seed=1,T=3,groups=8,vertex_groups=4,start_from=None):
    "ST x (8*groups) x groups-of-fluxes: draws SW sweeps apart after BURN sweeps; the last vertex_groups groups start next to vertices, or all go on from the states start_from"
    o=R.o
    if start_from is None:
        V=start(o,groups); R.nv=nv=min(vertex_groups,len(R.VX)//8)
        for a in range(nv): V[groups-nv+a]=R.VX[a*8:a*8+8].T
    else: V=[start_from[a*8:a*8+8].T for a in range(groups)]
    ss=np.random.SeedSequence([seed,R.key,3]).spawn(groups); out=np.empty((ST,groups*8,o.n)); ptr,mid,Ix,V2,LU=R.pk
    def chain(a):
        r=np.random.default_rng(ss[a]); x=V[a].copy(order="C"); st=r.integers(1,2**63,8).astype(np.uint64)
        def f(m): s=r.integers(0,R.K,m); R.kern(P(x),P(s),len(s),o.d,P(ptr),P(mid),P(Ix),P(V2),P(LU),P(st))
        if BURN: f(BURN)
        for s in range(ST): f(SW); x=np.ascontiguousarray(onhull(o,x)); out[s,a*8:a*8+8]=x.T
    with ThreadPoolExecutor(T) as ex: list(ex.map(chain,range(groups)))
    return out
def fluxes(R,out):           # all reactions x draws; constant fluxes exactly constant
    o=R.o; N=out.shape[0]*out.shape[1]; Y=np.repeat(o.f0[:,None],N,1); Yk=o.t0[:,None]+o.N@out.reshape(N,o.n)[:,o.Nn0].T; Yk[o.const]=o.t0[o.const][:,None]; Y[R.k]=Yk; return Y
def verdict(R,out,Y,seed=1):
    "all measurements and the list of failed checks; relative: largest |S v| of a metabolite divided by its average turnover"
    o=R.o; C=out.shape[1]; e,r,_=fdiag(out); R.e=e; R.r=r; viol=max(float((R.lb[:,None]-Y).max()),float((Y-R.ub[:,None]).max())); aS=sp.csr_matrix(abs(R.S)); Sr=sp.csr_matrix(R.S); em=np.zeros(Sr.shape[0]); gs=np.zeros(Sr.shape[0]); half=C//2
    for a in range(0,Y.shape[1],1000): Q=Y[:,a:a+1000]; em=np.maximum(em,np.abs(Sr@Q).max(1)); gs+=(aS@np.abs(Q)).sum(1)
    rel=float(np.max(em/np.maximum(gs/Y.shape[1],1e-300))); z=(out[:,:half].mean((0,1))-out[:,half:].mean((0,1)))/np.sqrt((out[:,:half].mean(0).var(0,ddof=1)+out[:,half:].mean(0).var(0,ddof=1))/half); cc=chordcheck(o,R.w,out,seed=seed); big=o.d>=50
    K_=dict(dim=o.d,groups=o.n,constants=int(o.const.sum()),tight=int(R.L.tight.sum()),room=R.L.z,pulled=o.pulled,debris=o.debris,ess=float(e.min()),ess_median=float(np.median(e)),rhat=float(r.max()),never=int((e==0).sum()),finite=bool(np.isfinite(out).all()),balance=float(em.max()),relative=rel,violation=viol,step_error=R.step_error,start_z=float(np.sqrt(np.mean(z**2))),start_zmax=float(np.abs(z).max()),chord=cc,exchange=R.exchange)
    tests=dict(finite=K_["finite"],ess=K_["ess"]>=400,rhat=K_["rhat"]<1.01,never=K_["never"]==0,relative=rel<1e-6,violation=viol<=0,step_error=R.step_error<1e-6,vertex_starts=R.nv>=2,start_z=K_["start_zmax"]<6 and (not big or K_["start_z"]<1.25),chord=(not big) or (abs(cc["mean"]-.5)<.003 and abs(cc["spread"]-1)<.015 and cc["rms_z"]<1.3 and cc["rms_z2"]<1.3 and cc["dead"]==0)); return K_,[a for a,b in tests.items() if not b]
def sample3(S,lb,ub,rx,seed=1,ST=160,SW=30,BURN=2000,rounds=1,K=12,T=3,room=1e-5,tighten=False,label="",proof=False,more=3,paired=False):
    """uniform draws of {S v=0, lb<=v<=ub}; refuses ill-posed bodies with a reason. R.v reactions x draws, R.ok measurements, R.failed the checks that did not pass (empty: accept).
    When only convergence checks fail the chains go on from their last states with twice the spacing, at most `more` times"""
    T0=time.time(); R=setup(S,lb,ub,rx,seed,rounds,K,T,room,tighten,paired=paired); R.tm.update(chains=0.0,diagnostics=0.0); R.history=[]; out=None
    for q in range(more+1):
        t=time.time(); out=chains(R,ST,SW*2**q,0 if q else BURN,seed+1000003*q,T,start_from=out[-1].copy() if q else None); R.tm["chains"]=round(R.tm["chains"]+time.time()-t,1); t=time.time(); R.out=out; R.v=fluxes(R,out); R.sw=SW*2**q; R.ok,R.failed=verdict(R,out,R.v,seed); R.tm["diagnostics"]=round(R.tm["diagnostics"]+time.time()-t,1); R.history.append((R.sw,list(R.failed)))
        if not set(R.failed)&{"ess","rhat","never","start_z","chord"}: break
    if proof:
        t=time.time(); p_=prove(R.S,R.L,R.o); R.ok.update(proof_interior=p_.interior,proof_dual=p_.dual); R.tm["proof"]=round(time.time()-t,1)
        if not (p_.interior and p_.dual): R.failed.append("proof")
    K_=R.ok; K_["total_s"]=round(time.time()-T0,1); cc=K_["chord"]; say(f"{label}: dimension {K_['dim']}, {K_['groups']} groups, {K_['constants']} constant, always tight {K_['tight']}, room {K_['room']:.2g}, debris {K_['debris'][0]} ({K_['debris'][1]:.0e}); {R.v.shape[1]} draws, {R.sw} sweeps apart{' after '+str(R.history[:-1]) if len(R.history)>1 else ''}: ESS min/median {K_['ess']:.0f}/{K_['ess_median']:.0f}, R-hat max {K_['rhat']:.4f}; balance {K_['balance']:.0e} (relative {K_['relative']:.0e}), violation {K_['violation']:.0e}, step error {K_['step_error']:.0e}, starts z {K_['start_z']:.2f} max {K_['start_zmax']:.1f}; chord mean {cc['mean']:.4f} spread {cc['spread']:.4f} z {cc['rms_z']:.2f}/{cc['rms_z2']:.2f}"+(f"; exact proof {K_['proof_interior'] and K_['proof_dual']}" if proof else "")+f"; {K_['total_s']}s {R.tm}; FAILED: {R.failed or 'nothing'}"); return R
# ---- the instance: stress medium, growth >= half of its maximum, ATP hydrolysis >= 1, PAH >= 75 % (healthy) or <= 3 % (PKU) of its maximum
def limits(h):               # MU: largest growth on the stress medium; PM: largest PAH flux with half of that growth and ATP hydrolysis >= 1
    lb,ub=medium(h); j=[h.ix[x] for x in ("MAR13082","MAR03964","MAR08539")]
    def top(l,u,i): A0,r,c=ruiz(h.S); cost=np.zeros(len(l)); cost[i]=-1; Q=sure(A0,cost,l/c,u/c,np.zeros(len(r)),np.zeros(len(r))); return float(Q.x[i]*c[i])
    MU=top(lb,ub,j[0]); l=lb.copy(); l[j[0]]=.5*MU; l[j[1]]=1.0; return lb,ub,j,MU,top(l,ub,j[2])
def condition(lim,kind):
    lb,ub,(b,a,p),MU,PM=lim; l,u=lb.copy(),ub.copy(); l[b]=.5*MU; l[a]=1.0
    if kind=="healthy": l[p]=.75*PM
    else: u[p]=.03*PM
    return l,u
def main():
    h=load_hg(); lim=limits(h); lb,ub,(b,a,p),MU,PM=lim; print(f"largest growth {MU:.10f}, largest PAH flux {PM:.10f}")
    l,u=lb.copy(),ub.copy(); l[b]=u[b]=.0648; L,o,q=classify(h.S,l,u,h.rx); print("growth fixed at 0.0648: dimension",o.d,"proved",q.interior and q.dual); C=conetight(h.S,l,u,verbose=False); print("   the old conetight:",C.status,"dimension",len(C.k)-exact_rank(h.S[:,C.k])[0],"with",int(C.tight.sum()),"always tight instead of",int(L.tight.sum()))
    for f in (1.0,1.001):
        l=lb.copy(); l[b]=f*MU
        try: prep(h.S,l,ub,h.rx,verbose=False)
        except Refused as e: print(f"growth at {f} of its maximum REFUSED:",str(e)[:230])
    return h,[sample3(h.S,*condition(lim,k),h.rx,label=k,proof=True) for k in ("healthy","PKU")]
if __name__=="__main__": main()
