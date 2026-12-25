"""Acceptance tests of prep_fixed.py: about 9 minutes with 3 threads; `quick` skips the samplings of Human-GEM."""
import sys
globals().update({k:v for k,v in vars(__import__("prep_fixed")).items() if not k.startswith("__")})          # every name, also those with a leading underscore; this module keeps its own list of compiled kernels
# Acceptance tests of the corrected preparation and sampler; run after HGFIX
import scipy.linalg as sla
# independent check of the law: billiard paths (straight lines, mirror reflections; another algorithm, its own directions and its own walls, taken from lb and ub) must leave the distribution of the draws unchanged
@nb.njit(fastmath=True,error_model="numpy",nogil=True)
def _bpath(z,q,p,w,G,C,L,U,T,maxr):        # one path of length T; z,q: isotropic position and velocity; p,w: position and velocity of every normalised wall pair
    n=p.shape[0]; d=z.shape[0]; left=T; hits=0; last=-1
    while True:
        tm=1e300; hit=-1; best=left
        for j in range(n):
            y=w[j]; a=(U[j]-p[j]) if y>0 else (L[j]-p[j]); t=a/y if y!=0 else 1e300
            if t<tm: tm=t
        if tm<best:
            for j in range(n):          # who is it
                y=w[j]
                if y!=0:
                    a=(U[j]-p[j]) if y>0 else (L[j]-p[j])
                    if a/y<=tm and j!=last: hit=j; break
            if hit<0:                    # only the wall just left answers (rounding): take the next one
                tm=1e300
                for j in range(n):
                    y=w[j]
                    if y!=0 and j!=last:
                        a=(U[j]-p[j]) if y>0 else (L[j]-p[j]); t=a/y
                        if t<tm: tm=t; hit=j
                if tm>=left: hit=-1
            if hit>=0: best=max(tm,0.0)
        for j in range(n): p[j]+=best*w[j]
        for j in range(d): z[j]+=best*q[j]
        left-=best
        if hit<0: return hits
        c=2.0*w[hit]; g=C[hit]; r=G[hit]
        for j in range(n): w[j]-=c*g[j]
        for j in range(d): q[j]-=c*r[j]
        last=hit; hits+=1
        if hits>=maxr: return -hits
@nb.njit(nogil=True,error_model="numpy")
def _bchain(z,G,C,L,U,T0,paths,seed,maxr):
    np.random.seed(seed); n=G.shape[0]; d=G.shape[1]; p=np.empty(n); w=np.empty(n); q=np.empty(d); tot=0; back=0
    for s in range(paths):
        for j in range(d): q[j]=np.random.standard_normal()
        p[:]=G@z; w[:]=G@q; z0=z.copy(); r=_bpath(z,q,p,w,G,C,L,U,T0*(.5+np.random.random()),maxr); tot+=abs(r); p[:]=G@z; v=0.0
        for j in range(n): v=max(v,L[j]-p[j],p[j]-U[j])
        if r<0 or v>1e-7: z[:]=z0; back+=1      # a path that did not end, or left the body: stay (the paths are reversible, so the uniform law is kept)
    return tot,back
def billiard_invariance(R,n=360,paths=12,T0=2.0,seed=5,T=3):
    o=R.o; k=R.k; mv=np.flatnonzero(~o.const); fr=o.nb_; X=R.v[k]; base=X.mean(1); sd=X[fr].std(1); Z=((X[fr]-base[fr,None])/sd[:,None]).T; Lc=np.linalg.cholesky(.95*(Z.T@Z)/len(Z)+.05*np.eye(o.d)); A=(o.N.toarray()[mv]*sd)@Lc; g=np.linalg.norm(A,axis=1); A/=g[:,None]; lo=(R.lb[k][mv]-base[mv])/g; hi=(R.ub[k][mv]-base[mv])/g
    c=o.c_of[k][mv]; rep=np.full(o.n,-1); rep[c[::-1]]=np.arange(len(mv))[::-1]; s=np.sign(np.einsum("ij,ij->i",A,A[rep[c]])); Lw=np.full(o.n,-np.inf); Uw=np.full(o.n,np.inf); np.maximum.at(Lw,c,np.where(s>0,lo,-hi)); np.minimum.at(Uw,c,np.where(s>0,hi,-lo)); W=np.ascontiguousarray(A[rep]); C=W@W.T; pick=np.random.default_rng(seed).choice(len(Z),n,replace=False); Z0=np.ascontiguousarray(sla.solve_triangular(Lc,Z[pick].T,lower=True).T); a=Z0@W.T; t=time.time()
    with ThreadPoolExecutor(T) as ex: I=list(ex.map(lambda q:_bchain(Z0[q],W,C,Lw,Uw,T0,paths,seed*1000+q,200000),range(n)))
    b=Z0@W.T; zs=[]
    for f in (lambda x:x,lambda x:x**2,np.abs,lambda x:x>0,lambda x:np.minimum(x-Lw,Uw-x)): D=f(b).astype(float)-f(a); s_=D.std(0,ddof=1); zs.append(D.mean(0)[s_>0]/(s_[s_>0]/np.sqrt(n)))
    q=np.array([np.corrcoef(a[:,j],b[:,j])[0,1] for j in range(0,o.n,7)]); return dict(rms_z=[round(float(np.sqrt(np.mean(z**2))),3) for z in zs],max_z=round(float(max(np.abs(z).max() for z in zs)),2),reflections=round(sum(i[0] for i in I)/n/paths),rejected=sum(i[1] for i in I),start_outside=float(max((Lw-a).max(),(a-Uw).max())),correlation=round(float(np.median(q)),3),seconds=round(time.time()-t))
def coupling(A,B):           # correlation of draw i of one sample with draw i of the other: root mean square over the fluxes that vary in both, and largest
    ok=(A.std(1)>1e-9)&(B.std(1)>1e-9); a,b=[(x-x.mean(1,keepdims=True))/x.std(1,keepdims=True) for x in (A[ok],B[ok])]; c=(a*b).mean(1); return float(np.sqrt(np.mean(c**2))),float(np.abs(c).max())
def data_like(h,l,u,w):      # every exchange that is active in the flux vector of least total flux is confined to +-w of its value there
    m,n=h.S.shape; A0,r,c=ruiz(h.S); q=lpx(sp.hstack([A0,-A0]),np.r_[c,c],np.r_[np.maximum(l,0)/c,np.maximum(-u,0)/c],np.r_[np.maximum(u,0)/c,np.maximum(-l,0)/c],np.zeros(m),np.zeros(m),solver="ipm",run_crossover="on"); x=(q.x[:n]-q.x[n:])*c; l1,u1=l.copy(),u.copy()
    for j in h.ex:
        if abs(x[j])>1e-6: a=float(f"{x[j]:.6g}"); d=float(f"{abs(x[j])*w:.3g}"); l1[j]=max(a-d,l[j]) if l[j]<0 else a-d; u1[j]=a+d
    return l1,u1
def dec(x,k=2): return np.array([float(f"{y:.{k}g}") for y in np.atleast_1d(np.asarray(x,float))])
def embed(S,l,u,g):          # hides a body with known moments behind EXACT decimals: units over nine orders, pass-through metabolites for 30 % of the fluxes, half of the rows mixed with others, rows rescaled, permutation
    S=sp.csc_matrix(S); m,n=S.shape; U=dec(10**g.uniform(-3,6,n)); pick=np.flatnonzero(g.random(n)<.3); q=len(pick); c=dec(10**g.uniform(-1,1,q)); D=1/U; l1,u1=l*D,u*D; A=(S@sp.diags(U)).tolil(); W=sp.lil_matrix((m,q))
    for a,j in enumerate(pick): W[:,a]=(A[:,j].toarray().ravel()*c[a])[:,None]; A[:,j]=0
    E=sp.lil_matrix((q,n)); E[np.arange(q),pick]=1; B=sp.csr_matrix(sp.bmat([[A.tocsc(),W.tocsc()],[E.tocsc(),-sp.diags(c)]],format="csr") if q else sp.csr_matrix(A)); M=B.shape[0]; a=g.permutation(M); half=M//2; src,dst=a[:half],a[half:2*half]; B=B+sp.csr_matrix((g.choice([-2.,-1.,1.,2.,3.],half),(dst,src)),shape=(M,M))@B
    B=sp.csc_matrix(sp.diags(10.0**g.integers(-2,3,M))@B); B.data=np.array([float(f"{y:.8g}") for y in B.data]); B.eliminate_zeros(); big=np.full(q,1e6*max(np.max(np.abs(u1[np.isfinite(u1)]),initial=1),1)); lw=np.where(l[pick]>=0,0.0,-big); p=g.permutation(n+q); return B[:,p],np.r_[l1,lw][p],np.r_[u1,big][p],np.argsort(p)[:n],D
def known(tag,S,l,u,m1,m2,dim,seed=1,**kw):
    B,bl,bu,at,D=embed(S,np.asarray(l,float),np.asarray(u,float),np.random.default_rng(seed)); R=sample3(B,bl,bu,np.arange(B.shape[1]).astype(str),seed=seed,label=tag,**kw); X=R.v[at]/D[:,None]; ok=np.isfinite(m1)&(X.std(1)>1e-9*np.abs(X).max(1)); zz=lambda Y,ex:(lambda q:(q.mean(1)-ex)/(q.std(1,ddof=1)/8))(Y.reshape(Y.shape[0],-1,64).mean(1)); z=[float(np.sqrt(np.mean(zz(X[ok]**p,m[ok])**2))) for p,m in ((1,m1),(2,m2))]; good=R.ok["dim"]==dim and max(z)<1.2 and not R.failed; print(f"   {tag}: dimension {R.ok['dim']} (true {dim}), rms z of means {z[0]:.3f}, of second moments {z[1]:.3f} -> {'pass' if good else 'FAIL'}"); return good
def acceptance(h,full=True):
    bad=[]; inf=np.inf; check=lambda tag,got,want:(print(f"   {tag}: {got} (wanted {want}) -> {'pass' if got==want else 'FAIL'}"),bad.append(tag) if got!=want else None)
    def dimof(S,l,u,rx,**kw):
        try: return setup(S,l,u,rx,**kw).o.d
        except Refused as e: return "point" if hasattr(e,"point") else "refused"
    print("1. small bodies"); one=[{0:1,1:1,2:-1}]; eq=[{0:1,1:-1}]; two=[{0:1,1:1,2:-1},{1:1,3:-1}]; pair=[{0:1,1:-1},{2:1,3:-1}]
    for tag,rows,n,l,u,want,kw in (("flux fixed at 1",one,3,[0,0,1],[1,1,1],1,{}),("lower bound on the sum",one,3,[0,0,1],[1,1,5],2,{}),("infinite caps, bounded body",one,3,[0,0,0],[inf,1e30,5],2,{}),("no zero bound",one,3,[-1,-1,-2],[1,1,2],2,{}),("two bounds force each other",eq,2,[0,1],[1,5],"refused",{}),("the same, tighten",eq,2,[0,1],[1,5],"point",dict(tighten=True)),("three bounds force one another, tighten",two,4,[0,0,2,0],[1,5,5,1],"point",dict(tighten=True)),("forced beside free, tighten",pair,4,[0,1,0,0],[1,5,10,10],1,dict(tighten=True)),("forced with a sign, tighten",one,3,[1,0,0],[5,5,1],"point",dict(tighten=True)),("contradiction",eq,2,[0,2],[1,5],"refused",{}),("crossed bounds",eq,2,[5,0],[1,9],"refused",{}),("unbounded",eq,2,[0,0],[inf,inf],"refused",{}),("not a number",eq,2,[0,0],[1,np.nan],"refused",{}),("dusty cap",eq,2,[0,0],[1e-14,1],"refused",{})):
        check(tag,dimof(block(rows,n),np.array(l,float),np.array(u,float),np.arange(n).astype(str),**kw),want)
    Z=sp.coo_matrix((np.array([1.,1.,-1.,0.]),([0]*4,[0,1,2,3])),shape=(1,4)); check("zero stored in the matrix",dimof(Z,np.zeros(4),np.array([1,1,1.5,4]),np.arange(4).astype(str)),3)
    n=70000; wid=1+np.arange(n)/n; pt=np.arange(n+1,dtype=np.int64); I=np.arange(n,dtype=np.uint32); val=np.ones(n); LU=np.stack([np.zeros(n),wid],1).copy(); x=np.full((n,8),.25); st=np.random.default_rng(0).integers(1,2**63,8).astype(np.uint64); s=np.zeros(10,np.int64); acc=np.zeros(n); K32=FN32()
    for q in range(200): K32(P(x),P(s),10,n,P(pt),P(pt[1:].copy()),P(I),P(val),P(LU),P(st)); acc+=x.mean(1)/200
    check("70,000 groups: rms error of the means below 2 % everywhere",bool(max(np.sqrt(np.mean((a/b*2-1)**2)) for a,b in ((acc[:65536],wid[:65536]),(acc[65536:],wid[65536:])))<.02),True)
    print("2. bodies with known moments behind exact decimals"); n=300; w=dec(10**np.linspace(-6,3,n)); e=slab_exact(400,150,.3,1e-6); S,l,u=P_slab(400,150,.3,1e-6); u=u.copy(); u[:400]=2; tot=.037
    for a in (known("box, widths 1e-6 to 1e3",block([{i:1,n+i:-1} for i in range(n)],2*n),np.zeros(2*n),np.r_[w,w],np.r_[w,w]/2,np.r_[w,w]**2/3,n),known("simplex with a fixed total",block([{**{i:1 for i in range(n)},n:-1}],n+1),np.r_[np.zeros(n),tot],np.r_[np.full(n,2*tot),tot],np.full(n+1,tot/n),np.full(n+1,2*tot**2/n/(n+1)),n-1),known("simplex cut by a slab of width 1e-6",S,l,u,np.r_[np.full(150,e.m1),np.full(250,e.m0),1.0,e.s1],np.r_[np.full(150,e.q1),np.full(250,e.q0),1.0,e.s2],399,room=1e-9)): bad+=[] if a else ["known moments"]
    print("3. Human-GEM: dimension and exact proof"); lim=limits(h); lb,ub,(b,a,p),MU,PM=lim; g,o2,lac=h.EX("glucose"),h.EX("O2"),h.ix["MAR09135"]; mk=lambda l={},u={},eq={}:(lambda x,y:([x.__setitem__(i,v) for i,v in {**l,**eq}.items()],[y.__setitem__(i,v) for i,v in {**u,**eq}.items()],(x,y))[2])(lb.copy(),ub.copy()); print(f"   largest growth {MU:.10f}, largest PAH flux {PM:.10f}")
    for tag,(l,u),want,kw in (("healthy",condition(lim,"healthy"),3951,{}),("PKU",condition(lim,"PKU"),3951,{}),("as distributed",(h.lb.copy(),h.ub.copy()),4624,{}),("growth fixed",mk(eq={b:.0648}),3950,{}),("growth and ATP fixed",mk(eq={b:.0648,a:1.0}),3949,{}),("growth, ATP, glucose and lactate fixed",mk(eq={b:.0648,a:1.0,g:-.7,lac:.5}),3947,{}),("largest growth, tighten",mk(l={b:MU,a:1.0}),3694,dict(tighten=True))):
        try: L,o,q=classify(h.S,l,u,h.rx,**kw); got=(o.d,q.interior and q.dual)
        except Refused as e_: got=str(e_)[:150]
        check(tag+": dimension, proved",got,(want,True))
    nn=ub.copy(); nn[a]=np.nan
    for tag,(l,u) in (("growth 0.1 % above the maximum",mk(l={b:1.001*MU})),("growth at the maximum",mk(l={b:MU})),("no finite internal caps",(np.where(lb<=-1000,-inf,lb),np.where(ub>=1000,inf,ub))),("a cap that is not a number",(lb.copy(),nn)),("PAH floor above its cap",mk(l={p:.09},u={p:.05})),("glucose cap of 1e-14",mk(l={g:-1e-14})),("ATP hydrolysis at least 200",mk(l={a:200.0}))):
        try: prep(h.S,l,u,h.rx,verbose=False); got="accepted"
        except Refused as e_: got="refused"; print("     ",str(e_)[:260])
        check(tag,got,"refused")
    Rs=[]
    if full:
        print("4. Human-GEM: samples, proof, billiard paths, independence of the two conditions")
        for w in (.05,.002): R=sample3(h.S,*data_like(h,*condition(lim,"healthy"),w),h.rx,label=f"healthy, active exchanges within {100*w:g} % of a reference",proof=True); bad+=[f"data {w}: "+x for x in R.failed]
        for kind in ("healthy","PKU"):
            R=sample3(h.S,*condition(lim,kind),h.rx,label=kind,proof=True); Rs.append(R); bad+=[kind+": "+x for x in R.failed]
            q=billiard_invariance(R); print("   billiard paths applied to 360 draws, change of mean, square, size, sign, distance to the nearest wall:",q); bad+=[] if max(q["rms_z"])<1.06 and q["max_z"]<6 and q["rejected"]==0 else [kind+": billiard"]
        c=coupling(Rs[0].v,Rs[1].v); check(f"same seed, healthy against PKU: correlation of draws with the same index rms {c[0]:.4f}, largest {c[1]:.3f}, below 0.015 and 0.06",bool(c[0]<.015 and c[1]<.06),True)
    print("ACCEPTANCE:" if full else "ACCEPTANCE without samples:",bad or "every test passed"); return bad,Rs
if __name__=="__main__": sys.exit(1 if acceptance(load_hg(),full="quick" not in sys.argv[1:])[0] else 0)
