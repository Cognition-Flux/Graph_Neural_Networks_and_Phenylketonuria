# Reference copy of one agent's code, as delivered; it expects the names of lab.py in the same namespace.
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
def main():
    h=load_hg(); D=__import__("os").path.expanduser("~")+"/data/pku_infant_wbm/raw/Human-GEM/data/metabolicTasks/metabolicTasks_"; S,lb,ub,log=curate(h); print(len(log),"changes")
    for q in log: print("  ",q)
    for lab,(a,b) in (("distributed",(h.lb,h.ub)),("curated",(lb,ub))):
        print("==",lab); [print("  ",k,v) for k,v in defects(h,a,b).items()]; [print("  ",k,v) for k,v in state(h,a,b).items()]
        for f in ("VerifyModel","Essential"): print("  tasks",f,tasks(h,a,b,D+f+".txt"))
    a,b=lb.copy(),ub.copy(); j=h.ix["MAR06916"]; a[j]=b[j]=0; print("negative control, ATP synthase shut",tasks(h,a,b,D+"Essential.txt"))
main()
# To sample: h.lb,h.ub=lb,ub; l,u=medium(h); then set growth, ATP hydrolysis and PAH bounds as in state() and call sample2(S,l,u,h.rx,seed=1,label="curated",T=3)
