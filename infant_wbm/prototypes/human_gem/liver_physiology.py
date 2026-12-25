# Reference copy of one agent's code, as delivered; it expects the names of lab.py in the same namespace.
# Load after the lab blocks HGLAB HGMED HGFVA HGCONE HGSAMPLE. No file is written; liver_genes() and inborn() read the local HPA file.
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
def relax(h,lb,ub):
    "smallest total relative change of the bounds in h.rows that restores feasibility: (total, [(id, lb, ub, flux needed)]); total 0 = feasible"
    ids=[r[0] for r in h.rows if lb[h.ix[r[0]]]<ub[h.ix[r[0]]] and r[0] not in FIX]; J=np.array([h.ix[r] for r in ids]); sc=np.maximum(np.abs(lb[J]),np.abs(ub[J])); m=len(J); S=h.S; n=S.shape[1]; A0,_,cs=ruiz(S); l,u=lb.copy(),ub.copy(); l[J]=np.minimum(h.lb[J],lb[J]); u[J]=np.maximum(h.ub[J],ub[J])
    E=sp.csc_matrix((cs[J]/sc,(np.arange(m),J)),shape=(m,n)); A=sp.bmat([[sp.csc_matrix(A0),None,None],[E,sp.identity(m),-sp.identity(m)]],format="csc"); z=np.zeros(S.shape[0])
    st,x,_=hsolve(A,np.r_[np.zeros(n),np.ones(2*m)],np.r_[l/cs,np.zeros(2*m)],np.r_[u/cs,np.full(2*m,1e4)],np.r_[z,lb[J]/sc],np.r_[z,ub[J]/sc],dict(solver="simplex",time_limit=100.0))
    if st!="Optimal": return None,[st]
    v=x[:n]*cs; e=x[n:n+m]+x[n+m:]; return float(e.sum()),[(ids[i],float(lb[J[i]]),float(ub[J[i]]),float(v[J[i]])) for i in np.argsort(-e) if e[i]>1e-6]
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
    "inborn-error test in the healthy fasted liver: without the enzyme a faithful model must lose a measured function. {gene: [] if nothing is lost, else what is lost}"
    lb,ub=liver_bounds(h,"healthy",fix=fix); out={}
    for nm in ["none","PCK1+PCK2"]+[g for g in IEM if g!="PCK2"]+["G6PC1"]:
        l,u,_=liver_genes(h,lb,ub,{IEM[g] for g in nm.split("+") if g in IEM},cut)
        if nm=="G6PC1": l[h.ix["MAR04521"]]=u[h.ix["MAR04521"]]=0      # the isozyme G6PC3 does not rescue patients
        t,V=relax(h,l,u); out[nm]=V if t is None else [h.nm[h.ix[r]].replace("Exchange of ","")+" %.3g instead of %.3g..%.3g"%(v,a,b) for r,a,b,v in V] if t>1e-6 else []
    return out
def prepare(h,condition,w=.5,cap=10.0,genes=False):
    "bounds ready to sample. w=None: the full measured ranges; otherwise the reconciled means +- w sd. genes=True adds the liver expression filter"
    lb,ub=liver_bounds(h,condition,cap); lb,ub,ng=liver_genes(h,lb,ub) if genes else (lb,ub,0); l,u,nb,d=close_blocked(h.S,lb,ub); st,T=reconcile(h,h.S,l,u,measured(h,condition))
    if w is not None:
        for r,(b,s,v,z) in T.items(): j=h.ix[r]; l[j],u[j]=max(l[j],v-w*s),min(u[j],v+w*s)
    L=conetight(h.S,l,u,verbose=False); return l,u,dict(cone=L.st2,slack=round(L.z,3),inside=L.inside,dimension=d,blocked=nb,closed_by_genes=ng,reconcile=st,moved={r:round(x[3],2) for r,x in T.items() if abs(x[3])>.01})
def demo(conditions=("healthy","pku"),w=.5,genes=False):
    h=load_hg(); refine(h); out={}
    for cond in conditions:
        lb,ub,info=prepare(h,cond,w,genes=genes); L0=LP(h.S,lb,ub); j=h.ix["MAR08539"]; print(cond,info,"PAH %.3g to %.3g"%(L0.opt(j,-1)[0],L0.opt(j,1)[0]),flush=True)
        R=sample2(h.S,lb,ub,h.rx,seed=1,T=3,slow=False,label=cond); out[cond]=(R,lb,ub); V=R.v; e=lambda n:V[h.EX(n)]
        for n,x in {"O2":-e("O2"),"RQ":-e("CO2")/e("O2"),"glucose":e("glucose"),"ketones":V[h.ix["LIV_KB"]],"urea":e("urea"),"ATP synthase":V[h.ix["MAR06916"]],"PEPCK":V[h.ix["MAR04101"]]+V[h.ix["MAR04103"]],"PAH":V[j],"phenylpyruvate":e("phenylpyruvate"),"phenyllactate":e("Phenyllactate"),"phenylacetylglutamine":e("phenylacetylglutamine"),"Tyr exchange":e("tyrosine")}.items(): print("   %-22s median %.3g, 5-95 %% %.3g to %.3g"%(n,*np.percentile(x,[50,5,95])),flush=True)
    return h,out
def main():
    h,out=demo(("healthy","pku"),.5); print(inborn(h))      # about 3 minutes with 3 threads; expected: PAH medians 4.4e-4 and 6.5e-5, R-hat <= 1.004, 9 of 17 inborn errors lose a function
# main()
