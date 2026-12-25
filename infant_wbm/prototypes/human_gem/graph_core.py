import io,re,ast,json,time,hashlib,collections,urllib.request,concurrent.futures as cf
import numpy as np,pandas as pd,yaml,scipy.sparse as sp
SHA="142eb12c093b8c713967de3b3699e7a6d9196f13"; M,Q,TH,DE="model/","data/testResults/","data/thermodynamics/","data/deprecatedIdentifiers/"
RQC={TH+"loopExceptions.tsv":"loop_exception_",TH+"reversibilityExceptions.tsv":"reversibility_exception_",Q+"macaw_results.tsv":"macaw_",Q+"qc_reversibility.csv":"qc_rev_",Q+"balance_results.csv":"qc_bal_",Q+"qc_split_compartments.csv":"qc_split_"}
FILES=[M+"Human-GEM.yml",M+"reactions.tsv",M+"metabolites.tsv",M+"genes.tsv",TH+"reactionDeltaG.tsv",*RQC,Q+"qc_structure_consistency.csv",Q+"gene-essential.csv",DE+"deprecatedReactions.tsv",DE+"deprecatedMetabolites.tsv"]
def web(p,tries=4):
    for k in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request("https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/"+SHA+"/"+p,headers={"User-Agent":"research-script"}),timeout=60).read()
        except OSError:
            if k==tries-1: raise
            time.sleep(2*k+1)
def fetch(F=FILES):
    with cf.ThreadPoolExecutor(4) as ex: return dict(zip(F,ex.map(web,F)))
class GemLoader(yaml.CSafeLoader): "YAML 1.1 reads the name and formula NO (nitric oxide) as False: keep such scalars as text"
GemLoader.yaml_implicit_resolvers={k:[(t,r) for t,r in v if not t.endswith((":bool",":null",":timestamp"))] for k,v in yaml.CSafeLoader.yaml_implicit_resolvers.items()}
def table(b,p=""): c=p.endswith(".csv"); return pd.read_csv(io.BytesIO(b),sep="," if c else "\t",dtype=str,keep_default_na=False,na_filter=False,quoting=0 if c else 3)
def nul(s): return pd.Series([x if x else None for x in s],dtype=object)
COMPS=list("cegilmnrx"); PH=dict(c=7.2,n=7.2,r=7.2,m=8.0,x=7.0,g=6.6,l=5.0,e=7.4)   # pH of estimateReactionDeltaG.py; none given for i
MASS=dict(H=1.008,C=12.011,N=14.007,O=15.999,P=30.973762,S=32.06,F=18.998403,Cl=35.45,Br=79.904,I=126.90447,Se=78.971,Fe=55.845,Co=58.933194,Na=22.98977,K=39.0983,Li=6.94,Mg=24.305,Ca=40.078,Zn=65.38,Cu=63.546,As=74.921595,Ba=137.327)
ELEMENTS=list(MASS)+["R","X","Y"]; DA=np.array([*MASS.values()])     # R, X, Y stand for an unspecified group, not for an atom
CURRENCY="H2O|H+|O2|CO2|HCO3-|Pi|PPi|ATP|ADP|AMP|GTP|GDP|GMP|UTP|UDP|UMP|CTP|CDP|CMP|NAD+|NADH|NADP+|NADPH|FAD|FADH2|CoA|Na+|K+|chloride|Ca2+|NH3|NH4+|H2O2|PAPS|PAP|SAM|SAH|ubiquinone|ubiquinol|ferricytochrome C|ferrocytochrome C|sulfate".split("|")
def formula(f):
    o=collections.Counter(); [o.update({e:int(n or 1)}) for e,n in re.findall(r"([A-Z][a-z]?)(\d*)",f or "")]; assert set(o)<=set(ELEMENTS),f; return [o[e] for e in ELEMENTS]
def parse(rule):
    "GPR text -> gene | (and, ...) | (or, ...)"
    t=re.findall(r"\(|\)|[^\s()]+",rule); p=[0]
    def atom():
        x=t[p[0]]; p[0]+=1
        if x=="(": x=level("or"); assert t[p[0]]==")"; p[0]+=1
        return x
    def level(op):
        f=atom if op=="and" else lambda:level("and"); a=[f()]
        while p[0]<len(t) and t[p[0]]==op: p[0]+=1; a.append(f())
        return a[0] if len(a)==1 else (op,*a)
    x=level("or"); assert p[0]==len(t); return x
def render(x,top=True): return x if isinstance(x,str) else ("%s" if top else "(%s)")%(" "+x[0]+" ").join(render(y,False) for y in x[1:])
def groups(x):
    "gene sets that act together (disjunctive normal form), in order of appearance, without repeats"
    if isinstance(x,str): return [frozenset([x])]
    P=[groups(y) for y in x[1:]]; o=P[0]
    if x[0]=="or": return list(dict.fromkeys(g for p in P for g in p))
    for p in P[1:]: o=list(dict.fromkeys(a|b for a in o for b in p))
    return o
def flat(x,gi,parent=-1,out=None):
    "tree -> rows (kind 0 gene 1 and 2 or, gene or -1, parent row or -1) in reading order"
    out=[] if out is None else out; i=len(out); s=isinstance(x,str); out.append((0 if s else 1 if x[0]=="and" else 2,gi[x] if s else -1,parent))
    if not s: [flat(y,gi,i,out) for y in x[1:]]
    return out
def unflat(rows,genes):
    kids=collections.defaultdict(list); [kids[r[2]].append(i) for i,r in enumerate(rows)]; f=lambda i:genes[rows[i][1]] if rows[i][0]==0 else ("and" if rows[i][0]==1 else "or",*map(f,kids[i])); return f(0)
def csr(L,dt): return dict(ptr=np.r_[0,np.cumsum([len(x) for x in L])].astype("i8"),value=np.array([y for x in L for y in x],dtype=dt))
def ei(a,b): return np.stack([np.asarray(a,"i8"),np.asarray(b,"i8")])
def matrix(g,shape=None):
    a,b=(g["edges"][k] for k in(("metabolite","substrate_of","reaction"),("reaction","produces","metabolite"))); return sp.csc_matrix((np.r_[-a["stoich"],b["stoich"]],(np.r_[a["edge_index"][0],b["edge_index"][1]],np.r_[a["edge_index"][1],b["edge_index"][0]])),shape or (len(g["nodes"]["metabolite"]),len(g["nodes"]["reaction"])))
def core(D):
    Y=dict(yaml.load(D[M+"Human-GEM.yml"],Loader=GemLoader)); me,rx,ge=([dict(x) for x in Y[k]] for k in("metabolites","reactions","genes")); mid,rid,gid=([x["id"] for x in l] for l in(me,rx,ge)); N={}; E={}; R={}; n,m=len(rid),len(mid)
    def ann(T,p,key):    # the rows of the annotation tables are NOT in model order: join by identifier, fail loudly
        A=table(D[p]); assert A[key].is_unique and set(A[key])==set(T.id); row=pd.Series(range(len(A)),A[key]).loc[T.id].to_numpy(); A=A.iloc[row].reset_index(drop=True)
        for c in A.columns.drop(key): T[c]=nul(A[c])
        T["annotation_row"]=row; return A
    def left(p,key,pre,ids):
        X=table(D[p],p); assert X[key].is_unique and set(X[key])<=set(ids),p; X=X.set_index(key).reindex(ids).reset_index(drop=True); X.columns=[pre+c for c in X.columns]; return X.astype(object).where(X.notna(),None)
    # metabolite and compound
    T=pd.DataFrame(dict(id=mid,name=[x["name"] for x in me],compartment=[x["compartment"] for x in me],charge=np.array([x["charge"] for x in me],"f4"),formula=nul(x.get("formula") for x in me),metFrom=nul(x.get("metFrom") for x in me))); A=ann(T,M+"metabolites.tsv","mets")
    cid=list(dict.fromkeys(A.metsNoComp)); m2c=A.metsNoComp.map({c:i for i,c in enumerate(cid)}).to_numpy(); first=np.unique(m2c,return_index=True)[1]; same=lambda c:T.groupby(m2c)[c].nunique(dropna=False).to_numpy()==1; Zm=np.array([formula(f) for f in T.formula],"i4")
    C=T.iloc[first][["name","charge","formula"]+[c for c in A.columns[2:] if same(c).all()]].reset_index(drop=True); C.insert(0,"id",cid); C["metSmiles"]=T.groupby(m2c).metSmiles.first().to_numpy(); Z=Zm[first]
    C["has_formula"]=C.formula.notna(); C["formula_conflict"]=~same("formula"); C["smiles_conflict"]=~same("metSmiles"); C["is_generic"]=Z[:,-3:].any(1); C["n_carbon"]=Z[:,1]; C["n_heavy"]=Z[:,1:-3].sum(1); C["mw"]=np.where(C.has_formula,Z[:,:-3]@DA,np.nan); C["charge_sign"]=np.sign(C.charge).astype("i1"); C["n_compartments"]=np.bincount(m2c); C["is_currency"]=C.name.isin(CURRENCY)
    N["metabolite"]=pd.concat([T,left(Q+"qc_structure_consistency.csv","mets","qc_structure_",mid)],axis=1); N["compound"]=C; R["metabolite_elements"]=dict(columns=ELEMENTS,value=Zm); R["compound_elements"]=dict(columns=ELEMENTS,value=Z)
    # reactions
    ec=[dict(x.get("annotation") or[]).get("ec-code",[]) for x in rx]; ref=[x.get("references") for x in rx]
    T=pd.DataFrame(dict(id=rid,name=[x["name"] for x in rx],lb=[x["lower_bound"] for x in rx],ub=[x["upper_bound"] for x in rx],objective=np.array([x.get("objective_coefficient",0) for x in rx],"f8"),subsystem=[x["subsystem"][0] for x in rx],gpr=nul(x.get("gene_reaction_rule") for x in rx),ec=nul(";".join(x) for x in ec),references=pd.Series(ref,dtype=object),notes=nul(x.get("notes") for x in rx),rxnFrom=[x["rxnFrom"] for x in rx],confidence_score=np.array([x["confidence_score"] for x in rx],"f4")))
    B=ann(T,M+"reactions.tsv","rxns"); T["spontaneous"]=B.spontaneous.eq("1"); T["reversible"]=(T.lb<0)&(T.ub>0); mi={k:i for i,k in enumerate(mid)}
    I,J,V,O=map(np.array,zip(*[(mi[k],j,float(v),q) for j,x in enumerate(rx) for q,(k,v) in enumerate(x["metabolites"])])); s=V<0; O=O.astype("i2")
    E["metabolite","substrate_of","reaction"]=dict(edge_index=ei(I[s],J[s]),stoich=-V[s],position=O[s]); E["reaction","produces","metabolite"]=dict(edge_index=ei(J[~s],I[~s]),stoich=V[~s],position=O[~s]); S=sp.csc_matrix((V,(I,J)),(m,n)); mc=np.array([COMPS.index(x) for x in N["metabolite"].compartment])
    side=[([],[]) for _ in rid]; [side[j][int(v>0)].append((i,abs(v))) for i,j,v in zip(I,J,V)]; lab=["%s[%s]"%(a,COMPS[c]) for a,c in zip(N["metabolite"].name,mc)]; f=lambda l,g:" + ".join(("" if v==1 else "%s "%np.format_float_positional(v,trim="-"))+g[i] for i,v in l); arrow=np.where(T.lb<0," <=> "," => ")
    T["equation"],T["equation_ids"]=([f(a,g)+w+f(b,g) for (a,b),w in zip(side,arrow)] for g in(lab,mid)); T["n_substrates"]=np.bincount(J[s],minlength=n); T["n_products"]=np.bincount(J[~s],minlength=n)
    touch=np.zeros((n,9),bool); touch[J,mc[I]]=True; R["reaction_compartments"]=dict(columns=COMPS,value=touch); T["n_compartments"]=touch.sum(1); F=sp.csc_matrix((np.ones(m),(m2c,range(m))),(len(cid),m)); net=F@S; net.data[abs(net.data)<1e-9]=0; net.eliminate_zeros(); chem=np.diff(net.indptr)>0
    moved=np.array([bool({m2c[i] for i,_ in a}&{m2c[i] for i,_ in b}) for a,b in side]); two=np.asarray((F@abs(S).sign()).max(0).todense()).ravel()>1; one=(T.n_substrates==0)|(T.n_products==0); pool=T.subsystem.isin(["Pool reactions","Artificial reactions"])|T.objective.ne(0)|T.name.str.contains(r"\bpool\b|biomass",case=False)
    T["type"]=np.select([one&touch[:,1]&(T.n_substrates+T.n_products==1),one,moved&~chem,pool,moved],["exchange","demand_or_sink","transport","pool_or_biomass","transport_coupled"],"chemical"); T["sbo"]=np.select([T.objective.ne(0),one,two],["SBO:0000629","SBO:0000627","SBO:0000655"],"SBO:0000176")
    res=S.T@Zm.astype("f8"); chg=S.T@N["metabolite"].charge.to_numpy("f8"); res[abs(res)<1e-6]=0; chg[abs(chg)<1e-6]=0; T["mass_known"]=np.bincount(J[N["metabolite"].formula.isna().to_numpy()[I]],minlength=n)==0; T["mass_balanced"]=T.mass_known&~res.any(1); T["mass_residual_da"]=np.where(T.mass_known,res[:,:-3]@DA,np.nan); T["charge_residual"]=chg
    R["reaction_element_residual"]=dict(columns=ELEMENTS,value=res.astype("f4")); R["reaction_ec"]=csr(ec,object); R["reaction_reference"]=csr([[y.strip() for y in (x or"").split(";") if y.strip()] for x in ref],object); R["reaction_pmid"]=csr([[int(y) for y in re.findall(r"PMID:\s*(\d+)",x or"")] for x in ref],"i8")
    G=left(TH+"reactionDeltaG.tsv","reaction","",rid); T["dGm"]=G.dGm_kJ_per_mol.astype("f8"); T["dGm_sd"]=G.sd_kJ_per_mol.astype("f8"); T["dGm_usable"]=T.dGm_sd<1000; T["dG_compartments"],T["dG_type"],T["dG_hash"]=G.compartments,G.type,G.stoichiometry_hash
    # genes, enzymes (AND groups), proteins
    G=pd.DataFrame(dict(id=gid,name=[x["name"] for x in ge])); ann(G,M+"genes.tsv","genes"); N["gene"]=pd.concat([G,left(Q+"gene-essential.csv","genes","essential_",gid)],axis=1); gi={k:i for i,k in enumerate(gid)}
    rules=list(dict.fromkeys(x for x in T.gpr if x)); k={r:i for i,r in enumerate(rules)}; tree=[parse(r) for r in rules]; dnf=[[tuple(sorted(gi[y] for y in s_)) for s_ in groups(t)] for t in tree]; T["gpr_id"]=np.array([k.get(r,-1) for r in T.gpr],"i4"); fl=[flat(t,gi) for t in tree]; R["gpr_tree"]=dict(ptr=csr(fl,object)["ptr"],value=np.array([r for t in fl for r in t],"i4"),columns=["kind","gene","parent"])
    enz={}; pr=np.array([(enz.setdefault(s_,len(enz)),j) for j,r in enumerate(T.gpr_id) if r>=0 for s_ in dnf[r]]); po=np.array([(x,e) for s_,e in enz.items() for x in s_]); E["enzyme","catalyses","reaction"]=dict(edge_index=ei(*pr.T)); E["gene","part_of","enzyme"]=dict(edge_index=ei(*po.T)); T["n_isozymes"]=np.bincount(pr[:,1],minlength=n)
    N["enzyme"]=pd.DataFrame(dict(id=["ENZ%05d"%(i+1) for i in range(len(enz))],genes=[";".join(gid[x] for x in s_) for s_ in enz],n_subunits=[len(s_) for s_ in enz],n_reactions=np.bincount(pr[:,0]))); up=[(x or"").split(";") for x in G.geneUniProtID]; pi={}; e=np.array([(i,pi.setdefault(p,len(pi))) for i,l in enumerate(up) for p in l if p]); E["gene","encodes","protein"]=dict(edge_index=ei(*e.T)); N["protein"]=pd.DataFrame(dict(id=list(pi),n_genes=np.bincount(e[:,1])))
    N["reaction"]=pd.concat([T]+[left(p,"reaction_id" if "macaw" in p else "reaction",pre,rid) for p,pre in RQC.items()],axis=1); cn=dict(Y["compartments"]); N["compartment"]=pd.DataFrame(dict(id=COMPS,name=[cn[c] for c in COMPS],pH=[PH.get(c,np.nan) for c in COMPS])); si={x:i for i,x in enumerate(dict.fromkeys(T.subsystem))}; N["subsystem"]=pd.DataFrame(dict(id=list(si)))
    E["reaction","belongs_to","subsystem"]=dict(edge_index=ei(range(n),T.subsystem.map(si))); E["metabolite","form_of","compound"]=dict(edge_index=ei(range(m),m2c)); E["metabolite","located_in","compartment"]=dict(edge_index=ei(range(m),mc)); N["metabolite"]["degree"]=np.bincount(I,minlength=m); C["n_reactions"]=np.diff(sp.csr_matrix(F@abs(S)).indptr)
    return dict(nodes=N,edges=E,ragged=R,deprecated={k:table(D[DE+k+".tsv"]) for k in("deprecatedReactions","deprecatedMetabolites")},meta=dict(yaml=dict(Y["metaData"]),commit=SHA,sha256={k:hashlib.sha256(v).hexdigest() for k,v in D.items()}))
def yaml_lines(g):
    "the YAML of the release, written again from the tables alone (scalars without quotes)"
    N,E,R=g["nodes"],g["edges"],g["ragged"]; m=N["metabolite"]; r=N["reaction"]; na=lambda x:x is None or x!=x; mid=m.id.to_numpy(); gid=N["gene"].id.to_list(); st=[[] for _ in r.id]; o=["!!omap","- metaData: !!omap"]+["  - %s: %s"%x for x in g["meta"]["yaml"].items()]+["- metabolites:"]
    for x in m[["id","name","compartment","charge","formula","metFrom"]].itertuples(index=False): o+=["  - !!omap"]+["    - %s: %s"%(k,float(v) if k=="charge" else v) for k,v in x._asdict().items() if not na(v)]
    for k,w in((("metabolite","substrate_of","reaction"),-1),(("reaction","produces","metabolite"),1)):
        e=E[k]; a=e["edge_index"][::w]; [st[j].append((p,mid[i],w*v)) for j,i,v,p in zip(*a,e["stoich"],e["position"])]
    p=R["gpr_tree"]["ptr"]; q=R["reaction_ec"]; rules=[render(unflat(R["gpr_tree"]["value"][a:b].tolist(),gid)) for a,b in zip(p,p[1:])]; ss=N["subsystem"].id.to_numpy()[E["reaction","belongs_to","subsystem"]["edge_index"][1]]; o+=["- reactions:"]
    for j,x in enumerate(r.itertuples(index=False)):
        o+=["  - !!omap","    - id: "+x.id,"    - name: "+x.name,"    - metabolites: !!omap"]+["      - %s: %s"%(k,float(v)) for _,k,v in sorted(st[j])]+["    - lower_bound: %s"%x.lb,"    - upper_bound: %s"%x.ub]+(["    - gene_reaction_rule: "+rules[x.gpr_id]] if x.gpr_id>=0 else [])+(["    - objective_coefficient: %s"%x.objective] if x.objective else [])+["    - subsystem:","      - "+ss[j]]; e=q["value"][q["ptr"][j]:q["ptr"][j+1]]
        o+=(["    - annotation: !!omap","      - ec-code:"]+["        - "+y for y in e] if len(e) else [])+([] if na(x.references) else ["    - references: "+x.references])+["    - rxnFrom: "+x.rxnFrom,"    - confidence_score: %s"%float(x.confidence_score)]+([] if na(x.notes) else ["    - notes: "+x.notes])
    return o+["- genes:"]+[l for a,b in zip(gid,N["gene"].name) for l in("  - !!omap","    - id: "+a,"    - name: "+b)]+["- compartments: !!omap"]+["  - %s: %s"%x for x in zip(N["compartment"].id,N["compartment"].name)]
def unquote(l): q=re.match(r"^(\s*- (?:[A-Za-z_-]+: )?)([\"'])(.*)\2$",l); return l if not q else q[1]+(json.loads('"'+q[3]+'"') if q[2]=='"' else q[3].replace("''","'"))
def least(s): return {a for a in s if not any(b<a for b in s)}
def expand(n):
    "gene sets of a rule read by the parser of Python: independent of parse() and groups()"
    if isinstance(n,ast.Name): return {frozenset([n.id])}
    P=[expand(v) for v in n.values]; o=P[0]
    if isinstance(n.op,ast.Or): return set().union(*P)
    for p in P[1:]: o={a|b for a in o for b in p}
    return o
def lossless(g,D,draws=2000):
    "regenerates every source from the tables: {check: (cells, lines or bytes compared, differences)}"
    N,E,R=g["nodes"],g["edges"],g["ragged"]; r=N["reaction"]; o={}; raw=D[M+"Human-GEM.yml"].decode(); src=[unquote(l) for l in raw.rstrip("\n").split("\n")]; new=yaml_lines(g); o["YAML lines"]=(len(src),sum(a!=b for a,b in zip(src,new))+abs(len(src)-len(new)))
    for t,p in((N["metabolite"],"metabolites"),(r.assign(spontaneous=np.where(r.spontaneous,"1","0")),"reactions"),(N["gene"],"genes")):
        b=D[M+p+".tsv"]; h=b[:b.index(b"\n")].decode().split("\t"); X=t.sort_values("annotation_row")[["id"]+h[1:]].fillna(""); o[p+".tsv bytes"]=(len(b),int("\n".join(["\t".join(h)]+["\t".join(q) for q in X.itertuples(index=False,name=None)]+[""]).encode()!=b))
    dg=r.assign(dGm_kJ_per_mol=r.dGm.map("{:.1f}".format),sd_kJ_per_mol=r.dGm_sd.map("{:.1f}".format),compartments=r.dG_compartments,type=r.dG_type,stoichiometry_hash=r.dG_hash)
    for p,(t,pre) in {TH+"reactionDeltaG.tsv":(dg,""),Q+"qc_structure_consistency.csv":(N["metabolite"],"qc_structure_"),Q+"gene-essential.csv":(N["gene"],"essential_"),**{p:(r,x) for p,x in RQC.items()}}.items():
        X=table(D[p],p); c=list(X.columns[1:]); Y=t.set_index("id").loc[X.iloc[:,0],[pre+a for a in c]]; o[p.split("/")[-1]]=(X[c].size,int((Y.to_numpy()!=X[c].to_numpy()).sum()))
    # GPR: exact comparison of the minimal gene sets (unique for a rule without NOT), then truth values over random knock-outs plus every combination up to 11 genes
    rng=np.random.default_rng(0); gid=N["gene"].id.to_list(); cat=collections.defaultdict(list); mem=collections.defaultdict(list); [cat[j].append(i) for i,j in E["enzyme","catalyses","reaction"]["edge_index"].T.tolist()]; [mem[i].append(gid[x]) for x,i in E["gene","part_of","enzyme"]["edge_index"].T.tolist()]; txt={}; cur=None; seen=set(); n=a=b=x1=x2=0; gp=R["gpr_tree"]
    for i,t in re.findall(r"^    - id: (MAR\d+)$|^    - gene_reaction_rule: (.*)$",raw,re.M): cur=i or cur; txt.update({cur:t.strip("\"'")} if t else {})
    for j,(i,k) in enumerate(zip(r.id,r.gpr_id)):
        if i not in txt or (txt[i],*cat[j]) in seen: assert (i in txt)==(k>=0); continue
        t=txt[i]; seen.add((t,*cat[j])); A=least(expand(ast.parse(t,mode="eval").body)); x1+=len(A); x2+=len(A^least({frozenset(mem[c]) for c in cat[j]})); L=sorted(set(re.findall(r"ENSG\d+",t))); X=rng.random((draws,len(L)))<rng.random((draws,1)); X=np.r_[X,(np.arange(2**len(L))[:,None]>>np.arange(len(L))&1).astype(bool)] if len(L)<12 else X; env=dict(zip(L,X.T))
        truth=eval(re.sub(r"\bor\b","|",re.sub(r"\band\b","&",t)),{"__builtins__":{}},env); f=lambda x:env[x] if isinstance(x,str) else (np.logical_and if x[0]=="and" else np.logical_or).reduce([f(y) for y in x[1:]]); n+=len(X)
        a+=int((truth!=np.logical_or.reduce([np.logical_and.reduce([env.get(y,0*truth) for y in mem[c]]) for c in cat[j]])).sum()); b+=int((truth!=f(unflat(gp["value"][gp["ptr"][k]:gp["ptr"][k+1]].tolist(),gid))).sum())
    o["GPR minimal gene sets (exact)"]=(x1,x2); o["GPR truth values, enzyme nodes"]=(n,a); o["GPR truth values, tree"]=(n,b); o["distinct rules tested"]=(len(seen),0); return o
STATUS=["usable","closed in the release","closed by the refinement","closed by the liver setting","closed by gene expression","blocked by mass balance"]
def liver(g,h,runs):
    "layer of the refined model h. runs[c]: liver=(l,u) of liver_bounds(h,c,cap=1000), rows=h.rows, genes=(l,u) of liver_genes, final=(l,u) of person22, loops=mask of loopset. The four totals become node type total, not false metabolites"
    m0,n0=matrix(g).shape; X=h.S.tocoo(); n=h.S.shape[1]; new=(X.row<m0)&(X.col>=n0); own=(X.row>=m0)&(X.col>=n0); tot=(X.row>=m0)&(X.col<n0); log=[(h.ix[a],"all","refinement",*o,*q,w) for a,w,o,q in h.log]; status={}; lay={}
    rl=np.r_[g["nodes"]["reaction"].lb,np.zeros(n-n0)]; ru=np.r_[g["nodes"]["reaction"].ub,np.full(n-n0,1000.0)]
    for c,q in runs.items():
        why={a:w for a,_,_,_,w in q["rows"]}; st=np.where((rl==0)&(ru==0),1,0); old=(h.lb,h.ub); st[(st==0)&(old[0]==0)&(old[1]==0)]=2
        for k,(name,new_) in enumerate((("liver setting",q["liver"]),("gene expression",q["genes"]),("balance or measurement",q["final"]))):
            for j in np.flatnonzero((old[0]!=new_[0])|(old[1]!=new_[1])):
                r=str(h.rx[j]); z=new_[0][j]==new_[1][j]==0; log.append((j,c,name,old[0][j],old[1][j],new_[0][j],new_[1][j],why.get(r,"exchange not listed for the fasted liver") if k==0 else "gene rule false below 1 nTPM in liver" if k==1 else "forced to zero by the balances" if z else "window around the reconciled measurement")); st[j]=3+k if z and st[j]==0 else st[j]
            old=new_
        status[c]=st.astype("i1"); lay[c]=dict(lb=q["final"][0],ub=q["final"][1],status=status[c],loop_capable=q["loops"])
    return dict(reaction=pd.DataFrame(dict(id=h.rx[n0:],name=h.nm[n0:],lb=h.lb[n0:],ub=h.ub[n0:],kind=["total" if j in set(X.col[own]) else "reaction" for j in range(n0,n)])),lb_refined=h.lb,ub_refined=h.ub,new_edges=dict(metabolite=X.row[new],reaction=X.col[new],coefficient=X.data[new]),
        total=pd.DataFrame(dict(name=h.mn[m0:],reaction=X.col[own][np.argsort(X.row[own])])),counted_in=dict(edge_index=ei(X.col[tot],X.row[tot]-m0),coefficient=X.data[tot]),conditions=lay,bound_change=pd.DataFrame(log,columns="reaction condition stage lb_old ub_old lb_new ub_new reason".split()))
def rebuild(g,L,c):
    "S and bounds of the refined model from the graph alone: release, then the change table in order"
    m0,n0=matrix(g).shape; k=len(L["total"]); n=n0+len(L["reaction"]); e,t=L["new_edges"],L["counted_in"]; S=matrix(g,(m0+k,n))+sp.csc_matrix((np.r_[e["coefficient"],t["coefficient"],-np.ones(k)],(np.r_[e["metabolite"],t["edge_index"][1]+m0,m0+np.arange(k)],np.r_[e["reaction"],t["edge_index"][0],L["total"].reaction])),(m0+k,n))
    r=g["nodes"]["reaction"]; l,u=np.r_[r.lb,L["reaction"].lb],np.r_[r.ub,L["reaction"].ub]
    for x in L["bound_change"].itertuples():
        if x.condition in("all",c): assert (l[x.reaction],u[x.reaction])==(x.lb_old,x.ub_old); l[x.reaction],u[x.reaction]=x.lb_new,x.ub_new
    return S,l,u
def history(D2):
    "the curation tables {path: bytes} as one long table (file, row, entity, field, before, after, group, note, ...)"
    L=[]
    for p,b in D2.items():
        X=table(b).rename(columns={"id":"entity","reaction":"entity","column":"field","value":"after","# met name in the model":"entity","synonym":"after"}); X.insert(0,"row",range(len(X))); X.insert(0,"file",p.split("/")[-1])
        if "field" not in X: X["field"]="gene_reaction_rule" if "GPR" in p else "name_synonym"
        L.append(X)
    return pd.concat(L,ignore_index=True)
def to_pyg(g):
    "numeric and boolean columns become x_<name>; a column with gaps also gets x_<name>_mask (True = known); text stays in Parquet"
    import torch; from torch_geometric.data import HeteroData; H=HeteroData()
    for k,T in g["nodes"].items():
        H[k].num_nodes=len(T)
        for c in T.columns:
            v=T[c].to_numpy()
            if v.dtype.kind not in "biuf": continue
            if v.dtype.kind=="f" and np.isnan(v).any(): H[k]["x_"+c+"_mask"]=torch.from_numpy(~np.isnan(v)); v=np.nan_to_num(v)
            H[k]["x_"+c]=torch.from_numpy(np.array(v))
    for k,e in g["edges"].items():
        for a,v in e.items(): H[k][a]=torch.from_numpy(np.array(v))
    for a,k in(("metabolite_elements","metabolite"),("compound_elements","compound"),("reaction_compartments","reaction"),("reaction_element_residual","reaction")): H[k]["x_"+a.split("_",1)[1]]=torch.from_numpy(np.array(g["ragged"][a]["value"]))
    return H
# D=fetch(); g=core(D); assert not sum(v[1] for v in lossless(g,D).values())
