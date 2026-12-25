import io,re,gzip,html,json,lzma,time,csv,collections as C,urllib.request as u,urllib.parse as q,xml.etree.ElementTree as E
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
SHA="142eb12c093b8c713967de3b3699e7a6d9196f13"
GEM="https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/"+SHA+"/model/"
CHEBI="https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/"
UPRDF="https://ftp.uniprot.org/pub/databases/uniprot/current_release/rdf/"
RHEA="https://sparql.rhea-db.org/sparql"; MNX="https://rdf.metanetx.org/sparql"
PFX="PREFIX rh:<http://rdf.rhea-db.org/> PREFIX rdfs:<http://www.w3.org/2000/01/rdf-schema#> PREFIX mnx:<https://rdf.metanetx.org/schema/> PREFIX c:<https://rdf.metanetx.org/chem/> PREFIX rr:<https://rdf.metanetx.org/reac/> "
def get(url,data=None,tries=7,t=180,**h):
    for k in range(tries):
        try:
            r=u.urlopen(u.Request(url,data=data,headers=dict({"User-Agent":"research-script","Accept-Encoding":"gzip"},**h)),timeout=t); b=r.read()
            return gzip.decompress(b) if r.headers.get("Content-Encoding")=="gzip" else b
        except Exception as e: err=e; time.sleep(4+4*k)
    raise err
def sparql(E_,x): return [{k:v["value"] for k,v in b.items()} for b in json.loads(get(E_,q.urlencode({"query":PFX+x}).encode(),Accept="application/sparql-results+json"))["results"]["bindings"]]
def batch(E_,x,vals,n=150):
    v=sorted(vals); B=[v[i:i+n] for i in range(0,len(v),n)]
    with ThreadPoolExecutor(3) as p: return [r for o in p.map(lambda b:sparql(E_,x.replace("@@"," ".join(b))),B) for r in o]
split=lambda s:[x.strip() for x in s.split(";") if x.strip()] if isinstance(s,str) else []
clean=lambda s:re.sub(r"\s+"," ",re.sub(r"<[^>]+>","",html.unescape(s or ""))).strip()
def tsv(url):
    b=get(url); return pd.read_csv(io.BytesIO(gzip.decompress(b) if url.endswith(".gz") else b),sep="\t",dtype=str,quoting=csv.QUOTE_NONE if "chebi" in url else 0,keep_default_na=True)
def heavy(f):
    # non-hydrogen elements; None for empty, polymer or R-group formulas, which cannot be compared
    if not isinstance(f,str) or not f or re.search(r"[^A-Za-z0-9.]|R(?![a-z])|X(?![a-z])",f) : return None
    d=C.Counter()
    for a,n in re.findall(r"([A-Z][a-z]?)(\d*)",f): d[a]+=int(n or 1)
    d.pop("H",None); return tuple(sorted(d.items()))
def compounds(ids):
    m=tsv(GEM+"metabolites.tsv"); c=m.drop_duplicates("metsNoComp").reset_index(drop=True)
    y=get(GEM+"Human-GEM.yml").decode(); y=y[y.index("- metabolites:"):y.index("- reactions:")]
    F={}
    for b in y.split("- !!omap")[1:]:
        k={a:v.strip().strip('"') for a,v in re.findall(r"- (id|name|formula|charge): (.*)",b)}
        F[k["id"]]=(k.get("name",""),k.get("formula"),int(float(k.get("charge") or 0)))
    nm,fo,ch=zip(*[F.get(x,("",None,0)) for x in c.mets]); hv=[heavy(f) for f in fo]
    cp=tsv(CHEBI+"compounds.tsv.gz"); sec=tsv(CHEBI+"secondary_ids.tsv.gz"); rel=tsv(CHEBI+"relation.tsv.gz"); cd=tsv(CHEBI+"chemical_data.tsv.gz"); ac=tsv(CHEBI+"database_accession.tsv.gz")
    cp["definition"]=cp.definition.fillna("").str.strip().str.strip('"')
    P={r.id:(clean(r.name_),r.definition,r.stars,r.status_id) for r in cp.rename(columns={"name":"name_"}).itertuples()}
    S=dict(zip(sec.secondary_id,sec.compound_id)); FC={i:(heavy(f),int(float(z)) if isinstance(z,str) else None) for i,f,z in zip(cd.compound_id,cd.formula,cd.charge)}
    R={k:C.defaultdict(list) for k in "4567"}
    for t,a,b in zip(rel.relation_type_id,rel.init_id,rel.final_id):
        if t in R: R[t][a].append(b)
    for x in {z for s in c.metChEBIID for z in split(s)}:
        i=x.replace("CHEBI:",""); ids.append(("chebi",x,"current" if i in P else "secondary" if i in S else "missing","CHEBI:"+S[i] if i in S and i not in P else ""))
    mx=sorted({z for s in c.metMetaNetXID for z in split(s)}); rep=C.defaultdict(set); ok=set()
    for r in batch(MNX,"SELECT ?s ?n ?r WHERE { VALUES ?s { @@ } OPTIONAL {?s rdfs:comment ?n} OPTIONAL {?s mnx:chemReplacedBy ?r} }",["c:"+x for x in mx]):
        s=r["s"].split("/")[-1]
        if "r" in r: rep[s].add(r["r"].split("/")[-1])
        elif "n" in r: ok.add(s)
    ids+=[("metanetx.chemical",x,"replaced" if x in rep else "current" if x in ok else "missing",";".join(sorted(rep.get(x,())))) for x in mx]
    key=C.defaultdict(set)
    for col,p in (("metBiGGID","bigg.metabolite:"),("metKEGGID","kegg.compound:"),("metHMDBID","hmdb:"),("metLipidMapsID","lipidmaps:"),("metRecon3DID","vmhmetabolite:")):
        for i,s in enumerate(c[col]):
            for x in split(s):
                if re.fullmatch(r"[\w\-.]+",x): key["<https://identifiers.org/"+p+x+">"].add(i)
    X=C.defaultdict(lambda:C.defaultdict(set))
    for r in batch(MNX,"SELECT ?x ?s WHERE { VALUES ?x { @@ } ?s mnx:chemXref ?x }",key,200):
        for i in key["<"+r["x"]+">"]: X[i][r["x"].split("/")[-1].split(":")[0]].add(r["s"].split("/")[-1])
    own=[{z for x in split(s) for z in (rep.get(x) or {x})} for s in c.metMetaNetXID]
    need=set().union(*own,*[v for d in X.values() for v in d.values()]); Q=C.defaultdict(lambda:[None,None,set()])
    for r in batch(MNX,"SELECT ?s ?f ?z WHERE { VALUES ?s { @@ } OPTIONAL {?s mnx:formula ?f} OPTIONAL {?s mnx:charge ?z} }",["c:"+x for x in need]):
        e=Q[r["s"].split("/")[-1]]; e[0]=heavy(r.get("f")); e[1]=int(float(r["z"])) if "z" in r else None
    for r in batch(MNX,"SELECT ?s ?x WHERE { VALUES ?s { @@ } ?s mnx:chemXref ?x . FILTER(STRSTARTS(STR(?x),'https://identifiers.org/CHEBI:')) }",["c:"+x for x in need]):
        i=r["x"].split(":")[-1]; Q[r["s"].split("/")[-1]][2].add(S.get(i,i))
    D=C.defaultdict(set); a2=ac[ac.type=="MANUAL_X_REF"]
    for i,n in zip(a2.compound_id,a2.accession_number): D[n].add(i)
    out=[]; stat=C.Counter()
    for i in range(len(c)):
        h=hv[i]; mnx=own[i]; mo="release" if mnx else ""
        if not mnx and h:
            for k in ("bigg.metabolite","kegg.compound","hmdb","lipidmaps","vmhmetabolite"):
                v={z for z in X[i][k] if Q[z][0]==h}; w={z for z in v if Q[z][1]==ch[i]} or v
                if len(w)==1: mnx=w; mo="via "+k; break
        if own[i] and h:
            for z in own[i]:
                if Q[z][0]: stat["release MNX same heavy formula" if Q[z][0]==h else "release MNX different formula"]+=1; break
        l=[S.get(x[6:],x[6:]) for x in split(c.metChEBIID[i])]; l=[x for x in l if x in P]; co="release" if l else ""
        if l and h and FC.get(l[0],(None,))[0]: stat["release ChEBI same heavy formula" if FC[l[0]][0]==h else "release ChEBI different formula"]+=1; stat["release ChEBI same charge"]+=FC[l[0]][1]==ch[i]; stat["release ChEBI charge compared"]+=1
        if not l and h:
            for k,v in (("metanetx",set().union(*[Q[z][2] for z in mnx]) if mnx else set()),("kegg",{z for x in split(c.metKEGGID[i]) for z in D[x]}),("hmdb",{z for x in split(c.metHMDBID[i]) for z in D[x]}),("lipidmaps",{z for x in split(c.metLipidMapsID[i]) for z in D[x]})):
                v={x for x in v if x in P and FC.get(x,(None,))[0]==h}; w={x for x in v if FC[x][1]==ch[i]} or v
                w=sorted(w,key=lambda x:(-int(P[x][2] or 0),int(x)))
                if w: l=w[:1]; co="via "+k+("" if len(w)==1 else ", best of %d"%len(w)); break
        near=[j for x in l for t in "67" for j in R[t][x] if j in P]
        de=next(((clean(P[x][1]),"itself") for x in l if P[x][1]),None) or next(((clean(P[x][1]),"conjugate acid or base "+"CHEBI:"+x) for x in near if P[x][1]),("",""))
        ro=sorted({P[r][0] for x in l for r in R["4"][x] if r in P}); rf="itself" if ro else ""
        if not ro: ro=sorted({P[r][0] for x in near for r in R["4"][x] if r in P}); rf="conjugate acid or base" if ro else ""
        pa=sorted({P[r][0] for x in l for r in R["5"][x] if r in P})
        out.append((c.metsNoComp[i],nm[i],";".join("CHEBI:"+x for x in l),co,P[l[0]][0] if l else "",P[l[0]][2] if l else "",de[0],de[1],"; ".join(ro),rf,"; ".join(pa),";".join(sorted(mnx)),mo))
    t=pd.DataFrame(out,columns="metsNoComp name chebi chebi_from chebi_name chebi_stars definition definition_from roles roles_from chebi_parents metanetx metanetx_from".split()); t.attrs["checks"]=dict(stat); return t
def reactions(ids):
    r=tsv(GEM+"reactions.tsv"); y=get(GEM+"Human-GEM.yml").decode(); y=y[y.index("- reactions:"):y.index("- genes:")]; ec={}; note={}
    for b in y.split("- !!omap")[1:]:
        i=re.search(r"- id: \"?(MAR\d+)",b)
        if i:
            k=re.search(r"ec-code\"?:(.*?)(?=\n {4}- |\n {6,}- [a-z]|\Z)",b,re.S); ec[i[1]]=sorted(set(re.findall(r"\d+\.[\d-]+\.[\d-]+\.[nM]?[\d-]+",k[1]))) if k else []
            k=re.search(r"- notes: (.*)",b); note[i[1]]=k[1].strip('" ') if k else ""
    Z={}
    for b in lzma.decompress(get(UPRDF+"enzyme.rdf.xz")).decode().split("<rdf:Description rdf:about=\"")[1:]:
        i=b[:b.index('"')]
        if re.fullmatch(r"\d+\.[\d-]+\.[\d-]+\.n?[\d-]+",i): Z[i]=(clean((re.search(r"prefLabel>(.*?)</",b) or [0,""])[1]),clean((re.search(r"<rdfs:comment>(.*?)</",b,re.S) or [0,""])[1]),re.findall(r"replacedBy rdf:resource=\"([^\"]+)",b),bool(re.search(r"<obsolete[^>]*>true",b)))
    for x in sorted({z for v in ec.values() for z in v}): ids.append(("ec",x,"missing" if x not in Z else "obsolete" if Z[x][3] else "current",";".join(Z[x][2]) if x in Z else ""))
    al={z for k in ("rxnRheaID","rxnRheaMasterID") for s in r[k] for z in split(s)}; H={}
    for x in batch(RHEA,"SELECT ?r ?s ?l WHERE { VALUES ?r { @@ } ?r rh:status ?s ; rdfs:label ?l }",["rh:"+x[5:] for x in al]): H["RHEA:"+x["r"].split("/")[-1]]=(x["s"].split("/")[-1],x["l"])
    ids+=[("rhea",x,{"Approved":"current","Preliminary":"preliminary","Obsolete":"obsolete"}.get(H.get(x,("missing",))[0],"missing"),"") for x in sorted(al)]
    rs=sorted({z.split(".")[0] for z in r.rxnREACTOMEID.dropna()}); W={}
    for i in range(0,len(rs),20):
        for x in json.loads(get("https://reactome.org/ContentService/data/query/ids",",".join(rs[i:i+20]).encode(),**{"Content-Type":"text/plain","Accept":"application/json"})): W[x["stId"]]=(x["displayName"],clean(" ".join(s.get("text","") for s in x.get("summation",[]) if isinstance(s,dict))))
    ids+=[("reactome",x,"current" if x in W else "missing","") for x in rs]
    mr=sorted({z for s in r.rxnMetaNetXID for z in split(s)}); ok=set(); rep=C.defaultdict(set)
    for x in batch(MNX,"SELECT ?s ?a ?r WHERE { VALUES ?s { @@ } ?s a mnx:REAC . OPTIONAL {?s mnx:reacInMNXref ?a} OPTIONAL {?s mnx:reacReplacedBy ?r} }",["rr:"+x for x in mr]):
        s=x["s"].split("/")[-1]; ok.add(s)
        if "r" in x: rep[s].add(x["r"].split("/")[-1])
    ids+=[("metanetx.reaction",x,"replaced" if x in rep else "current" if x in ok else "missing",";".join(sorted(rep.get(x,())))) for x in mr]
    o=[]
    for i,m,re_ in zip(r.rxns,r.rxnRheaMasterID,r.rxnREACTOMEID):
        e=[]
        for x in ec.get(i,[]): e+=(Z[x][2] if x in Z and Z[x][3] and Z[x][2] else [x])
        re_=re_.split(".")[0] if isinstance(re_,str) else ""; rh=[x for x in split(m) if x in H]
        o.append((i,";".join(e),"; ".join(Z[x][0] for x in e if x in Z and Z[x][0])," ".join(Z[x][1] for x in e if x in Z and Z[x][1]),";".join(rh),"; ".join(H[x][1] for x in rh),re_ if re_ in W else "",*(W.get(re_,("",""))),note.get(i,"")))
    return pd.DataFrame(o,columns="rxns ec enzyme_name enzyme_comment rhea rhea_equation reactome reactome_name reactome_summation release_note".split())
def genes(ids):
    g=tsv(GEM+"genes.tsv"); en={z:i for i,s in zip(g.genes,g.geneEntrezID) for z in split(s)}; up=C.defaultdict(set)
    for i,s in zip(g.genes,g.geneUniProtID):
        for z in split(s): up[z].add(i)
    sy=dict(zip(g.geneSymbols,g.genes)); S={}
    for l in io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(get("https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_summary.gz"))),encoding="utf8"):
        if l.startswith("9606\t"):
            p=l.rstrip("\n").split("\t")
            if p[1] in en: S.setdefault(en[p[1]],(p[2],p[3]))
    t=pd.DataFrame([(i,s,n,*S.get(i,("",""))) for i,s,n in zip(g.genes,g.geneSymbols,g.geneNames)],columns="genes symbol name summary_source summary".split()); t["summary_public"]=t.summary_source.isin(["RefSeq","Alliance of Genome Resources"])
    G={}
    for b in lzma.decompress(get(UPRDF+"go.owl.xz")).decode().split("<rdf:Description ")[1:]:
        i=re.search(r"obo/GO_(\d+)\"",b[:90]); n=re.search(r"<rdfs:label>(.*?)</",b)
        if i and n: G["GO:"+i[1]]=(clean(n[1]),clean((re.search(r"IAO_0000115>(.*?)</",b,re.S) or [0,""])[1]))
    A=set()
    for l in gzip.decompress(get("https://current.geneontology.org/annotations/goa_human.gaf.gz")).decode().split("\n"):
        p=l.split("\t")
        if len(p)>8 and p[0]=="UniProtKB" and p[1] in up and "NOT" not in p[3]:
            for i in up[p[1]]: A.add((i,p[1],p[4],p[8],p[6]))
    go=pd.DataFrame(sorted(A),columns="genes uniprot go aspect evidence".split()); go["experimental"]=go.evidence.isin("EXP IDA IPI IMP IGI IEP HTP HDA HMP HGI HEP".split())
    go=go.sort_values("experimental",ascending=False).drop_duplicates(["genes","go"]).sort_index()
    gt=pd.DataFrame([(k,*G.get(k,("",""))) for k in sorted(set(go.go))],columns=["go","go_name","go_definition"])
    dz={}; known=set(g.genes)
    for d in E.fromstring(get("https://www.orphadata.com/data/xml/en_product1.xml")).iter("Disorder"): dz[d.findtext("OrphaNumber") or d.findtext("OrphaCode")]=(clean(d.findtext("Name")),next((clean(x.findtext("Contents")) for x in d.iter("TextSection") if x.findtext("TextSectionType/Name")=="Definition"),""))
    o=[]
    for d in E.fromstring(get("https://www.orphadata.com/data/xml/en_product6.xml")).iter("Disorder"):
        k=d.findtext("OrphaNumber") or d.findtext("OrphaCode"); name=clean(d.findtext("Name"))
        for a in d.iter("DisorderGeneAssociation"):
            z=a.find("Gene")
            if z is None: continue
            es=[x.findtext("Reference") for x in z.iter("GeneExternalReferenceSourceAssociation") if x.findtext("ExternalReferenceSource/Source")=="Ensembl"]
            i=next((x for x in es if x in known),None) or sy.get(z.findtext("Smb"))
            if i: o.append((i,"ORPHA:"+str(k),name,clean(a.findtext("Type/Name")),clean(a.findtext("Status/Name")),dz.get(k,("",""))[1],"Orphadata"))
    for x in csv.reader(io.StringIO(get("https://search.clinicalgenome.org/kb/gene-validity/download").decode())):
        if len(x)>6 and x[1].startswith("HGNC:") and x[0] in sy: o.append((sy[x[0]],x[3],x[2],"gene-disease validity, inheritance "+x[4],x[6],"","ClinGen"))
    return t,go,gt,pd.DataFrame(o,columns="genes disease disease_name relation status disease_definition source".split())
def describe(parts=("compound","reaction","gene")):
    """Tables of text by identifier. Nothing is written; missing text stays an empty string."""
    ids=[]; T={}
    if "compound" in parts: T["compound_text"]=compounds(ids)
    if "reaction" in parts: T["reaction_text"]=reactions(ids)
    if "gene" in parts: T["gene_text"],T["gene_go"],T["go_term"],T["gene_disease"]=genes(ids)
    T["identifier_status"]=pd.DataFrame(ids,columns="namespace id status replacement".split()); return T

# Draft data card (text only; fill the <...> places when the bundle exists)
CARD='''---
language: [en]
license: cc-by-4.0
pretty_name: Human-GEM fasting-liver flux graph, healthy and phenylketonuria
tags: [biology, chemistry, metabolism, graph, pytorch-geometric, phenylketonuria]
task_categories: [graph-ml]
size_categories: [10K<n<100K]
source_datasets: [extended]
---
# Human-GEM fasting-liver flux graph
**What it is.** Human-GEM 2.2.0 as one heterogeneous graph (metabolite, compound, reaction, gene, protein, enzyme, compartment, subsystem) with sampled steady-state fluxes of a fasting liver, healthy and with PAH deficiency.
**Files.** <tensor file: numbers and masks>; <Parquet tables: text and identifiers>; <flux arrays: reactions x draws, float32>; <run table>; <data dictionary>; <checksums>.
**How it was made.** Model refinement, flux sampling and annotation are described in <document>. Every attribute lists unit, source, licence and a mask for missing values.
**Intended use.** Research on graph learning for metabolism.
**Not for.** Diagnosis, treatment or dietary advice. Fluxes are model predictions, not measurements; virtual people are simulated.
**Known limits.** 1,404 of 4,096 compounds have no ChEBI entry; 4,485 of 12,677 reactions have no text; ChEBI ids may describe another protonation state, so use the charge and formula of Human-GEM.
**Personal data.** None.
**Licence.** CC BY 4.0 for this compilation; third-party parts keep the terms listed in LICENSES. KEGG, HMDB, BiGG, VMH, TCDB and OMIM appear only as identifiers.
**Credit.** Human-GEM; ChEBI 258 (http://www.ebi.ac.uk/chebi); Rhea; ENZYME; UniProt; Gene Ontology; Reactome; MetaNetX; Orphadata (Orphanet, INSERM); ClinGen (accessed 2026-12-25); NCBI Gene; AlphaFold DB; PDB; Human Protein Atlas; eQuilibrator.
**Croissant 1.1.** @type schema.org/Dataset; dct:conformsTo http://mlcommons.org/croissant/1.1; name; description; license; url <...>; creator <...>; datePublished <...>; version <...>; citeAs <...>; distribution: one FileObject per file with sha256.
'''
