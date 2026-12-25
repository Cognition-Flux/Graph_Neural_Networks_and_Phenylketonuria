"""Results graph: assemble, write, read, check. Pieces: g=core(D), L=liver(g,h,runs), (c,r)=compounds(), (C,XC,O,U)=thermo(), prot=proteins(), text=describe(), runs.
least() and expand() come from the core part."""
import ast,collections,copy,hashlib,json,re,struct
import numpy as np,pandas as pd,torch
from torch_geometric.data import Data,HeteroData
from graph_core import least,expand
SUB="metabolite/substrate_of/reaction"; PRO="reaction/produces/metabolite"; CON="reaction/enters/constraint"; COMP=list("cegilmnrx"); EI="edge_index"; RX="node/reaction/"; CP="node/compound/"; RC="ragged/compound/"; RP="ragged/protein/"
ST={"F64":"<f8","F32":"<f4","F16":"<f2","I64":"<i8","I32":"<i4","I16":"<i2","I8":"|i1","U8":"|u1","BOOL":"|b1"}; TS={np.dtype(v):k for k,v in ST.items()}
EXACT={"stoich","lb","ub","lb_refined","ub_refined","lb_run","ub_run","elements","n_heavy_formula","mw_formula"}     # float64; psyllium has 18,309,420 heavy atoms
def st_save(path,T,meta=None):
    "safetensors layout: header length, JSON header, packed arrays (widest type first keeps them aligned)"
    T={k:np.ascontiguousarray(v) for k,v in T.items()}; H={"__metadata__":{k:str(v) for k,v in (meta or {}).items()}}; off=0; order=sorted(T,key=lambda k:(-T[k].dtype.itemsize,k))
    for k in order: H[k]={"dtype":TS[T[k].dtype],"shape":list(T[k].shape),"data_offsets":[off,off+T[k].nbytes]}; off+=T[k].nbytes
    j=json.dumps(H).encode(); j+=b" "*(-len(j)%8)
    with open(path,"wb") as f: f.write(struct.pack("<Q",len(j))+j); [f.write(memoryview(T[k].reshape(-1).view(np.uint8))) for k in order]
def st_load(path):
    "memory-mapped arrays by name, and the metadata; nothing is executed"
    with open(path,"rb") as f: n,=struct.unpack("<Q",f.read(8)); H=json.loads(f.read(n))
    meta=H.pop("__metadata__",{}); raw=np.memmap(path,np.uint8,"r"); g=lambda a,b:np.asarray(raw[8+n+a:8+n+b])
    return {k:g(*v["data_offsets"]).view(ST[v["dtype"]]).reshape(v["shape"]) for k,v in H.items()},meta
class Bundle:
    "num: arrays; tab: text tables (row i = node i). Join only through where(): every source table is in another order than the model"
    def __init__(s): s.num,s.tab,s.ids,s.vocab,s.runs={}, {}, {}, {}, []
    def nodes(s,t,ids):
        s.ids[t]=[str(x) for x in ids]; assert len(set(s.ids[t]))==len(s.ids[t]),"repeated id in "+t; s.num["num_nodes/"+t]=np.array([len(s.ids[t])]); s.tab[t]=pd.DataFrame({"id":s.ids[t]})
    def where(s,t,key):
        "row of every node in a foreign table, -1 when absent; fails on repeated or unknown ids"
        k=pd.Index([str(x) for x in key]); lost=set(k)-set(s.ids[t]); assert k.is_unique and not lost,(t,"repeated or unknown ids",sorted(lost)[:3]); return k.get_indexer(pd.Index(s.ids[t]))
    def put(s,name,a,known=None):
        "numeric attribute. Unknown = NaN on disk (never 0) plus <name>_mask, True = known; whole numbers with gaps become floats, bytes stay bytes"
        b=name.split("/")[-1]; assert name not in s.num,"two definitions of "+name; assert not re.search("index|batch|ptr|face|adj",b),"PyG shifts such names when it batches: "+b
        a=np.asarray(a); k=np.ones(len(a),bool) if known is None else np.asarray(known,bool); f=np.broadcast_to(k.reshape((-1,)+(1,)*(a.ndim-1)),a.shape)
        if a.dtype.kind=="f": f=f&~np.isnan(a); assert np.isfinite(a[f]).all(),"infinite value in "+name
        a=a.astype("f8" if b in EXACT else "f4") if a.dtype==np.float64 or a.dtype.kind!="f" and a.dtype!=np.uint8 and (b in EXACT or not f.all()) else a.copy()
        if not f.all(): a[~f]=np.nan if a.dtype.kind=="f" else 0; q=f.reshape(len(a),-1); s.num[name+"_mask"]=q[:,0].copy() if (q==q[:,:1]).all() else f.copy()
        s.num[name]=a
    def frame(s,t,T,key="id",names={},drop=(),known={},only=None,table=()):
        "joins a table by identifier: numbers and flags to num, text to the Parquet table, empty text as null"
        r=s.where(t,T[key]); ok=r>=0
        for c in (only or T.columns):
            if c==key or c in drop: continue
            v=T[c].to_numpy(); n=names.get(c,c); k=np.array([x is not None and x==x and not (isinstance(x,str) and x=="") for x in v]) if v.dtype==object else np.ones(len(v),bool); z=v[k]
            if v.dtype!=object or (len(z) and all(isinstance(x,(bool,int,float,np.number,np.bool_)) for x in z)):
                if v.dtype==object: v=np.array([x if q else 0 for x,q in zip(v,k)])
                k=(k&np.asarray(known.get(c,k),bool))[r]&ok; a=v[r]
                if n in table: s.text(t,n,[int(x) if q and x==x else None for x,q in zip(a,k)])
                else: s.put(f"node/{t}/{n}",a,k)
            else: s.text(t,n,[v[i] if i>=0 else None for i in r])
    def text(s,t,n,v):
        assert n not in s.tab[t] and f"node/{t}/{n}" not in s.num,"two definitions of "+t+"."+n
        v=[None if x is None or x!=x or (isinstance(x,str) and not x.strip()) else x for x in v]; s.tab[t][n]=pd.Series(v,dtype="Int64" if any(isinstance(x,int) for x in v) else object)
    def category(s,name,v):
        "label as a whole number for an embedding layer; 0 = unknown"
        o=[None]+sorted({x for x in v if isinstance(x,str) and x}); d={x:i for i,x in enumerate(o)}; s.vocab[name]=o; s.put(name,np.array([d.get(x,0) if isinstance(x,str) else 0 for x in v]))
    def edge(s,k,ei,**w): s.num[f"edge/{k}/{EI}"]=np.asarray(ei,np.int64); [s.put(f"edge/{k}/{n}",v) for n,v in w.items()]
def microspecies(eq,C):
    "charge, H, Mg, ddG/RT, is_major of every protonation state; eq = Eq(db,npz) of the thermodynamics part"
    M=[eq.ms(int(x["eq_id"])) if x.get("dGf0") is not None else np.zeros((0,5)) for x in C]; return np.r_[0,np.cumsum([len(x) for x in M])],np.concatenate(M).astype("f4")
def comments(E):
    "all UniProt comments, E = uniprot(accessions). Replaces disease_text, which was empty for every protein: the text sits under note"
    o=[]
    for a,e in E.items():
        for c in e.get("comments",[]):
            d=c.get("disease",{}); t=[d.get("diseaseId"),d.get("description")]+[x["value"] for y in (c,c.get("note",{})) if isinstance(y,dict) for x in y.get("texts",[])]; t=" ".join(x for x in t if x)
            if t: o.append((a,c["commentType"],t))
    return pd.DataFrame(o,columns=["protein","type","text"])
def assemble(g,L,comp,therm,ms,prot,text,runs,more=None):
    b=Bundle(); N,E,R=g["nodes"],g["edges"],g["ragged"]; n0=len(N["reaction"]); new=L["reaction"]; n=n0+len(new); old=np.arange(n)<n0; pad=lambda a:np.concatenate([a,np.zeros((n-n0,)+a.shape[1:],a.dtype)]); T=("annotation_row",)
    for t in ("metabolite","compound","gene","protein","enzyme","compartment","subsystem"): b.nodes(t,N[t].id)
    b.nodes("reaction",[*N["reaction"].id,*new.id]); b.nodes("constraint",["CON%d"%(i+1) for i in range(len(L["total"]))]); b.text("constraint","name",L["total"].name)
    # Human-GEM. Formula and structure get separate names; a generic formula without C says nothing about carbon
    q=N["compound"]; hf=q.has_formula.to_numpy(); hc=hf&~(q.is_generic&(q.n_carbon==0)).to_numpy(); x=N["reaction"]; mk=x.mass_known.to_numpy(bool); x=pd.concat([x.assign(is_added=False),new[["id","name","lb","ub"]].assign(is_added=True)],ignore_index=True)
    b.frame("metabolite",N["metabolite"],drop=("metsNoComp",),table=T); b.frame("compound",q,names=dict(n_heavy="n_heavy_formula",mw="mw_formula"),known=dict(n_carbon=hc,n_heavy=hf,is_generic=hf))
    b.frame("reaction",x,names=dict(dGm="dGm_release",dGm_sd="dGm_release_sd",dGm_usable="dGm_release_usable"),known=dict(confidence_score=x.confidence_score.to_numpy("f8")>0,gpr_id=x.gpr_id.to_numpy("f8")>=0,dGm_usable=x.dGm_sd.notna().to_numpy(),n_isozymes=old),drop=("dG_hash",),table=T)
    for t in ("gene","protein","enzyme","subsystem","compartment"): b.frame(t,N[t],table=T,drop=("pH",))
    m2c=E["metabolite","form_of","compound"][EI][1]; b.put(CP+"elements",R["compound_elements"]["value"],hf); b.put("node/metabolite/elements",R["metabolite_elements"]["value"],N["metabolite"].formula.notna()); b.put("node/metabolite/n_carbon",q.n_carbon.to_numpy()[m2c],hc[m2c]); b.vocab["elements"]=R["compound_elements"]["columns"]
    b.put(RX+"compartment_flags",pad(R["reaction_compartments"]["value"]),old); b.put(RX+"element_residual",pad(R["reaction_element_residual"]["value"]),pad(mk)); b.put(RX+"lb_refined",L["lb_refined"]); b.put(RX+"ub_refined",L["ub_refined"]); b.vocab["compartment_flags"]=COMP
    for k in ("type","sbo"): b.category(RX+k+"_code",b.tab["reaction"][k])
    # stoich is the signed entry of S on all three relations, so S v = 0 can be read from the edges alone
    a,p,w=E["metabolite","substrate_of","reaction"],E["reaction","produces","metabolite"],L["new_edges"]; M,J,V=w["metabolite"],w["reaction"],w["coefficient"]; s=V<0; f=~s; t=L["counted_in"]; k=len(L["total"])
    b.edge(SUB,np.c_[a[EI],[M[s],J[s]]],stoich=np.r_[-a["stoich"],V[s]],position=np.r_[a["position"],0*M[s]].astype("i2")); b.edge(PRO,np.c_[p[EI],[J[f],M[f]]],stoich=np.r_[p["stoich"],V[f]],position=np.r_[p["position"],0*M[f]].astype("i2"))
    b.edge(CON,np.c_[t[EI],[L["total"].reaction,np.arange(k)]],stoich=np.r_[t["coefficient"],-np.ones(k)]); [b.edge("/".join(e),v[EI]) for e,v in E.items() if "stoich" not in v]; up=b.num["edge/gene/encodes/protein/"+EI][1]; b.put("edge/gene/encodes/protein/shared_accession",np.bincount(up)[up]>1)
    z=R["reaction_pmid"]; b.num.update({"ragged/gpr/tree_ptr":R["gpr_tree"]["ptr"],"ragged/gpr/tree":R["gpr_tree"]["value"],"ragged/reaction/pmid_ptr":np.r_[z["ptr"],[z["ptr"][-1]]*(n-n0)],"ragged/reaction/pmid":z["value"]})
    # structures: c is in the order of metabolites.tsv, not of the model
    cut=lambda ptr,o:(np.r_[0,np.cumsum(np.diff(ptr)[o])],np.concatenate([np.arange(ptr[i],ptr[i+1]) for i in o]).astype(np.int64)); c,r=comp; o=b.where("compound",c.metsNoComp); has=(c.smiles!="").to_numpy(); g3=has&(c.geometry>0).to_numpy()
    b.frame("compound",c,"metsNoComp",only="geometry converged stereo_kept smiles inchikey structure_class structure_action structure_source mol_weight exact_mass n_carbon_structure n_heavy logp_neutral tpsa hbd hba rotatable rings aromatic_rings fsp3 stereo_centres stereo_undefined structure_charge".split(),names=dict(n_heavy="n_heavy_structure",mol_weight="mw_structure"),known=dict(geometry=has,converged=g3,stereo_kept=g3)); b.put(CP+"morgan",r["morgan"][o],has[o])
    for i,cols in dict(atom=dict(atom="feat",q="partial_charge",pos="pos"),bond=dict(bond_index="ends",bond="feat")).items():
        ptr,ix=cut(r[i+"_ptr"],o); b.num[RC+i+"_ptr"]=ptr; b.num.update({f"{RC}{i}_{v}":r[u][ix] for u,v in cols.items()})
    b.vocab["atom_feat"]="z formal_charge is_aromatic hybridisation chirality num_h is_cap".split(); b.vocab["bond_feat"]="order stereo is_conjugated in_ring".split()
    # thermodynamics: own, release, best of both
    C,XC,O,U,cond=therm; C,XC,O=map(pd.DataFrame,(C,XC,O)); has=C.dGf0.notna().to_numpy(); own=O.dGm.notna().to_numpy(); hx=XC.dGf_prime.notna().to_numpy()
    b.frame("compound",C,"compound",only=["eq_id","match","similarity","basis","dGf0","sd","unspanned","z_major_pH7"],names=dict(match="eq_match",similarity="eq_similarity",basis="thermo_basis",sd="dGf0_sd",unspanned="dGf0_unspanned"),known=dict(similarity=has),table=("eq_id",))
    pk=[list(x) if isinstance(x,(list,tuple)) and h else [] for x,h in zip(C.pka,has)]; b.num.update({RC+"pka_ptr":np.r_[0,np.cumsum([len(x) for x in pk])],RC+"pka":np.array([y for x in pk for y in x],"f4"),RC+"microspecies_ptr":ms[0],RC+"microspecies":ms[1],RC+"dGf_cov_factor":U.astype("f4")})
    b.frame("metabolite",XC,"metabolite",only=["dGf_prime","nH","nMg","z"],names=dict(nH="mean_bound_H",nMg="mean_bound_Mg",z="mean_charge"),known=dict(nH=hx,nMg=hx,z=hx))
    b.frame("reaction",O,"reaction",only="dG0 dG_proton dG_electric dGm sd log10_Keq ln_gamma dG_min dG_max basis skipped bound_couple proxy".split(),names=dict(dG0="dG0_prime",dG_proton="dG_proton_term",dG_electric="dG_electric_term",dGm="dGm_prime",sd="dG_sd",basis="dG_basis",skipped="dG_skip_reason",bound_couple="dG_flag_bound_cofactor",proxy="dG_flag_proxy"),known=dict(proxy=own))
    b.put(RX+"charge_moved",pad(np.array([[y.get(k,0.) for k in COMP] if isinstance(y,dict) else [np.nan]*9 for y in O.charge_moved])),old); v,w,su=(b.num[RX+k] for k in ("dGm_prime","dGm_release","dGm_release_sd")); u=su<100; mine=~np.isnan(v)
    b.put(RX+"dGm_best",np.where(mine,v,np.where(u,w,np.nan))); b.put(RX+"dGm_best_sd",np.where(mine,b.num[RX+"dG_sd"],np.where(u,su,np.nan))); b.category(RX+"dGm_best_source",np.where(mine,"own",np.where(u,"release",None))); b.put("node/compartment/conditions",np.array([cond[k] for k in COMP])); b.vocab["conditions"]=["pH","ionic strength M","potential mV"]
    # proteins: a deleted accession keeps its node, empty, with served = False
    P=prot; tab=P["tab"]; o=b.where("protein",tab.uniprot); b.frame("protein",tab,"uniprot",drop=("disease_text",)); b.put("node/protein/served",o>=0); ptr,ix=cut(np.r_[P["res_ptr"],P["res_ptr"][-1]],np.where(o<0,len(tab),o)); b.num[RP+"residue_ptr"]=ptr; b.num.update({RP+"residue_"+k:P["res_"+k][ix] for k in ("xyz","plddt","aa")}); b.vocab["residue_aa"]=P["aa_vocab"]
    if "emb" in P: b.put("node/protein/emb_prott5",P["emb"][o],(o>=0)&P["emb_mask"][o])
    o=b.where("gene",P["gene"].gene); b.put("node/gene/hpa_ntpm",P["hpa"][o]); b.vocab["hpa_ntpm"]=P["hpa_tissues"]; b.put("node/gene/liver_ntpm",P["hpa"][o][:,P["hpa_tissues"].index("liver")])
    # texts: corrected identifiers end in _current
    b.frame("compound",text["compound_text"],"metsNoComp",drop=("name",),names=dict(chebi="chebi_current",metanetx="metanetx_current")); b.frame("reaction",text["reaction_text"],"rxns",drop=("release_note",),names=dict(ec="ec_current",rhea="rhea_current",reactome="reactome_current")); b.frame("gene",text["gene_text"],"genes",drop=("symbol","name"),table=("summary_public",))
    B=L["bound_change"]; b.tab.update({k:v.replace("",None) for k,v in {**{k:text[k] for k in ("gene_go","go_term","gene_disease","identifier_status")},**g["deprecated"],**(more or {}),"bound_change":B.assign(reaction=[b.ids["reaction"][j] for j in B.reaction])}.items()}); add_runs(b,runs)
    b.tab["vocab"]=pd.DataFrame([(k,i,x) for k,v in b.vocab.items() for i,x in enumerate(v)],columns=["attribute","code","label"]); return b
def add_runs(b,runs):
    "run: run_id, person, condition, seed, variant, split, v (reactions x draws, no loops), lb, ub, loops. Active = not 0 in some draw of some run"
    n=len(b.ids["reaction"]); act=np.zeros(n,bool); Q=[]; I=["run_id","person","condition","seed","variant","split"]; b.runs=runs
    for x in runs: v=x["v"]; assert v.shape[0]==n and np.isfinite(v).all(); act|=(v!=0).any(1); Q.append((v.mean(1),v.std(1),np.quantile(v,(.05,.25,.5,.75,.95),axis=1).T,(v>1e-9).mean(1),(v<-1e-9).mean(1),x["lb"],x["ub"]))
    for k,*y in zip("flux_mean flux_sd flux_quantiles p_forward p_reverse lb_run ub_run".split(),*Q): b.put(RX+k,np.stack(y,1))
    b.put(RX+"is_active",act); b.put(RX+"in_loop",np.any([x["loops"] for x in runs],0)); b.vocab.update(runs=[x["run_id"] for x in runs],flux_quantiles=["0.05","0.25","0.5","0.75","0.95"]); b.tab["run"]=pd.DataFrame([dict({k:x[k] for k in I},draws=x["v"].shape[1],file=f"fluxes/{x['run_id']}.safetensors") for x in runs])
def schema(b,spec):
    "spec: (name pattern, unit, source, licence), first match wins; an attribute without a rule stops the build"
    m=lambda k:b.num.get(k+"_mask")
    f=lambda k,**w:dict(name=k,**w,**dict(zip(("unit","source","licence"),next(y for x,*y in spec if re.search(x,k)))))
    return [f(k,dtype=str(v.dtype),shape=list(v.shape),coverage=1. if m(k) is None else round(float(m(k).mean()),4)) for k,v in b.num.items() if k[-5:]!="_mask"]+[f(f"tables/{t}.parquet:{c}",dtype=str(T[c].dtype).replace("object","text"),shape=[len(T)],coverage=round(float(T[c].notna().mean()),4)) for t,T in b.tab.items() for c in T]
def save(b,at,meta,spec):
    "at(relative path) -> place to write. Returns {relative path: sha256}. Draw i belongs to chain i % 64, step i // 64"
    act=np.flatnonzero(b.num[RX+"is_active"]); part=lambda k:"graph" if k[:6]!="ragged" else "structures" if re.match("ragged/(compound/(atom|bond)|protein)",k) else "detail"; F=[x+".safetensors" for x in ("graph","structures","detail")]
    for f in F: st_save(at(f),{k:v for k,v in b.num.items() if part(k)+".safetensors"==f},meta)
    for x in b.runs: F.append(f"fluxes/{x['run_id']}.safetensors"); st_save(at(F[-1]),{"flux":x["v"][act].T.astype("f4"),"active_rows":act,"num_reactions":np.array([len(x["v"])])},dict(meta,unit="mmol/gDW/h",layout="draws x active reactions; every other reaction is exactly 0",chains=64,**{k:x[k] for k in ("run_id","person","condition","seed","variant")}))
    for t,T in b.tab.items(): F.append(f"tables/{t}.parquet"); T.to_parquet(at(F[-1]),index=False,compression="zstd")
    with open(at("schema.json"),"w",encoding="utf-8") as f: json.dump(schema(b,spec),f,ensure_ascii=False)
    torch.save(to_pyg(b.num).to_dict(),at("pyg/hetero_data.pt")); return {p:hashlib.sha256(open(at(p),"rb").read()).hexdigest() for p in F+["schema.json","pyg/hetero_data.pt"]}
# ---------- views, from the files only
def to_pyg(num,reverse=False):
    "numbers only. NaN becomes 0 with its mask beside it; float64 and float16 become float32; fingerprints become 2,048 bits"
    d=HeteroData()
    for k,v in num.items():
        p=k.split("/"); x=torch.from_numpy(np.unpackbits(v,axis=1) if p[-1]=="morgan" else np.array(v)); x=torch.nan_to_num(x.float()) if x.is_floating_point() else x
        if p[0]=="num_nodes": d[p[1]].num_nodes=int(x[0])
        elif p[0]=="node": d[p[1]][p[2]]=x
        elif p[0]=="edge": d[p[1],p[2],p[3]][p[4]]=x
    for s,r,t in list(d.edge_types) if reverse else ():
        e=d[t,"rev_"+r,s]; e.edge_index=d[s,r,t].edge_index.flip(0)
        if "stoich" in d[s,r,t]: e.stoich=d[s,r,t].stoich
    return d
def features(d,t,names,log=(),clip=10.):
    "z-scores over the known values, 0 where unknown, then the mask columns. Use log for counts and masses: they span seven decades"
    X=[]; n=d[t].num_nodes
    for a in names:
        v=d[t][a].double().view(n,-1); v=v.sign()*v.abs().log1p() if a in log else v; g=a+"_mask" in d[t]; m=d[t][a+"_mask"].view(n,-1).double() if g else v.new_ones(n,1); k=m.expand_as(v); c=k.sum(0).clamp(min=1); u=(v*k).sum(0)/c; s=(((v-u)*k).pow(2).sum(0)/c).sqrt().clamp(min=1e-6); X+=[((v-u)/s*k).clamp(-clip,clip)]+([m] if g else [])
    return torch.cat(X,1).float()
def balance(num,v):
    "S v from the edge arrays alone (metabolites, then constraints) and the gross turnover; v: reactions x draws"
    v=np.asarray(v,"f8"); o=[]
    for t,E in (("metabolite",((SUB,1,0),(PRO,0,1))),("constraint",((CON,0,1),))):
        a=np.zeros((int(num["num_nodes/"+t][0]),v.shape[1])); q=a.copy()
        for e,i,j in E: ei=num[f"edge/{e}/{EI}"]; f=num[f"edge/{e}/stoich"][:,None]*v[ei[i]]; np.add.at(a,ei[j],f); np.add.at(q,ei[j],abs(f))
        o.append((a,q))
    return [np.concatenate(x) for x in zip(*o)]
class FluxRun(torch.utils.data.Dataset):
    "all draws of one run; DataLoader(run,batch_size=32,shuffle=True,collate_fn=torch.stack) gives draws x reactions tensors"
    def __init__(s,path): T,s.meta=st_load(path); s.v,s.rows,s.n=T["flux"],torch.from_numpy(np.array(T["active_rows"])),int(T["num_reactions"][0])
    def __len__(s): return len(s.v)
    def __getitems__(s,i): o=torch.zeros(len(i),s.n); o[:,s.rows]=torch.from_numpy(s.v[np.asarray(i)]); return o
    def __getitem__(s,i): return s.__getitems__([i])[0]
def run_view(d,run,draws=None):
    "the graph with the fluxes of one run on its reaction nodes (reactions x draws; None = all) and coefficient x flux on the edges"
    q=copy.copy(d); q["reaction"].flux=run.__getitems__(np.arange(len(run)) if draws is None else draws).T
    for e,i in ((SUB,1),(PRO,0),(CON,0)): k=tuple(e.split("/")); q[k].edge_flux=q[k].stoich[:,None]*q["reaction"].flux[q[k].edge_index[i]]
    return q
def compound_graph(S,i,need3d=True):
    "compound i: z, pos, x (7 atom columns), bonds in both directions. Without coordinates it raises, so NaN never reaches a network"
    f=lambda k,p:torch.from_numpy(np.array(S[RC+k][slice(*S[RC+p+"_ptr"][i:i+2])])); X=f("atom_feat","atom").long(); pos=f("atom_pos","atom"); ok=len(X)>0 and bool(pos.isfinite().all())
    if need3d and not ok: raise KeyError(f"compound {i} has no 3D structure")
    e=f("bond_ends","bond").long().T.reshape(2,-1); w=f("bond_feat","bond").float(); c=f("atom_partial_charge","atom"); o=Data(z=X[:,0],x=X,edge_index=torch.cat([e,e.flip(0)],1),edge_attr=torch.cat([w,w]),partial_charge=torch.nan_to_num(c),partial_charge_mask=~c.isnan(),num_nodes=len(X),compound=torch.tensor([i]))
    if ok: o.pos=pos
    return o
def protein_graph(S,i,cut=10.):
    "protein i: pos = CA, atoms N CA C O CB with a mask (glycine has no CB); the matrix shortcut of cdist would make the edges asymmetric"
    a,b=S[RP+"residue_ptr"][i:i+2]
    if a==b: raise KeyError(f"protein {i} has no structure")
    f=lambda k:torch.from_numpy(np.array(S[RP+"residue_"+k][a:b])); X=f("xyz").float(); d=torch.cdist(X[:,1],X[:,1],compute_mode="donot_use_mm_for_euclid_dist").fill_diagonal_(float("inf")); e=(d<cut).nonzero().T
    return Data(z=f("aa").long()+1,pos=X[:,1],atoms=torch.nan_to_num(X),atoms_mask=X.isfinite().all(-1),plddt=f("plddt"),edge_index=e,edge_attr=d[e[0],e[1]][:,None],edge_kind=((e[0]-e[1]).abs()==1).long(),num_nodes=len(X),protein=torch.tensor([i]))
def hyperedges(num):
    "metabolites are nodes, reactions are hyperedges: (hyperedge_index, signed coefficient)"
    return torch.from_numpy(np.c_[num[f"edge/{SUB}/{EI}"],num[f"edge/{PRO}/{EI}"][::-1]]),torch.from_numpy(np.r_[num[f"edge/{SUB}/stoich"],num[f"edge/{PRO}/stoich"]]).float()
# ---------- acceptance tests, from the files only
def check(G,S,tab,runs):
    "G, S: arrays of graph and structures; tab(name) -> table; runs: FluxRun list as in tables/run. Every value must be True"
    o={}; T={k.split("/")[1]:tab(k.split("/")[1]) for k in G if k[:4]=="num_"}; num=lambda t,c:G[f"node/{t}/{c}"]; ix=lambda t,c,x:T[t][c].tolist().index(x); E={k[5:-11]:v for k,v in G.items() if k.endswith(EI)}
    o["one table row per node, ids unique"]=all(len(t)==G["num_nodes/"+k][0] and t.id.is_unique for k,t in T.items()); full=lambda k:G[k+"_mask"].reshape(G[k+"_mask"].shape+(1,)*(G[k].ndim-G[k+"_mask"].ndim))
    o["a gap is NaN and has a mask"]=all((np.isfinite(v)==(full(k) if k+"_mask" in G else True)).all() for k,v in G.items() if v.dtype.kind=="f"); o["edges in range, none repeated"]=all((v>=0).all() and v[0].max()<len(T[k.split("/")[0]]) and v[1].max()<len(T[k.split("/")[2]]) and np.unique(v,axis=1).shape==v.shape for k,v in E.items())
    ok=[]
    for j,r in enumerate(runs): v=r.__getitems__(np.arange(len(r))).T.numpy(); ok+=[r.meta["run_id"]==tab("run").run_id[j],abs(balance(G,v)[0]).max()<1e-6,(v>=num("reaction","lb_run")[:,j:j+1]-1e-6).all(),(v<=num("reaction","ub_run")[:,j:j+1]+1e-6).all(),np.allclose(v.mean(1,dtype="f8"),num("reaction","flux_mean")[:,j],atol=1e-6)]
    o["S v = 0, bounds, summaries, order of the runs"]=all(map(bool,ok)); mem=collections.defaultdict(set); cat=collections.defaultdict(set); gid=T["gene"].id.tolist(); [mem[e].add(gid[a]) for a,e in E["gene/part_of/enzyme"].T]; [cat[r].add(frozenset(mem[e])) for e,r in E["enzyme/catalyses/reaction"].T]
    memo={x:least(expand(ast.parse(x,mode="eval").body)) for x in T["reaction"].gpr.dropna().unique()}; o["GPR rules = enzyme and gene edges"]=all(least(cat[j])==memo[x] if isinstance(x,str) else j not in cat for j,x in enumerate(T["reaction"].gpr))
    z=S[RC+"atom_feat"]; p=S[RC+"atom_ptr"]; k=np.flatnonzero(T["compound"].structure_class.isin(["identical","protons","filled"])&(np.diff(p)>0)); el=num("compound","elements"); o["atoms (H C N O P S) and charge of the structure = formula"]=all([(z[p[i]:p[i+1],0]==y).sum() for y in (1,6,7,8,15,16)]==el[i,:6].tolist() and z[p[i]:p[i+1],1].sum()==num("compound","charge")[i] for i in k)
    p=S[RP+"residue_ptr"]; aa=dict(zip("ARNDCQEGHILKMFPSTWYVU",range(21))); o["residues of the model = sequence"]=all([aa.get(c,22) for c in T["protein"].sequence[i]]==S[RP+"residue_aa"][p[i]:p[i+1]].tolist() for i in np.flatnonzero(np.diff(p)))
    f=num("metabolite","dGf_prime").astype("f8"); f=np.where(T["metabolite"].id.str.startswith("MAM02039"),0,f); d=np.zeros(len(T["reaction"])); [np.add.at(d,e[i],G[f"edge/{n}/stoich"]*f[e[1-i]]) for n,i in ((SUB,1),(PRO,0)) for e in (E[n],)]; k=np.isfinite(d)&(num("reaction","n_compartments")==1)&num("reaction","dG0_prime_mask"); o["reaction energies = sum of the compound energies"]=k.sum()>2000 and abs(d-num("reaction","dG0_prime"))[k].max()<.01
    V=tab("vocab"); i=ix("gene","geneSymbols","PAH"); a=set(E["gene/encodes/protein"][1][E["gene/encodes/protein"][0]==i]); o["PAH: P00439, liver, 1.14.16.1, energy unknown"]=a=={ix("protein","id","P00439")} and V[V.attribute=="hpa_ntpm"].label.iloc[int(np.nanargmax(num("gene","hpa_ntpm")[i]))]=="liver" and T["reaction"].ec[ix("reaction","id","MAR08539")]==T["protein"].ec[min(a)]=="1.14.16.1" and not num("reaction","dGm_best_mask")[ix("reaction","id","MAR08539")]
    return {k:bool(v) for k,v in o.items()}
