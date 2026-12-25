import copy, time, numpy as np, scipy.sparse as sp, torch, torch.nn as nn
import torch.nn.functional as F
from torch_geometric.data import HeteroData, Batch
from torch_geometric.nn import HeteroConv, GraphConv
from torch_geometric.transforms import BaseTransform

SUB=("metabolite","substrate_of","reaction"); PRO=("reaction","produces","metabolite"); CON=("reaction","enters","constraint")

# ---------- topology and balance
def build_topology(S,n_met=8349,**reaction_attrs):
    "S: rows x columns of the refined instance. Rows after n_met are linear totals, not molecules: node type 'constraint'"
    C=sp.coo_matrix(S); r,c,x=C.row.astype(np.int64),C.col.astype(np.int64),C.data; d=HeteroData(); t=torch.from_numpy
    d["metabolite"].num_nodes=n_met; d["reaction"].num_nodes=S.shape[1]; d["constraint"].num_nodes=S.shape[0]-n_met
    m=r<n_met; a=m&(x<0); b=m&(x>0)
    d[SUB].edge_index=t(np.stack([r[a],c[a]])); d[SUB].stoich=t(x[a])            # negative, float64
    d[PRO].edge_index=t(np.stack([c[b],r[b]])); d[PRO].stoich=t(x[b])            # positive
    d[CON].edge_index=t(np.stack([c[~m],r[~m]-n_met])); d[CON].stoich=t(x[~m])   # signed
    for k,v in reaction_attrs.items(): d["reaction"][k]=torch.as_tensor(v)
    return d

def balance(d,v):
    "S v from the edge lists only; v: reactions or reactions x draws. Net and gross turnover: metabolites, then constraints"
    v=v.double(); out=[]
    for node,edges in (("metabolite",((SUB,1,0),(PRO,0,1))),("constraint",((CON,0,1),))):
        net=v.new_zeros((d[node].num_nodes,)+v.shape[1:]); gross=net.clone()
        for e,ir,im in edges:
            ei=d[e].edge_index; f=d[e].stoich.double().view((-1,)+(1,)*(v.dim()-1))*v[ei[ir]]
            net.index_add_(0,ei[im],f); gross.index_add_(0,ei[im],f.abs())
        out.append((net,gross))
    return torch.cat([out[0][0],out[1][0]]),torch.cat([out[0][1],out[1][1]])

class EdgeFlux(BaseTransform):
    "edge_flux = coefficient x flux: negative takes the metabolite away, positive makes it, whatever the direction of the reaction"
    def __init__(self,key="flux"): self.key=key
    def forward(self,d):
        v=d["reaction"][self.key]
        for e,ir in ((SUB,1),(PRO,0),(CON,0)): d[e].edge_flux=d[e].stoich.to(v.dtype).view((-1,)+(1,)*(v.dim()-1))*v[d[e].edge_index[ir]]
        return d

# ---------- storage of a run: draws x active reactions
def active_mask(fluxes):
    "reactions with a non-zero flux in ANY draw of ANY run (each: reactions x draws). Never estimate it from a subsample"
    m=None
    for V in fluxes: a=(np.asarray(V)!=0).any(1); m=a if m is None else m|a
    return m

def pack_run(V,active,meta,raw_loops=None,loop_rows=None):
    "dict of tensors and plain values for torch.save; opens with torch.load(path, weights_only=True, mmap=True)"
    A=np.flatnonzero(active); V=np.asarray(V); assert not V[~active].any(),"flux outside the active set"
    t=lambda x: torch.from_numpy(np.ascontiguousarray(x))
    d=dict(meta,flux=t(V[A].T.astype(np.float32)),active=t(A.astype(np.int64)),num_reactions=int(V.shape[0]))
    if raw_loops is not None: d["flux_uniform_loops"]=t(np.asarray(raw_loops).T.astype(np.float32)); d["loop_rows"]=t(np.asarray(loop_rows,np.int64))
    return d

# ---------- view 1: one graph per run
def distribution_view(topo,run,eps=1e-9,q=(.05,.25,.5,.75,.95),draws=True):
    "reaction nodes carry every draw of a run (reactions x draws, mmol/gDW/h) and its summaries"
    d=copy.copy(topo); V=run["flux"].new_zeros(run["num_reactions"],run["flux"].shape[0]); V[run["active"]]=run["flux"].T; r=d["reaction"]; D=V.double()
    if draws: r.flux=V
    r.flux_mean=D.mean(1).float(); r.flux_sd=D.std(1).float(); r.flux_quantiles=torch.from_numpy(np.quantile(V.numpy(),q,axis=1).T.astype(np.float32))
    r.p_forward=(V>eps).float().mean(1); r.p_reverse=(V<-eps).float().mean(1); r.p_active=r.p_forward+r.p_reverse
    d.run_id=run["run_id"]; d.person=run["person"]; d.condition=run["condition"]; d.quantile_levels=torch.tensor(q); return d

# ---------- view 2: one graph per draw
class DrawDataset(torch.utils.data.Dataset):
    "ds[i] is one draw as a HeteroData that SHARES every topology tensor with the template"
    def __init__(self,topo,runs,transform=None,draws=None):
        self.topo,self.runs,self.transform=topo,runs,transform; self.n=topo["reaction"].num_nodes
        self.index=np.array([(a,k) for a,r in enumerate(runs) for k in (range(len(r["flux"])) if draws is None else draws)],dtype=np.int64)
    def __len__(self): return len(self.index)
    def __getitem__(self,i):
        a,k=map(int,self.index[i]); r=self.runs[a]; d=copy.copy(self.topo); v=torch.zeros(self.n); v[r["active"]]=r["flux"][k]
        d["reaction"].flux=v; d.y=torch.tensor([r["condition"]]); d.person=torch.tensor([r["person"]]); d.run=torch.tensor([a]); d.draw=torch.tensor([k])
        return d if self.transform is None else self.transform(d)
    def gather(self,ids):
        "the draws as one tensor (B x reactions) with their labels; no graph object is built"
        ix=self.index[np.asarray(ids)]; out=torch.zeros(len(ix),self.n)
        for a in np.unique(ix[:,0]): w=np.flatnonzero(ix[:,0]==a); r=self.runs[a]; out[torch.from_numpy(w)[:,None],r["active"][None]]=r["flux"][torch.from_numpy(ix[w,1])]
        g=lambda k: torch.tensor([self.runs[a][k] for a in ix[:,0]])
        return dict(flux=out,y=g("condition"),person=g("person"),run=torch.from_numpy(ix[:,0]),draw=torch.from_numpy(ix[:,1]))

class StaticBatches:
    "batches B x reactions for ONE copy of the topology on the device; layers take x of shape B x nodes x channels"
    def __init__(self,ds,batch_size,shuffle=True,seed=0,ids=None): self.ds,self.b,self.shuffle,self.rng,self.ids=ds,batch_size,shuffle,np.random.default_rng(seed),np.arange(len(ds)) if ids is None else np.asarray(ids)
    def __len__(self): return -(-len(self.ids)//self.b)
    def __iter__(self):
        p=self.rng.permutation(self.ids) if self.shuffle else self.ids
        for a in range(0,len(p),self.b): yield self.ds.gather(p[a:a+self.b])

class CachedBatch:
    "ordinary PyG batch (disjoint union) of B draws; offsets are computed once, later batches replace only flux and labels"
    def __init__(self,topo,B): self.batch=Batch.from_data_list([topo]*B)
    def __call__(self,g): d=copy.copy(self.batch); d["reaction"].flux=g["flux"].reshape(-1); d.y=g["y"]; d.person=g["person"]; return d

# ---------- split, flags, scale
def split_by_person(runs,val=(),test=()):
    "every run of a person (all conditions and seeds) stays on one side; the average person (0) may only train"
    assert 0 not in set(val)|set(test); s={"train":[],"val":[],"test":[]}
    for a,r in enumerate(runs): s["test" if r["person"] in test else "val" if r["person"] in val else "train"].append(a)
    return s

def input_flags(L,U,tol=1e-9):
    "L, U: people x conditions x reactions (bounds given to the sampler). Share of people whose window depends on the condition; any window that differs"
    c=((np.ptp(L,1)>tol)|(np.ptp(U,1)>tol)).mean(0); p=((np.ptp(L,0)>tol)|(np.ptp(U,0)>tol)).any(0); return c,(c>0)|p

def coupled_r2(X,person,inp):
    "X draws x reactions (TRAINING people, both conditions): variance of every flux explained linearly by the input fluxes, inside one person; median"
    out=[]
    for k in np.unique(person):
        w=person==k; Z=X[w]-X[w].mean(0); I=Z[:,inp]/np.maximum(Z[:,inp].std(0),1e-15); U,s,_=np.linalg.svd(I,full_matrices=False); U=U[:,s>1e-8*s[0]]; n=(Z**2).sum(0)
        out.append(np.where(n>0,((U.T@Z)**2).sum(0)/np.maximum(n,1e-300),0))
    return np.median(out,0)

class AsinhScale:
    "x = asinh(v/s), then z-score; s = median |v| of the training people, with a floor. Clip at +-10 in the model: rare loop reactions can be zero in training"
    def fit(self,X,floor=1e-6,sd_floor=.05): self.s=np.maximum(np.median(np.abs(X),0),floor); Y=np.arcsinh(X/self.s); self.m=Y.mean(0); self.d=np.maximum(Y.std(0),sd_floor); return self
    def __call__(self,X): return (np.arcsinh(X/self.s)-self.m)/self.d
    def inverse(self,Z): return np.sinh(Z*self.d+self.m)*self.s

# ---------- smoke test: fill in hidden fluxes
class Fill(nn.Module):
    def __init__(s,nr,nm,h=32,L=6,e=16):
        super().__init__(); s.er=nn.Embedding(nr,e); s.em=nn.Embedding(nm,h); s.inp=nn.Sequential(nn.Linear(e+2,h),nn.GELU(),nn.Linear(h,h)); G=lambda: GraphConv((h,h),h,aggr="add")
        s.up=nn.ModuleList(HeteroConv({("reaction","consumes","metabolite"):G(),("reaction","produces","metabolite"):G()}) for _ in range(L))
        s.dn=nn.ModuleList(HeteroConv({("metabolite","substrate_of","reaction"):G(),("metabolite","product_of","reaction"):G()}) for _ in range(L))
        s.nm=nn.ModuleList(nn.LayerNorm(h) for _ in range(L)); s.nr=nn.ModuleList(nn.LayerNorm(h) for _ in range(L)); s.out=nn.Sequential(nn.Linear(h+e,h),nn.GELU(),nn.Linear(h,1)); nn.init.zeros_(s.out[-1].weight)
    def forward(s,t,obs,ei,ew):        # t, obs: B x reactions; one topology for the whole batch
        B=len(t); er=s.er.weight.expand(B,-1,-1); r=s.inp(torch.cat([(t*obs)[...,None],obs[...,None],er],-1)); m=s.em.weight.expand(B,-1,-1)
        for U,D,a,b in zip(s.up,s.dn,s.nm,s.nr):
            m=a(m+F.gelu(U({"reaction":r,"metabolite":m},ei,edge_weight_dict=ew)["metabolite"])); r=b(r+F.gelu(D({"reaction":r,"metabolite":m},ei,edge_weight_dict=ew)["reaction"]))
        return s.out(torch.cat([r,er],-1))[...,0]

def smoke(S,Xtr,Xte,secs=45,B=16,hid=.5,masks=2,seed=0,clip=10.,lr=3e-3,shuffle_edges=False,dev="cuda"):
    "Xtr, Xte: draws x reactions of training and held-out people. Mean squared error of hidden standardised fluxes, per method"
    torch.manual_seed(seed); mu,sd=Xtr.mean(0),Xtr.std(0); A=np.flatnonzero(sd>1e-8); mu,sd=mu[A],sd[A]; D=torch.as_tensor(((Xtr[:,A]-mu)/sd).astype(np.float32),device=dev); TE=torch.as_tensor((Xte[:,A]-mu)/sd,device=dev,dtype=torch.float64)
    Z=sp.csr_matrix(S[:,A]@sp.diags(sd)); n=np.sqrt(np.asarray(Z.multiply(Z).sum(1)).ravel()); R=np.flatnonzero(n>0); Z=sp.coo_matrix(sp.diags(1/n[R])@Z[R]); row=np.random.default_rng(seed).permutation(Z.row) if shuffle_edges else Z.row
    i,j,w=(torch.as_tensor(q,device=dev) for q in (row.astype(np.int64),Z.col.astype(np.int64),Z.data.astype(np.float32))); q=w<0
    ei={("reaction","consumes","metabolite"):torch.stack([j[q],i[q]]),("reaction","produces","metabolite"):torch.stack([j[~q],i[~q]]),("metabolite","substrate_of","reaction"):torch.stack([i[q],j[q]]),("metabolite","product_of","reaction"):torch.stack([i[~q],j[~q]])}
    ew={k:(w[q] if k[1] in ("consumes","substrate_of") else w[~q]) for k in ei}; net=Fill(len(A),len(R)).to(dev); opt=torch.optim.AdamW(net.parameters(),lr,weight_decay=1e-4); t0=time.time(); st=0
    while time.time()-t0<secs:
        for g in opt.param_groups: g["lr"]=lr*min(1,(st+1)/100)*max(.03,.5*(1+np.cos(np.pi*(time.time()-t0)/secs)))
        x=D[torch.randint(len(D),(B,),device=dev)]; ob=(torch.rand_like(x)>hid).float()
        with torch.autocast(dev,dtype=torch.bfloat16): p=net(x,ob,ei,ew)
        l=(F.smooth_l1_loss(p.float(),x.clamp(-clip,clip),reduction="none")*(1-ob)).sum()/(1-ob).sum(); opt.zero_grad(); l.backward(); nn.utils.clip_grad_norm_(net.parameters(),1.0); opt.step(); st+=1
    net.eval(); res={}; Zd=torch.as_tensor(Z.toarray(),device=dev,dtype=torch.float64); full=TE@Zd.T
    for _ in range(masks):
        ob=torch.rand(len(A),device=dev)>hid; hd=~ob; Ah=Zd[:,hd]; b=full-TE[:,ob]@Zd[:,ob].T; e,U=torch.linalg.eigh(Ah@Ah.T); k=e>1e-10*e[-1]; U,e=U[:,k],e[k]
        def pin(y):                    # smallest change (in sd units) that restores S v = 0
            z=((y@U)/e)@U.T@Ah
            for _ in range(2): z=z+(((y-z@Ah.T)@U)/e)@U.T@Ah
            return z
        with torch.no_grad(),torch.autocast(dev,dtype=torch.bfloat16): nt=torch.cat([net(a.float(),ob.float().expand(len(a),-1),ei,ew) for a in TE.split(16)]).double()[:,hd]
        for kk,p in {"mean":0*nt,"least squares from the mean":pin(b),"network":nt,"network + balance":nt+pin(b-nt@Ah.T)}.items(): res.setdefault(kk,[]).append(((p.clamp(-clip,clip)-TE[:,hd].clamp(-clip,clip))**2).mean())
    return st,{k:float(torch.stack(v).mean()) for k,v in res.items()}
