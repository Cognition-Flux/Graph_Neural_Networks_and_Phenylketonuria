"""GPU billiard walk: uniform draws from {v : S v = b, l <= v <= u}; float32 trajectories, float64 mass balance.
Needs torch (CUDA) and cuda.bindings (installed with torch); the C++ kernel is compiled in memory by NVRTC, nvcc is not needed.
Scaled coordinates: y_j = distance of flux j to the bound that is nearer to the centre, divided by Dm_j = (1/(v-l)^2 + 1/(u-v)^2)^(-1/2).  Then 0 <= y <= H,
the metric is the orthogonal projector P = I - A'(A A')^-1 A with A = S diag(sg Dm), and every bound is at least 1 away from the centre y0."""
import ctypes, numpy as np, scipy.sparse as sp, torch
from cuda.bindings import nvrtc, driver
SRC=r"""
typedef unsigned int uint;
#define E ((N+TH-1)/TH)              // coordinates held by one thread
#define ALL 0xffffffffu
// one block = one chain; position y, velocity w and range h stay in registers; only one row of PS per reflection comes from GPU memory
extern "C" __global__ __launch_bounds__(TH,1) void walk(const float* __restrict__ PS,const float* __restrict__ H,const float* __restrict__ Y0,const float* __restrict__ W0,float* OUT,int* NREF,int K,float T,int MAXR){
  __shared__ uint rt[2][32]; __shared__ int ri[2][32]; __shared__ float rw[2][32];
  const size_t LD=(size_t)E*TH; const int c=blockIdx.x, tid=threadIdx.x, lane=tid&31, warp=tid>>5; int s=0; float y[E],w[E],h[E];
#pragma unroll
  for(int e=0;e<E;e++){ y[e]=Y0[c*LD+e*TH+tid]; h[e]=H[e*TH+tid]; }
  for(int k=0;k<K;k++){
    const size_t row=((size_t)k*C+c)*LD+tid; float rem=T, tl=3e38f, wl=0; int il=0, nref=0; bool ok=true;
#pragma unroll
    for(int e=0;e<E;e++){ const float v=W0[row+e*TH]; w[e]=v; const float q=(v>0?h[e]-y[e]:y[e])/fabsf(v); if(q<tl){tl=q;il=e*TH+tid;wl=v;} }
    while(true){
      // smallest time to a bound: over the warp, then over the block (one barrier per reflection)
      const uint tb=__float_as_uint(tl>0?tl:0.f); uint m=__reduce_min_sync(ALL,tb); int src=__ffs(__ballot_sync(ALL,tb==m))-1; const int iw=__shfl_sync(ALL,il,src); const float ww=__shfl_sync(ALL,wl,src);
      if(lane==0){rt[s][warp]=m;ri[s][warp]=iw;rw[s][warp]=ww;}
      __syncthreads();
      const bool in=lane<TH/32; const uint tt=in?rt[s][lane]:0x7f7fffffu; m=__reduce_min_sync(ALL,tt); src=__ffs(__ballot_sync(ALL,tt==m))-1; const int i=__shfl_sync(ALL,in?ri[s][lane]:0,src); const float wi=__shfl_sync(ALL,in?rw[s][lane]:0.f,src); s^=1;
      const float t=__uint_as_float(m);
      if(t>=rem){
#pragma unroll
        for(int e=0;e<E;e++) y[e]=fmaf(rem,w[e],y[e]);
        break; }
      if(nref>=MAXR){ ok=false; break; }
      rem-=t; nref++; const float* gp=PS+(size_t)i*LD+tid; float g[E]; const bool hi=wi>0; tl=3e38f;
#pragma unroll
      for(int e=0;e<E;e++) g[e]=gp[e*TH];
#pragma unroll
      for(int e=0;e<E;e++){ const int j=e*TH+tid; float yn=fmaf(t,w[e],y[e]); if(j==i) yn=hi?h[e]:0.f; const float wn=fmaf(-wi,g[e],w[e]); const float q=(wn>0?h[e]-yn:yn)/fabsf(wn); y[e]=yn; w[e]=wn; if(q<tl){tl=q;il=j;wl=wn;} }
    }
    if(!ok){                          // too many reflections: the whole draw is rejected, the chain stays where the draw began
      const float* p=(k==0)?Y0+c*LD+tid:OUT+((size_t)(k-1)*C+c)*LD+tid;
#pragma unroll
      for(int e=0;e<E;e++) y[e]=p[e*TH]; }
    if(tid==0) NREF[(size_t)k*C+c]=ok?nref:-nref;
#pragma unroll
    for(int e=0;e<E;e++) OUT[row+e*TH]=y[e];
  }
}
"""
gpu=lambda a: torch.from_numpy(np.ascontiguousarray(a)).to("cuda")
tri=torch.linalg.solve_triangular
def csr(M): M=sp.csr_matrix(M); return torch.sparse_csr_tensor(gpu(M.indptr.astype(np.int64)),gpu(M.indices.astype(np.int64)),gpu(M.data),size=M.shape)
def ck(r):
    r=r if isinstance(r,tuple) else (r,)
    if int(r[0])!=0: raise RuntimeError(str(r[0]))
    return r[1] if len(r)==2 else r[1:]
def compile_kernel(**defs):
    o=[b"--gpu-architecture=sm_%d%d"%torch.cuda.get_device_capability(),b"--std=c++17",b"--use_fast_math"]+[f"-D{a}={b}".encode() for a,b in defs.items()]; p=ck(nvrtc.nvrtcCreateProgram(SRC.encode(),b"walk.cu",0,None,None))
    if int(nvrtc.nvrtcCompileProgram(p,len(o),o)[0])!=0: b=b" "*ck(nvrtc.nvrtcGetProgramLogSize(p)); ck(nvrtc.nvrtcGetProgramLog(p,b)); raise RuntimeError(b.decode())
    b=b" "*ck(nvrtc.nvrtcGetCUBINSize(p)); ck(nvrtc.nvrtcGetCUBIN(p,b)); m=ck(driver.cuModuleLoadData(np.frombuffer(b,dtype=np.uint8))); return m,ck(driver.cuModuleGetFunction(m,b"walk")),b
def projector(A):
    """P = I - Q'Q, Q orthonormal from Cholesky-QR applied twice (one pass is not enough when A is badly conditioned); B = (A A')^-1 A, the minimum-norm correction. All float64; B is rounded last."""
    L1=torch.linalg.cholesky(gpu((A@A.T).toarray())); Q=tri(L1,gpu(A.toarray()),upper=False); L2=torch.linalg.cholesky(Q@Q.T); Q=tri(L2,Q,upper=False); P=-(Q.T@Q); P.diagonal().add_(1); P=.5*(P+P.T); return P,tri(L1.T,tri(L2.T,Q,upper=True),upper=True).float()
class GpuBilliard:
    def __init__(s,S,b,l,u,v,T=4.0,seed=0,threads=1024,maxr=60000):
        """S scipy sparse with independent rows of norm 1; l < v < u numpy float64, v the analytic centre (S v = b is polished here)"""
        s.Dm=1/np.sqrt(1/(v-l)**2+1/(u-v)**2); s.sg=np.where(v-l<=u-v,1.0,-1.0); A=sp.csr_matrix(S.multiply(s.Dm*s.sg)); P,s.B=projector(A); s.A=csr(A)
        for _ in range(6): v=v-s.sg*s.Dm*(gpu(S@v-b).float()@s.B).double().cpu().numpy()
        if not np.abs(S@v-b).max()<1e-9: raise RuntimeError("the centre does not satisfy S v = b")
        s.v=v; s.n=n=len(v); s.y0=gpu(np.where(s.sg>0,v-l,u-v)/s.Dm); s.H=gpu((u-l)/s.Dm); s.T=T; s.TH=threads; s.LD=-(-n//threads)*threads; s.maxr=maxr; s.g=torch.Generator("cuda").manual_seed(seed); s.k={}
        dg=(P*P).sum(0); hit=dg>1e-10      # below that a coordinate moves less than sqrt(1e-10)(2n+2sqrt(2n)) < 1 and can never reach a bound: it is carried along, never reflected
        if not float((P.diagonal()/dg-1).abs()[hit].max())<1e-2: raise RuntimeError("the metric is not a projector")
        i=torch.arange(n); s.PS=torch.zeros(n,s.LD,device="cuda"); s.PS[:,:n]=(P*torch.where(hit,2/dg,0.)[:,None]).float(); s.PS[i,i]=torch.where(hit,2.,0.).float(); s.HP=torch.ones(s.LD,device="cuda"); s.HP[:n]=s.H.float(); s.P=P.float()
    def clean(s,Y,tol=1e-9):
        """back onto A y = A y0 (float64 sparse residual, float32 dense correction), then towards the centre by the draw's own largest excess over a bound; both keep S v = b"""
        Z=Y
        for _ in range(8):
            r=(s.A@(Z-s.y0).T).T
            if float(r.abs().max())<=tol: break
            Z=Z-(r.float()@s.B).double()
        else: raise RuntimeError("mass balance not reached")
        e=torch.maximum(-Z,Z-s.H).max(1,keepdim=True).values.clamp(min=0); s.moved=float((Z-Y).abs().max()); s.excess=float(e.max()); return s.y0+(Z-s.y0)/(1+1.001*e)
    def directions(s,m): return torch.randn(m,s.n,device="cuda",generator=s.g)@s.P
    def start(s,C):
        Y=s.y0.repeat(C,1)
        for _ in range(4): w=s.directions(C).double(); q=torch.where(w>0,s.H-Y,Y)/w.abs(); Y=Y+.98*q.min(1,keepdim=True).values*w
        return s.clean(Y)
    def launch(s,Y,K):
        """K draws for every chain from the positions Y; float32 positions (K*C, n) and reflections per draw (negative = rejected draw)"""
        C=len(Y); s.k.setdefault(C,None); s.k[C]=s.k[C] or compile_kernel(N=s.n,TH=s.TH,C=C); Y0=torch.full((C,s.LD),.5,device="cuda"); Y0[:,:s.n]=Y.float(); W=torch.zeros(K*C,s.LD,device="cuda"); W[:,:s.n]=s.directions(K*C); O=torch.empty(K*C,s.LD,device="cuda"); R=torch.empty(K*C,dtype=torch.int32,device="cuda")
        a=(s.PS.data_ptr(),s.HP.data_ptr(),Y0.data_ptr(),W.data_ptr(),O.data_ptr(),R.data_ptr(),K,s.T,s.maxr); ty=(ctypes.c_void_p,)*6+(ctypes.c_int,ctypes.c_float,ctypes.c_int)
        ck(driver.cuLaunchKernel(s.k[C][1],C,1,1,s.TH,1,1,0,int(torch.cuda.current_stream().cuda_stream),(a,ty),0)); return O[:,:s.n],R
    def run(s,C,draws,K=10,store=None,strict=True):
        """draws x C x n scaled coordinates (float32), reflections, rejected draws, largest correction and largest bound excess (scaled units); draws must be a multiple of K"""
        Y=s.start(C); D=torch.empty(draws,C,s.n,device=store or "cuda"); nr=rej=0; mv=ex=0.
        for b in range(0,draws,K):
            O,R=s.launch(Y,K); Z=s.clean(O.double()); bad=int((R<0).sum())
            if not s.moved<1e-2 or (strict and bad): raise RuntimeError(f"unhealthy launch: largest correction {s.moved}, rejected draws {bad}")
            D[b:b+K]=Z.float().view(K,C,s.n); Y=Z[-C:]; nr+=int(R.abs().sum()); rej+=bad; mv=max(mv,s.moved); ex=max(ex,s.excess)
        return D,nr,rej,mv,ex
    def flux(s,D): return s.v+(s.clean(D.reshape(-1,s.n).to("cuda").double())-s.y0).cpu().numpy()*(s.sg*s.Dm)      # stored draws -> flux units, float64

# Usage (comment added after the run; these are the calls that were run):
#   w = GpuBilliard(S_rows, b, l, u, v_centre, seed=1)
#   D, reflections, rejected, largest_correction, largest_excess = w.run(20, 700)
#   V = w.flux(D[100:])        # one row per draw, flux units, float64
