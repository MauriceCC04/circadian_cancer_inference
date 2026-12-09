"""FP64 CUDA numerical backend for the pinned validation implementation.
The CPU device option is only for unit tests, never for production CUDA dispatch.
"""
import os
import subprocess
import numpy as np
import torch


def configure_cuda():
    if not torch.cuda.is_available() or torch.cuda.device_count() != 1:
        raise RuntimeError('Exactly one allocated CUDA device is required.')
    if os.environ.get('CUBLAS_WORKSPACE_CONFIG') not in (':4096:8', ':16:8'):
        raise RuntimeError('Set CUBLAS_WORKSPACE_CONFIG before importing torch.')
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.use_deterministic_algorithms(True)
    return torch.device('cuda:0')


def gpu_identity():
    configure_cuda()
    p = torch.cuda.get_device_properties(0)
    driver = subprocess.check_output(['nvidia-smi', '--query-gpu=driver_version', '--format=csv,noheader'], text=True)
    return {'backend': 'torch_cuda_fp64_v1', 'torch': str(torch.__version__),
            'cuda_build': torch.version.cuda, 'driver': sorted(set(driver.splitlines())),
            'device_name': p.name, 'capability': [p.major,p.minor], 'memory_bytes': p.total_memory,
            'multiprocessors': p.multi_processor_count, 'dtype': 'float64', 'tf32': False,
            'deterministic': True, 'cublas_workspace': os.environ['CUBLAS_WORKSPACE_CONFIG'],
            'torch_build': torch.__config__.show(),
            'threads': {k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')}}


def _lex_top(d, i, k):
    # Sort index first, then stable distance sort, equivalent to lexsort((index,distance)).
    order = torch.argsort(i, dim=1, stable=True)
    d, i = d.gather(1, order), i.gather(1, order)
    order = torch.argsort(d, dim=1, stable=True)[:, :k]
    return d.gather(1, order), i.gather(1, order)


@torch.no_grad()
def tensor_topk_cosine(query, reference, k, query_chunk=64, reference_chunk=20000, *, device):
    if not 1 <= k <= len(reference):
        raise ValueError('Invalid k')
    q = torch.as_tensor(np.ascontiguousarray(query), device=device, dtype=torch.float64)
    r = torch.as_tensor(np.ascontiguousarray(reference), device=device, dtype=torch.float64)
    out = np.empty((len(q), k), np.int64)
    dist = np.empty((len(q), k), np.float64)
    # Larger bounded tiles improve GPU throughput; every reference remains eligible.
    qc = max(query_chunk, 256) if q.is_cuda else query_chunk
    rc = max(reference_chunk, 32768) if q.is_cuda else reference_chunk
    # Cap distance tiles even if users request very large chunks.
    qc, rc = min(qc, 512), min(rc, 65536)
    for a in range(0, len(q), qc):
        qb = q[a:a+qc]
        m = len(qb)
        bd = torch.full((m,k), float('inf'), device=device, dtype=torch.float64)
        bi = torch.full((m,k), len(r), device=device, dtype=torch.long)
        for b in range(0, len(r), rc):
            rb = r[b:b+rc]
            take = min(k,len(rb))
            d = (1 - qb @ rb.T).clamp_(0,2)
            vals, ids = torch.topk(d,take,dim=1,largest=False,sorted=True)
            cutoff = vals[:,-1:]
            strict = vals < cutoff
            # topk alone does not specify tie order. Select the lowest canonical
            # indices among all equal-cutoff candidates, not just the returned k.
            local_ids = torch.arange(len(rb),device=device,dtype=torch.long).expand(m,-1)
            tie_ids = torch.topk(torch.where(d == cutoff, local_ids, len(rb)),take,
                                 dim=1,largest=False,sorted=True).values
            invalid = len(r)
            ids = torch.where(strict,ids+b,invalid)
            vals = torch.where(strict,vals,float('inf'))
            valid_tie = tie_ids < len(rb)
            td = torch.where(valid_tie,cutoff.expand(-1,take),float('inf'))
            ti = torch.where(valid_tie,tie_ids+b,invalid)
            bd,bi = _lex_top(torch.cat((bd,vals,td),1),torch.cat((bi,ids,ti),1),k)
        out[a:a+m],dist[a:a+m] = bi.cpu().numpy(),bd.cpu().numpy()
    if (out >= len(reference)).any() or not np.isfinite(dist).all():
        raise FloatingPointError('Invalid CUDA neighbor result')
    return out,dist


def gpu_topk_cosine(query, reference, k, query_chunk=64, reference_chunk=20000):
    return tensor_topk_cosine(query,reference,k,query_chunk,reference_chunk,device=configure_cuda())


class GPUTrainer:
    """Same batch-normalized analytic gradient and Adam as CPU, in FP64.
    CUDA graphs amortize launch overhead; RNG and checkpoint scoring stay CPU.
    """
    def __init__(self, train, weights, params, cfg, *, device=None):
        self.device = configure_cuda() if device is None else torch.device(device)
        self.cfg = cfg
        self.x = torch.as_tensor(np.ascontiguousarray(train),device=self.device,dtype=torch.float64)
        self.w = torch.as_tensor(weights,device=self.device,dtype=torch.float64)
        self.p = {k:torch.tensor(v,device=self.device,dtype=torch.float64) for k,v in params.items()}
        self.m = {k:torch.zeros_like(v) for k,v in self.p.items()}
        self.v = {k:torch.zeros_like(v) for k,v in self.p.items()}
        self.t = torch.zeros((),device=self.device,dtype=torch.float64)
        self.bad = torch.zeros((),device=self.device,dtype=torch.bool)
        self.graphs = {}

    @torch.no_grad()
    def update(self,x,w):
        c,p = self.cfg,self.p
        w = w / w.sum()
        u = x @ p['encoder_weight'] + p['encoder_bias']
        radius = torch.linalg.vector_norm(u,dim=1)
        safe = radius > c.radius_epsilon
        r = radius.clamp_min(c.radius_epsilon)
        z = u / r[:,None]
        fallback = torch.zeros_like(z); fallback[:,0] = 1
        z = torch.where(safe[:,None],z,fallback)
        residual = z @ p['decoder_weight'] + p['decoder_bias'] - x
        pg = 2*w[:,None]*residual/x.shape[1]
        gz = pg @ p['decoder_weight'].T
        if c.uniformity_weight:
            diff = z[:,None,:] - z[None,:,:]
            # Stable log-space normalization of all ordered off-diagonal pairs.
            # The factor of two in gradient accounts for both ordered directions.
            lw = torch.log(w)
            logits = lw[:,None] + lw[None,:] - c.temperature*(diff*diff).sum(dim=2)
            logits.fill_diagonal_(float('-inf'))
            prob = torch.softmax(logits.reshape(-1),dim=0).reshape_as(logits)
            gz = gz + c.uniformity_weight*(-4*c.temperature)*(prob[:,:,None]*diff).sum(dim=1)
        gu = (gz-z*(gz*z).sum(dim=1,keepdim=True))/r[:,None]
        gu = torch.where(safe[:,None],gu,torch.zeros_like(gu))
        grad = {'encoder_weight': x.T@gu,'encoder_bias':gu.sum(dim=0),
                'decoder_weight':z.T@pg,'decoder_bias':pg.sum(dim=0)}
        norm = torch.sqrt(sum((g*g).sum() for g in grad.values()))
        self.bad.logical_or_(~torch.isfinite(norm))
        factor = (c.gradient_clip/norm.clamp_min(1e-30)).clamp(max=1)
        self.t.add_(1)
        b1,b2 = 1-torch.pow(.9,self.t),1-torch.pow(.999,self.t)
        for key in p:
            g = grad[key]*factor
            self.m[key].mul_(.9).add_(g,alpha=.1)
            self.v[key].mul_(.999).addcmul_(g,g,value=.001)
            p[key].sub_(c.learning_rate*(self.m[key]/b1)/((self.v[key]/b2).sqrt()+1e-8))
            self.bad.logical_or_(~torch.isfinite(p[key]).all())

    @torch.no_grad()
    def _graph(self, first_ids):
        idx = first_ids.clone()
        live = [*self.p.values(),*self.m.values(),*self.v.values(),self.t,self.bad]
        snapshot = [v.clone() for v in live]
        side = torch.cuda.Stream()
        side.wait_stream(torch.cuda.current_stream())
        with torch.cuda.stream(side):
            for _ in range(3): self.update(self.x[idx],self.w[idx])
        torch.cuda.current_stream().wait_stream(side)
        graph = torch.cuda.CUDAGraph()
        with torch.cuda.graph(graph): self.update(self.x[idx],self.w[idx])
        for v,s in zip(live,snapshot): v.copy_(s)
        self.graphs[len(idx)] = (idx,graph)
        return idx,graph

    @torch.no_grad()
    def epoch(self,batches):
        if self.device.type != 'cuda':
            for batch in batches:
                ids = torch.as_tensor(batch,device=self.device,dtype=torch.long)
                self.update(self.x[ids],self.w[ids])
        else:
            ids = torch.as_tensor(np.concatenate(batches),device=self.device,dtype=torch.long)
            off = 0
            for batch in batches:
                size = len(batch)
                current = ids[off:off+size]
                pair = self.graphs.get(size)
                if pair is None: pair = self._graph(current)
                idx,graph = pair
                idx.copy_(current); graph.replay(); off += size
        if bool(self.bad.item()):
            raise FloatingPointError('Nonfinite CUDA gradient or parameter')

    def parameters(self):
        return {k:v.detach().cpu().numpy().copy() for k,v in self.p.items()}
