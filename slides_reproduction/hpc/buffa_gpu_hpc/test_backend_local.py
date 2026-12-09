"""CPU tensor tests only: no CUDA claims. Independent reference calculations."""
import unittest
from types import SimpleNamespace
import numpy as np
import torch
from gpu_backend import tensor_topk_cosine,GPUTrainer

class Tests(unittest.TestCase):
    def test_knn(self):
        rng=np.random.default_rng(7)
        for n,k in [(109,50),(17,17),(5,1)]:
            r=rng.normal(size=(n,6));r/=np.linalg.norm(r,axis=1,keepdims=True)
            if n>50:r[:53]=r[0]
            q=r[[0,n-1]];d=np.clip(1-q@r.T,0,2)
            ix=np.array([np.lexsort((np.arange(n),row))[:k] for row in d])
            # Identical floating arithmetic for duplicate profiles is expected.
            a,b=tensor_topk_cosine(q,r,k,query_chunk=1,reference_chunk=13,device='cpu')
            np.testing.assert_allclose(b,np.take_along_axis(d,ix,1),atol=1e-14)
            np.testing.assert_array_equal(a,ix)
    def test_exact_ties(self):
        r=np.vstack([np.tile([1.,0.],(73,1)),np.tile([0.,1.],(31,1))]);q=r[[0,85]]
        a,b=tensor_topk_cosine(q,r,50,query_chunk=1,reference_chunk=17,device='cpu')
        np.testing.assert_array_equal(a[0],np.arange(50));np.testing.assert_array_equal(a[1],np.r_[np.arange(73,104),np.arange(19)])
    def test_adam(self):
        rng=np.random.default_rng(19);x=rng.normal(size=(17,4));w=rng.uniform(.1,2,len(x));w[0]=0
        params={'encoder_weight':rng.normal(size=(4,2)),'encoder_bias':rng.normal(size=2), 'decoder_weight':rng.normal(size=(2,4)), 'decoder_bias':rng.normal(size=4)}
        for lam in [0,.1,1]:
            cfg=SimpleNamespace(radius_epsilon=1e-8,uniformity_weight=lam,temperature=2.,gradient_clip=10.,learning_rate=.003)
            t=GPUTrainer(x,w,params,cfg,device='cpu');p={k:torch.tensor(v,requires_grad=True) for k,v in params.items()};opt=torch.optim.Adam(list(p.values()),lr=cfg.learning_rate)
            for batch in [np.arange(17),np.arange(1,13),np.arange(17)]:
                y=torch.tensor(x[batch]);v=torch.tensor(w[batch]);v=v/v.sum();u=y@p['encoder_weight']+p['encoder_bias'];z=u/torch.linalg.vector_norm(u,dim=1,keepdim=True);r=z@p['decoder_weight']+p['decoder_bias']-y
                loss=(v[:,None]*r.square()).sum()/y.shape[1]
                if lam:
                    i,j=torch.triu_indices(len(y),len(y),offset=1);ww=v[i]*v[j];loss=loss+lam*torch.log((ww*torch.exp(-cfg.temperature*(z[i]-z[j]).square().sum(1))).sum()/ww.sum())
                opt.zero_grad();loss.backward();torch.nn.utils.clip_grad_norm_(list(p.values()),cfg.gradient_clip);opt.step();t.epoch([batch])
                for k,val in t.parameters().items():np.testing.assert_allclose(val,p[k].detach().numpy(),atol=1e-11,rtol=1e-11)
if __name__=='__main__':unittest.main()
