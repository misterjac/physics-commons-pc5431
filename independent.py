"""Direct four-qubit contraction, spin-flip normal form, and independent numerical thresholds."""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq


def output(r, effect):
    joint=np.kron(r,r).reshape([2]*8).transpose(0,2,1,3,4,6,5,7).reshape(4,4,4,4)
    return np.einsum('ipjq,qp->ij',joint,effect)


def pt(r): return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)


def normal_purity(r):
    y=np.array([[0,-1j],[1j,0]]);yy=np.kron(y,y)
    root=np.sqrt(np.maximum(np.linalg.eigvals(r@yy@r.conj()@yy).real,0))
    return np.sum(root**2)/np.sum(root)**2


def main():
    d=json.loads(Path(__file__).with_name('mean.json').read_text())
    r=(np.array(d['real'])+1j*np.array(d['imag']))/d['scale']
    m=np.array([0,1,-1,0])/np.sqrt(2);sing=np.outer(m,m)
    plus=np.array([1,0,0,1])/np.sqrt(2);bell=np.outer(plus,plus)
    def gap(a,e=sing):return eigvalsh(pt(output(a,e)))[0]
    print(f'normal-form Bell purity {normal_purity(r):.9f}, singlet success {np.trace(output(r,sing)).real:.9f}')
    assert gap(r)>0 and normal_purity(r)<.5 and eigvalsh(pt(r))[0]<0
    xc=brentq(lambda w:gap((1-w)*r+w*bell),0,1)
    assert abs(normal_purity((1-xc)*r+xc*bell)-.5)<2e-10
    print(f'critical Bell admixture {xc:.9f}, confirmed by spin-flip normal form')
    rng=np.random.default_rng(5431);checked=0
    for _ in range(500):
        x=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));a=x@x.conj().T;a/=np.trace(a)
        n=normal_purity(a);neg=gap(a)<0
        assert neg==(n>.5)
        if not neg:
            h=rng.normal(size=4)+1j*rng.normal(size=4);h/=np.linalg.norm(h)
            assert gap(a,np.outer(h,h.conj()))>=-1e-12
        checked+=1
    print(f'{checked} random full-rank links agree under direct singlet contraction and spin-flip criterion')


if __name__=='__main__':main()
