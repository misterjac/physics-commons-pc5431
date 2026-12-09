"""Replay the published first Markov chain after its 100,000-entry burn-in."""
import argparse
import hashlib
import io
from pathlib import Path
import shutil
import tempfile
from zipfile import ZipFile

import h5py
import numpy as np
from scipy.io import loadmat


def singlet_block(r):
    a,c,b,d = r[...,::2,::2],r[...,::2,1::2],r[...,1::2,::2],r[...,1::2,1::2]
    def product(x,y):
        return np.einsum('...ij,...kl->...ikjl',x,y).reshape(*x.shape[:-2],4,4)
    return (product(a,d)+product(d,a)-product(b,c)-product(c,b))/2


def partial_transpose(r):
    return r.reshape(*r.shape[:-2],2,2,2,2).swapaxes(-3,-1).reshape(r.shape)


def run_chain(file):
    burn, step = 100000, 8400
    data = []
    with h5py.File(file) as h:
        rho = h['rec_rho']
        assert rho.shape == (6,1000000,4,4)
        for start in range(burn,rho.shape[1],step):
            raw = rho[0,start:min(start+step,rho.shape[1])]
            r = (raw['real']+1j*raw['imag']).swapaxes(-1,-2) # MATLAB stores the matrix indices reversed in HDF5
            out = singlet_block(r)
            success = out.trace(axis1=-1,axis2=-2).real
            lower = np.linalg.eigvalsh(partial_transpose(out))[:,0]/success
            data.append(np.column_stack((success,lower)))
    values = np.concatenate(data)
    for i,tag in enumerate(('photon singlet probability','conditional electron smallest PPT eigenvalue')):
        q = np.quantile(values[:,i],[.025,.5,.975])
        print(f'{tag}: 2.5%, median, 97.5% = {q[0]:.8f}, {q[1]:.8f}, {q[2]:.8f}')
    m = values[:,1]
    print(f'negative electron PPT entries: {np.count_nonzero(m<0)} of {len(m)}; minimum {np.min(m):.8f}')
    print('negative proportions in nine contiguous blocks:', ' '.join(f'{(b<0).mean():.6f}' for b in np.array_split(m,9)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('zip',type=Path)
    parser.add_argument('--extracted-chain',type=Path)
    args = parser.parse_args()
    digest = hashlib.md5()
    with args.zip.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):
            digest.update(chunk)
    assert digest.hexdigest() == '92610782b5675ac89394f941f199ff03'
    with ZipFile(args.zip) as z:
        rho = loadmat(io.BytesIO(z.read('Data/Figure4a_rho_avg.mat')))['rho']
        out = singlet_block(rho)
        print(f'posterior mean: p={np.trace(out).real:.8f}, min conditional PPT={np.linalg.eigvalsh(partial_transpose(out))[0]/np.trace(out).real:.8f}')
        if args.extracted_chain:
            run_chain(args.extracted_chain)
        else:
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)/'chain.mat'
                with z.open('Data/Figure4_Bayesian_rec_chain.mat') as f, path.open('wb') as dest:
                    shutil.copyfileobj(f,dest,1024*1024)
                run_chain(path)


if __name__ == '__main__':
    main()
