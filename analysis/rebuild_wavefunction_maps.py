"""Map an archived six-mode coupling, its finite gap shift and resolved overtone strengths."""
import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial.hermite_e import hermegauss, hermevander


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data/methyl'
OUTPUT = ROOT/'figures/recomputed-stretch-bend-maps.npz'
CM_PER_EV = 8065.544005

def polynomials(x, n):
    return hermevander(x, n-1) / np.sqrt([float(math.factorial(i)) for i in range(n)])


def node_basis(n):
    x, w = hermegauss(n)
    return polynomials(x, n) * np.sqrt(w / np.sqrt(2*np.pi))[:, None]


def marginal(vector, shape, grid):
    # Spectator DVRs are orthonormal. Only the two displayed coordinates require interpolation.
    amps = vector.reshape(shape).transpose(0, 4, 1, 2, 3, 5).reshape(shape[0]*shape[4], -1)
    reduced = (amps @ amps.conj().T).reshape(shape[0],shape[4],shape[0],shape[4])
    def phi(x, n):
        return (polynomials(x,n)*np.exp(-x[:,None]**2/4)/(2*np.pi)**.25) @ node_basis(n).T
    def evaluate(x, y):
        u, v = phi(x,shape[0]), phi(y,shape[4])
        return np.einsum('xi,yj,ijkl,xk,yl->xy',u,v,reduced,u,v,optimize=True).real
    density = evaluate(grid,grid)
    xa,wa=hermegauss(shape[0])
    xb,wb=hermegauss(shape[4])
    quadrature=np.outer(wa*np.exp(xa**2/2),wb*np.exp(xb**2/2))
    np.testing.assert_allclose(evaluate(xa,xb)*quadrature,
                               (abs(amps)**2).sum(axis=1).reshape(shape[0],shape[4]),atol=2e-12,rtol=0)
    np.testing.assert_allclose(np.trapezoid(np.trapezoid(density,x=grid,axis=1),x=grid),1,atol=2e-7,rtol=0)
    assert density.min()>-1e-12
    return density


def parent_pair_field(vectors, shape, potential):
    # Embed only the two asymmetric bends in the nine-node potential quadrature.
    # The symmetric stretch already uses nine nodes. All spectators are traced.
    def active(vector):
        data=vector.reshape(shape).transpose(0,4,5,1,2,3).reshape(shape[0],shape[4],shape[5],-1)
        t=node_basis(9)[:,:shape[4]] @ node_basis(shape[4]).T
        return np.einsum('jb,kc,abcs->ajks',t,t,data,optimize=True)
    off,on=map(active,vectors)
    overlap=np.vdot(off,on)
    np.testing.assert_allclose(overlap,np.vdot(*vectors),atol=2e-12,rtol=0)
    mixed=np.einsum('ajks,ajks->ajk',off.conj(),on,optimize=True)/overlap
    return (potential*mixed.real).sum(axis=2)*CM_PER_EV


def main():
    OUTPUT.parent.mkdir(exist_ok=True)
    expected=json.loads((DATA/'endpoint-energies.json').read_text())
    band=json.loads((DATA/'coupling.json').read_text())['A_coordinate_overtone_band']
    with np.load(DATA/'matched-states.npz') as archive:
        on,off,shape,potential=(archive[k] for k in ('on','off','levels','pair_eV'))
        shape=tuple(shape)
    q=hermegauss(9)[0]
    assert shape==(9,9,9,8,8,8) and q[4]==0
    grid=np.linspace(-9,9,181)
    fields={}
    for name,k in [('ground',0),('bright',-1)]:
        fields[name]=marginal(on[:,k],shape,grid)
        field=parent_pair_field((off[:,k],on[:,k]),shape,potential)
        target=expected[name]
        np.testing.assert_allclose(field.sum(),target,atol=1e-7,rtol=0)
        fields[name+'_energy_grid']=field
    fields['gap_grid']=fields['bright_energy_grid']-fields['ground_energy_grid']
    np.testing.assert_allclose(fields['gap_grid'].sum(),expected['gap'],atol=1e-7,rtol=0)
    for name,vectors in [('off',off),('on',on)]:
        strengths=band[name]['individual']
        weighted=sum(weight*marginal(vectors[:,i],shape,grid) for i,weight in enumerate(strengths,1))
        np.testing.assert_allclose(np.trapezoid(np.trapezoid(weighted,x=grid,axis=1),x=grid),
                                   band[name]['summed'],atol=2e-8,rtol=0)
        fields['overtone_'+name]=weighted
    np.savez_compressed(OUTPUT,grid=grid,nodes=q,pair_slice_meV=1000*potential[:,:,4],
                        optical_sums=[band[name]['summed'] for name in ['off','on']],**fields)
    with np.load(ROOT/'data/supplement/stretch-bend-coordinate-maps.npz') as archived, np.load(OUTPUT) as rebuilt:
        for key in archived.files:
            np.testing.assert_allclose(rebuilt[key],archived[key],atol=1e-8)
    print('Finite gap shift (cm-1)',float(fields['gap_grid'].sum()))
    print('Per-node gap contribution range',fields['gap_grid'].min(),fields['gap_grid'].max())
    print('Optical density maxima',fields['overtone_off'].max(),fields['overtone_on'].max())


if __name__=='__main__':
    main()
