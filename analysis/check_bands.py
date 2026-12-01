"""Verify the measured comparison, time-domain spectral transform, and fixed-site CO eigenvalues."""
from pathlib import Path
import json
import numpy as np
from scipy.interpolate import CubicSpline
from spectral_response import infrared_and_complex_response, sfg_response, convolve_intensity, FREQ
from vibrational_dvr import solve_conditional_pes_sinc_dvr
from methyl_delta import surface_correction

DATA = Path(__file__).resolve().parents[1] / 'data'
def load(path):
    return json.loads(path.read_text(encoding='utf-8'))

def peak(axis, intensity, bounds):
    inside = np.flatnonzero((axis >= bounds[0]) & (axis <= bounds[1]))
    k = inside[np.argmax(intensity[inside])]
    assert inside[0] < k < inside[-1]
    left, mid, right = intensity[k-1:k+2]
    return axis[k] + (axis[k+1]-axis[k])*(left-right)/(2*(left-2*mid+right))

def methyl():
    folder = DATA / 'methyl'
    response = np.genfromtxt(folder/'response-10ps.csv', delimiter=',', names=True)
    infrared = np.genfromtxt(folder/'infrared.csv', delimiter=',', names=True)
    measured = load(folder/'measured-sfg.json')['best_single_pole']
    xy = np.loadtxt(folder/'experiment.csv',delimiter=',',skiprows=1)
    dx = xy[:,0]-measured['pole_position_cm1']
    b0,b1,b2=measured['linear_coefficients']
    fitted=(b0+(b1*dx+b2)/(dx**2+measured['pole_hwhm_cm1']**2))/measured['peak_height']
    np.testing.assert_allclose(xy[:,1],fitted,atol=1e-6)
    for case, strong, weak, target in (
        ('original',(2770,2875),(2610,2735),(2827.56,2826.08,2664.17,161.91)),
        ('corrected',(2850,2960),(2725,2840),(2899.39,2898.50,2770.03,128.47))):
        name=f'W191_{case}_gibbs_linear'
        axis = np.linspace(2600,3100,25001)
        chi = sfg_response(response,name,10,axis)
        sf_peak = peak(axis,abs(chi)**2,strong)
        optics=load(folder/f'{case}-optics.json')
        fit=optics['calibration']
        z=chi/fit['chi_norm']
        cs=fit['coefficients']
        intensity=(sum(c*convolve_intensity(term,axis,optics['assumed_IR_FWHM_cm1'])
                       for c,term in zip(cs[:3],[abs(z)**2,z.real,z.imag]))+cs[3])/measured['peak_height']
        stored=np.loadtxt(folder/f'quantum_{case}.csv',delimiter=',',skiprows=1)
        np.testing.assert_allclose(stored[:,0],axis,atol=1e-8,rtol=0)
        np.testing.assert_allclose(stored[:,1],intensity,atol=3e-8,rtol=0)
        _, spectra = infrared_and_complex_response(response['time_fs'],response[name])
        ir=spectra['ir_gaussian4']
        check=infrared[f'{case}_ir_gaussian4']
        np.testing.assert_allclose(check/check.max(),ir/ir.max(),atol=2e-7,rtol=0)
        first,second = peak(FREQ,ir,strong),peak(FREQ,ir,weak)
        result=np.array([sf_peak,first,second,first-second])
        np.testing.assert_allclose(result,target,atol=.035,rtol=0)
        print(f'CH3 {case}: resonant SFG {sf_peak:.2f}, IR stretch {first:.2f}, overtone {second:.2f}, separation {first-second:.2f} cm^-1')
    params=load(folder/'gas-pbe/parameters.json')
    example=np.array(load(folder/'gas-pbe/electronic-samples.json')['grid'][0]['xyz_A'])
    np.testing.assert_allclose(surface_correction(example,0.,params),surface_correction(example[[0,2,3,1]],0.,params),atol=1e-12)

def co():
    folder=DATA/'co'
    table=np.genfromtxt(folder/'potentials.csv',delimiter=',',names=True)
    model=load(folder/'model.json')
    np.testing.assert_allclose(table['surface_revised_eV']-table['surface_pbe_eV'],table['delta_eV'],atol=2e-11)
    grid=np.linspace(*model['common_domain_A'],321)
    for col,target in [('surface_pbe_eV',2013.54375),('surface_revised_eV',2082.64657)]:
        potential=CubicSpline(table['bond_A'],table[col])(grid)
        gap=solve_conditional_pes_sinc_dvr(grid,potential,reduced_mass_amu=model['reduced_mass_u'],state_count=3,edge_points=5).fundamental_cm1
        np.testing.assert_allclose(gap,target,atol=.015,rtol=0)
        print(f'CO {col}: fixed-atop fundamental {gap:.3f} cm^-1')

if __name__=='__main__':
    methyl()
    co()
