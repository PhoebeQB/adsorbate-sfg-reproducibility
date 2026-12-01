from pathlib import Path
import json
import numpy as np
from scipy.special import wofz
from scipy.optimize import least_squares
IR_CENTRE, IR_WIDTH, REF = 2090., 200., 2083.5
def gate_fields(freq, centres, weights, fwhm):
    # The paper convolves the susceptibility with the upconversion FIELD.
    # Taking a transform-limited Gaussian at each end of its reported
    # intensity-bandwidth range gives sigma_field = FWHM_I / (2 sqrt(ln 2)).
    sigma = fwhm/(2*np.sqrt(np.log(2)))
    resonant = np.zeros(len(freq),complex)
    for centre,weight in zip(centres,weights):
        z = (freq-centre)/(np.sqrt(2)*sigma)
        resonant -= 1j*weight*np.sqrt(np.pi/2)*wofz(z)/sigma
    # Preserve the laser envelope on the laboratory frequency axis.
    ir_sigma = IR_WIDTH/(2*np.sqrt(np.log(2)))
    total = np.hypot(ir_sigma,sigma)
    nonres = (ir_sigma/total)*np.exp(-.5*((freq-IR_CENTRE)/total)**2)
    return resonant,nonres

def homodyne(freq,centres,weights,fwhm,params):
    res,nr = gate_fields(freq,centres,weights,fwhm)
    a,re,im = params
    return np.abs(a*res+(re+1j*im)*nr)**2

def fit_display(x,y,centres,weights,fwhm):
    strongest = centres[np.argmax(np.abs(weights))]
    shifted = centres+REF-strongest
    res,nr = gate_fields(x,shifted,weights,fwhm)
    def cost(p):
        a,re,im = p
        return abs(a*res+(re+1j*im)*nr)**2-y
    trials = [least_squares(cost,[1,.3*np.cos(phi),.3*np.sin(phi)],
                            bounds=([0,-np.inf,-np.inf],[np.inf]*3),
                            ftol=1e-13,xtol=1e-13,gtol=1e-13) for phi in np.arange(8)*np.pi/4]
    best = min((t for t in trials if t.success),key=lambda t:t.cost)
    return best.x, np.sqrt(np.mean(best.fun**2))

def check():
    folder=Path(__file__).resolve().parents[1]/'data/co'
    data=np.loadtxt(folder/'optical-profiles.csv',delimiter=',',skiprows=1)
    fits=json.loads((folder/'optics.json').read_text())
    col=1
    for label in ('original','corrected'):
        rows=fits[label]['transitions']
        centers=np.array([r['wavenumber_cm1'] for r in rows])
        weights=np.array([r['mu_alpha_product_au']*r['lower_minus_upper_population'] for r in rows])
        weights/=max(abs(weights))
        for gate in fits[label]['gates']:
            curve=homodyne(data[:,0],centers,weights,gate['visible_FWHM_cm1'],gate['resonant_scale_NR_real_NR_imag'])
            np.testing.assert_allclose(curve,data[:,col],atol=2e-6,rtol=1e-7)
            col+=1
    print('CO optical profiles verified on both visible bandwidths.')

if __name__=='__main__':
    check()
