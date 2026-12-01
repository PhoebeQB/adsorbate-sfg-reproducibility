"""Fourier and optical conventions used for the two methyl experiments."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import ZoomFFT

C_CM_FS = 2.99792458e-5
FREQ = np.arange(2300., 3500.01, .05)

def infrared_and_complex_response(t, response):
    dt = t[1] - t[0]
    np.testing.assert_allclose(np.diff(t), dt, rtol=0, atol=1e-9)
    assert t[0] == 0 and len(t) > 2 and dt > 0 and np.isfinite(response).all()
    n = 2**20
    assert len(t) < n and 0.5 / dt / C_CM_FS > FREQ[-1]
    windowed = response * (.5 + .5*np.cos(np.pi*t/t[-1]))
    windowed[[0, -1]] *= .5
    chi = dt * np.fft.rfft(windowed, n=n)
    axis = np.fft.rfftfreq(n, dt) / C_CM_FS
    assert np.all(np.diff(axis) > 0)
    chi_grid = np.interp(FREQ, axis, chi)
    # Same optical-path convention as check_projected_ir_resolution.py.
    absorption = -axis * chi.imag
    path = dt * C_CM_FS * np.minimum(np.arange(n), n-np.arange(n))
    corr = np.fft.irfft(absorption, n=n)
    sigma = 4. / (2*np.sqrt(2*np.log(2)))
    kernels = {"ir_gaussian4": np.exp(-2*np.pi**2*sigma**2*path**2),
               "ir_sinc2_4": np.maximum(1-path/(2*.442946470689452/4), 0)}
    profiles = {"ir_native": np.interp(FREQ, axis, absorption)}
    for name, kernel in kernels.items():
        broadened = np.fft.rfft(corr*kernel).real
        profiles[name] = np.interp(FREQ, axis, broadened)
    return chi_grid, profiles
def sfg_response(history, name, window_ps, axis):
    t = history["time_fs"]
    end_fs = round(window_ps*1000)
    if abs(end_fs-window_ps*1000)>1.e-8:
        raise ValueError("The requested window must end on a recorded 1 fs sample.")
    keep = t <= end_fs
    t = t[keep]
    assert t[0] == 0 and t[-1] == end_fs and np.all(np.diff(t) == 1)
    taper = (1 + np.cos(np.pi*t/t[-1]))/2
    taper[[0, -1]] *= .5
    fft = ZoomFFT(len(t), C_CM_FS*axis[[0,-1]], len(axis), fs=1, endpoint=True)
    return fft(taper*history[name][keep])
def convolve_intensity(y, frequency, fwhm):
    """Convolve intensity, preserving constant backgrounds; FWHM is explicit."""
    x = np.asarray(frequency, float)
    dx = np.diff(x)
    assert len(x) > 2 and np.all(dx > 0) and np.allclose(dx, dx[0], rtol=1e-9, atol=1e-10)
    assert fwhm >= 0 and np.isfinite(y).all()
    sigma = float(fwhm) / (2 * np.sqrt(2 * np.log(2)))
    return np.array(y, copy=True) if sigma == 0 else gaussian_filter1d(y, sigma / dx[0], mode='nearest', truncate=8.)
