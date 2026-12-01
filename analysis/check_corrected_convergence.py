"""Recover corrected CH3/Pt peak positions and CO/Pt radial-grid checks from the supplied data."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal

from check_bands import peak
from spectral_response import FREQ, convolve_intensity, infrared_and_complex_response, sfg_response
from vibrational_dvr import _kinetic_prefactor_eV_A2, EV_TO_CM1

DATA = Path(__file__).resolve().parents[1]/"data"
CHECKS = DATA/"supplement"


def methyl():
    histories = pd.read_csv(CHECKS/"corrected-response-history.csv")
    reference = pd.read_csv(CHECKS/"corrected-response-convergence.csv")
    curves = pd.read_csv(CHECKS/"corrected-response-profiles.csv")
    strong, weak = (2850, 2960), (2725, 2840)
    for row in reference.itertuples():
        end = round(row.time_ps*1000)
        segment = histories[histories.time_fs <= end]
        assert segment.time_fs.iloc[-1] == end
        chi, bands = infrared_and_complex_response(segment.time_fs.to_numpy(),
            segment[f"W{row.states}_corrected_gibbs_linear"].to_numpy())
        ir = bands["ir_gaussian4"]
        a, b = peak(FREQ, ir, strong), peak(FREQ, ir, weak)
        sfg = peak(FREQ, abs(chi)**2, strong)
        np.testing.assert_allclose([sfg, a, b, a-b], [row.sfg_stretch_cm1,row.ir_stretch_cm1,
            row.ir_overtone_cm1,row.ir_spacing_cm1], atol=.025,rtol=0)
        mask = (FREQ >= strong[0]) & (FREQ <= strong[1])
        stored = curves[f"ir_{row.states}_{row.time_ps:g}ps"]
        np.testing.assert_allclose(np.interp(curves.wavenumber_cm1, FREQ, ir/ir[mask].max()),
                                   stored,atol=1.e-9,rtol=0)
        print(f"CH3/Pt: {row.states} states, {row.time_ps:g} ps, infrared spacing {a-b:.2f} cm^-1")

    # Use the same amplitude normalization, complex background and instrument as Figure 1.
    optics = json.loads((DATA/"methyl/corrected-optics.json").read_text())
    fit = optics["calibration"]
    axis = np.linspace(2600., 3100., 25001)
    records = histories.to_records(index=False)
    for states, ps, expected in [(159, 10, 2890.90), (191, 8, 2890.56),
                                 (191, 10, 2890.44), (191, 10.58, 2890.42)]:
        field = f"W{states}_corrected_gibbs_linear"
        z = sfg_response(records, field, ps, axis) / fit["chi_norm"]
        a, b, c, offset = fit["coefficients"]
        intensity = convolve_intensity(a*abs(z)**2+b*z.real+c*z.imag, axis,
                                       optics["assumed_IR_FWHM_cm1"]) + offset
        display_peak = peak(axis, intensity, strong)
        np.testing.assert_allclose(display_peak, expected, atol=.005, rtol=0)
        print(f"CH3/Pt: {states} states, {ps:g} ps, SFG intensity maximum {display_peak:.2f} cm^-1")

    short = pd.read_csv(CHECKS/"corrected-response-steps-191.csv")
    np.testing.assert_array_equal(short.time_fs, np.arange(65))
    for coarse, fine, expected in [("dt1", "dt05", .06471), ("dt05", "dt025", .01570)]:
        responses = {step: short[[step+"_plus", step+"_minus"]].mean(axis=1).to_numpy()
                     for step in (coarse, fine)}
        relative = 100 * np.linalg.norm(responses[coarse]-responses[fine])/np.linalg.norm(responses[fine])
        np.testing.assert_allclose(relative, expected, atol=.000005, rtol=0)
        print(f"CH3/Pt: 191 states, 64 fs, {coarse} vs {fine}: {relative:.5f}% relative RMS")

    long = pd.read_csv(CHECKS/"corrected-response-steps-8ps.csv")
    np.testing.assert_array_equal(long.time_fs, np.arange(8001))
    np.testing.assert_allclose(long.archive_1fs, records["W191_corrected_gibbs_linear"][:8001],
                               atol=1.e-12, rtol=0)
    fine = long[["dt05_plus", "dt05_minus"]].mean(axis=1).to_numpy()
    positions = []
    for response in (long.archive_1fs.to_numpy(), fine):
        _, bands = infrared_and_complex_response(long.time_fs.to_numpy(), response)
        ir = bands["ir_gaussian4"]
        a, b = peak(FREQ, ir, strong), peak(FREQ, ir, weak)
        positions.append([a, b, a-b])
    shifts = np.subtract(*positions[::-1])
    np.testing.assert_allclose(shifts, [.043, .058, -.015], atol=.002, rtol=0)
    print("CH3/Pt: 191 states, 8 ps, 1 to 0.5 fs IR shifts (cm^-1):", shifts)


def co():
    raw = pd.read_csv(DATA/"co/potentials.csv")
    v = CubicSpline(raw.bond_A,raw.surface_revised_eV,extrapolate=False)
    model = json.loads((DATA/"co/model.json").read_text())
    checks = json.loads((CHECKS/"corrected-static-convergence.json").read_text())["co_fixed_atop"]
    lo,hi = raw.bond_A.iloc[[0,-1]]
    for row in checks["finite_difference"]:
        trim = row["trim_each_boundary_A"]
        gaps = []
        for count in row["nodes"]:
            x = np.linspace(lo+trim,hi-trim,count)
            k = _kinetic_prefactor_eV_A2(model["reduced_mass_u"])/(x[1]-x[0])**2
            e = eigh_tridiagonal(2*k+v(x[1:-1]),np.full(count-3,-k),
                                 eigvals_only=True,select="i",select_range=(0,1))
            gaps.append((e[1]-e[0])*EV_TO_CM1)
        np.testing.assert_allclose(gaps,row["gaps_cm1"],atol=2.e-6,rtol=0)
        print(f"CO/Pt: endpoints trimmed by {trim:.2f} angstrom, extrapolated fundamental "
              f"{gaps[-1]+(gaps[-1]-gaps[-2])/3:.5f} cm^-1")


if __name__ == "__main__":
    methyl()
    co()
