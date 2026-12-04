"""Draw the paired 10 ps methyl spectra on the original 200 K environment histories."""
import argparse
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

import adsorbate_figure_style as theme


def save(fig, target):
    for fmt in ("png", "pdf"):
        fig.savefig(target.with_suffix("." + fmt), dpi=350)
    plt.close(fig)


def scale_displayed_intensity(values, mask):
    """Set the minimum and maximum of the visible samples to zero and one."""
    visible = values[mask]
    if not visible.size or not np.all(np.isfinite(visible)):
        raise ValueError("Expected finite intensities in the Figure 3 display window")
    low, high = float(visible.min()), float(visible.max())
    if high <= low:
        raise ValueError("Cannot scale a constant spectrum")
    return (values - low) / (high - low), {"minimum": low, "maximum": high}


def peak_top(x, curve, limits):
    """Refine the sampled maximum by a parabola through its three nearest points."""
    indices = np.flatnonzero((x >= limits[0]) & (x <= limits[1]))
    i = indices[np.argmax(curve[indices])]
    if i in (indices[0], indices[-1]):
        raise ValueError(f"No interior peak in {limits}")
    a, b, c = np.polyfit(x[i-1:i+2] - x[i], curve[i-1:i+2], 2)
    dx = -b / (2 * a)
    return x[i] + dx, c + b * dx + a * dx**2


def draw_peak_pair(both, weak, x, curve, name, color):
    bend = peak_top(x, curve, (2600, 2800))
    stretch = peak_top(x, curve, (2800, 2960))
    for (wave, height), marker in ((bend, 'o'), (stretch, 'D')):
        both.plot(wave, height, marker=marker, ms=4.3, mfc='white', mec=color, mew=.95, zorder=5)
    weak.plot(bend[0], 100*bend[1], marker='o', ms=4.6, mfc='white', mec=color, mew=1, zorder=5)
    weak.annotate(f'{bend[0]:.1f}', xy=(bend[0],100*bend[1]), xytext=(0,9),
                  textcoords='offset points', ha='center', color=color, fontsize=8)
    if name == 'corrected':
        for peak, label, offset in ((bend, r'$2\delta(\mathrm{E})$', (-20,18)),
                                    (stretch, r'$\nu(\mathrm{A}_1)$'+'\n'+f'{stretch[0]:.1f}', (16,-21))):
            both.annotate(label, peak, xytext=offset, textcoords='offset points',
                          ha='center', fontsize=8, color=color,
                          arrowprops=dict(arrowstyle='-', color=color, lw=.65, shrinkB=3))
    else:
        both.annotate(f'{stretch[0]:.1f}', stretch, xytext=(-5,-10), textcoords='offset points',
                      ha='right', color=color, fontsize=8)
    y = 1.18 if name == 'original' else 1.44
    both.plot([bend[0], stretch[0]], [y, y], lw=.8, color=color, solid_capstyle='butt')
    both.plot([bend[0], stretch[0]], [y, y], ls='none', marker='|', ms=5, color=color)
    both.text((bend[0] + stretch[0])/2, y+.025, f'{stretch[0]-bend[0]:.1f}' + r' cm$^{-1}$',
              ha='center', va='bottom', fontsize=8, color=color)


def intensity_terms(x, z, fwhm):
    """Terms of the scanned-IR intensity after the instrument convolution."""
    sigma = fwhm / np.sqrt(8 * np.log(2)) / (x[1] - x[0])
    radius = int(np.ceil(5 * sigma))
    kernel = np.exp(-0.5 * (np.arange(-radius, radius + 1) / sigma) ** 2)
    kernel /= kernel.sum()
    terms = [np.abs(z) ** 2, z.real, z.imag, np.ones_like(x)]
    return np.stack([np.convolve(np.pad(t, radius, mode="edge"), kernel, mode="valid")
                     for t in terms], axis=1)


def coherent_fit(x, responses, measurement, bandwidth):
    """Profile a common optical scale and complex background on the original axes."""
    markers = np.asarray(measurement["wavenumbers_cm1"])
    counts = np.asarray(measurement["normalized_counts"])
    norm = max(np.abs(z).max() for z in responses.values())
    full = {name: intensity_terms(x, z / norm, bandwidth) for name, z in responses.items()}
    sampled = {name: np.column_stack([np.interp(markers, x, t) for t in basis.T])
               for name, basis in full.items()}
    basis = np.vstack(list(sampled.values()))
    target = np.tile(counts, len(responses))
    # With the resonant prefactor real and positive, the remaining complex
    # amplitude has two angles. For each angle pair the intensity scale is linear.
    angles = np.linspace(0, np.pi / 2, 41)
    phases = np.linspace(-np.pi, np.pi, 81)
    dtheta, dphi = angles[1] - angles[0], phases[1] - phases[0]
    for _ in range(6):
        theta, phi = np.meshgrid(angles, phases, indexing="ij")
        a = np.cos(theta.ravel())
        b = np.sin(theta.ravel()) * np.exp(1j * phi.ravel())
        terms = np.stack([a*a, 2*a*b.real, 2*a*b.imag, np.abs(b)**2])
        predictions = basis @ terms
        scale = np.maximum(0, target @ predictions / (predictions**2).sum(axis=0))
        mse = np.mean((predictions * scale - target[:, None])**2, axis=0)
        k = int(np.argmin(mse))
        t, p = theta.ravel()[k], phi.ravel()[k]
        coeffs = scale[k] * terms[:, k]
        amp = float(np.sqrt(scale[k]) * a[k])
        background = np.sqrt(scale[k]) * b[k]
        angles = np.linspace(max(0, t - dtheta), min(np.pi / 2, t + dtheta), 11)
        phases = np.linspace(p - dphi, p + dphi, 11)
        dtheta, dphi = angles[1] - angles[0], phases[1] - phases[0]
    fit = {"assumed_instrument_gaussian_fwhm_cm1": bandwidth,
           "markers": len(markers), "frequency_shift_cm1": 0.0,
           "common_chi_normalization": float(norm), "common_resonant_amplitude": amp,
           "background_real": float(background.real), "background_imag": float(background.imag),
           "flat_intensity_rms": float(counts.std()),
           "rms_on_digitized_ordinate": {name: float(np.mean((m @ coeffs-counts)**2)**0.5)
                                        for name, m in sampled.items()}}
    curves = {name: matrix @ coeffs for name, matrix in full.items()}
    assert all(np.min(values) > -1e-12 for values in curves.values())
    return curves, fit


def plot(source, measurement, out):
    out.mkdir(parents=True, exist_ok=True)
    with (source / "rotation-repair.json").open(encoding="utf-8") as handle:
        repair = json.load(handle)
    assert repair["end_fs_from_exact_tail"] == 10000 and repair["started_from_fresh_Gibbs"]
    summary = json.loads((source / "summary.json").read_text(encoding="utf-8"))
    assert summary["window"] == 10000 and summary["dimensions"] == [191]
    assert summary["same_Gibbs_preparation_columns"] == ["W191_original_gibbs_linear","W191_corrected_gibbs_linear"]
    spec = np.genfromtxt(source / "spectrum-10000fs.csv", delimiter=",", names=True)
    x = spec["frequency_cm1"]
    sigma = 4 / np.sqrt(8*np.log(2)) / (x[1]-x[0])
    radius = int(4*sigma + .5)
    kernel = np.exp(-.5*(np.arange(-radius,radius+1)/sigma)**2)
    kernel /= kernel.sum()
    data = {"wavenumber_cm1": x}
    exp = json.loads(measurement.read_text(encoding="utf-8"))
    names = ("original", "corrected")
    responses = {name: spec[name + "_gibbs_linear_real"] + 1j*spec[name + "_gibbs_linear_imag"]
                 for name in names}
    observed, fit7 = coherent_fit(x, responses, exp, 7.0)
    wide, fit12 = coherent_fit(x, responses, exp, 12.0)
    fit_report = {"measurement": "Marsh et al., Fig. 2, 300 K preparation followed by cooling",
                  "model": "Gaussian intensity convolution of |a chi + B|^2, shared a and B for both potentials; arbitrary digitized ordinate",
                  "frequency_axis": "native during both calibration and display",
                  "primary": fit7, "bandwidth_sensitivity": fit12}
    sfg_limits = (2700, 3000)
    shown = (x >= sfg_limits[0]) & (x <= sfg_limits[1])
    normalization = {"display_window_cm1": sfg_limits, "formula": "(I - min) / (max - min)",
                     "extrema_before_display_scaling": {}}
    extrema = normalization["extrema_before_display_scaling"]
    theme.apply_style()
    sfg, ax = plt.subplots(figsize=(6.65, 2.55))
    sfg.subplots_adjust(left=.12, right=.976, top=.95, bottom=.22)
    infrared, (both, weak) = plt.subplots(1, 2, figsize=(7.05, 2.9))
    infrared.subplots_adjust(left=.095, right=.978, top=.81, bottom=.20, wspace=.38)
    for name, color in (("original", theme.ORIGINAL), ("corrected", theme.CORRECTED)):
        chi = responses[name]
        intensity = np.abs(chi)**2
        intensity /= intensity.max()
        abs_ir = np.convolve(np.pad(-x*chi.imag,(radius,radius),mode="edge"),kernel,mode="valid")
        abs_ir = abs_ir / abs_ir.max()
        data[name+"_sfg_resonant"] = intensity
        for fwhm, curves in ((7, observed), (12, wide)):
            data[f"{name}_sfg_nr_{fwhm}_before_display_normalization"] = curves[name]
        displayed, extrema[name] = scale_displayed_intensity(observed[name], shown)
        data[name+"_sfg"] = displayed
        data[name+"_ir"] = abs_ir
        ax.plot(x[shown], displayed[shown], color=color, label=name.capitalize() + " potential")
        overview = (x >= 2580) & (x <= 2970)
        zoom = (x >= 2590) & (x <= 2808)
        both.plot(x[overview], abs_ir[overview], color=color, label=name.capitalize())
        weak.plot(x[zoom], 100*abs_ir[zoom], color=color)
        draw_peak_pair(both, weak, x, abs_ir, name, color)
    markers = np.asarray(exp["wavenumbers_cm1"])
    counts = np.asarray(exp["normalized_counts"])
    assert markers.shape == counts.shape == (27,) and np.all(np.diff(markers) > 0)
    visible_markers = (markers >= sfg_limits[0]) & (markers <= sfg_limits[1])
    displayed_counts, extrema["experiment"] = scale_displayed_intensity(counts, visible_markers)
    ax.scatter(markers[visible_markers], displayed_counts[visible_markers], s=17, facecolor="white", edgecolor=theme.MEASURED,
               linewidth=.95, label="Marsh et al.", zorder=5)
    pole = exp["best_single_pole"]
    inside_scan = shown & (x >= markers[0]) & (x <= markers[-1])
    detuning = x[inside_scan] - pole["pole_position_cm1"]
    c, u, v = pole["linear_coefficients"]
    fitted_counts = c + (u * detuning + v) / (detuning**2 + pole["pole_hwhm_cm1"]**2)
    lo, hi = extrema["experiment"]["minimum"], extrema["experiment"]["maximum"]
    fitted = (fitted_counts - lo) / (hi - lo)
    ax.plot(x[inside_scan], fitted, color=theme.MEASURED, ls=(0, (4, 2.6)), lw=1.25,
            label="Experimental fit", zorder=3)
    data["marsh_sfg_fit"] = np.full_like(x, np.nan)
    data["marsh_sfg_fit"][inside_scan] = fitted
    ax.set(xlim=sfg_limits, ylim=(-.025, 1.045), yticks=np.linspace(0, 1, 6), xlabel=r"Wavenumber (cm$^{-1}$)",
           ylabel=r"$|\chi^{(2)}|^2$ (a.u.)")
    fit_report["figure_3_display_normalization"] = normalization
    (out/"background-fit.json").write_text(json.dumps(fit_report, indent=2), encoding="utf-8")
    ax.legend(loc="upper left", fontsize=7.3)
    save(sfg, out/"methyl-paired-sfg")

    for i, panel in enumerate((both, weak)):
        limits = (2580, 2970) if i == 0 else (2590, 2808)
        for w in (2755., 2883.):  # Reported bands in the same Ueta et al. RAIRS measurement.
            if limits[0] < w < limits[1]:
                panel.axvline(w, ls=":", color=theme.MEASURED, lw=1,
                              ymax=.64 if i == 0 else .91, zorder=.5)
        panel.set(xlim=limits, xlabel=r"Wavenumber (cm$^{-1}$)")
    lower = min(data[n+"_ir"][overview].min() for n in names)
    both.set(ylim=(min(lower-.01,-.018),1.61), yticks=(0,.5,1), ylabel="Normalized absorption")
    both.legend(loc="center left", bbox_to_anchor=(.002,.55), handlelength=1.5, fontsize=7)
    region = (x >= 2590) & (x <= 2808)
    target_height = max(data[n+"_ir"][region].max() for n in ("original", "corrected")) * 100
    lower = min(data[n+"_ir"][region].min() for n in names) * 100
    weak.set(ylim=(min(lower-.025*target_height,-.025*target_height), 1.26*target_height),
             ylabel="% of spectrum maximum")
    x0,x1 = weak.get_xlim()
    y0,y1 = np.asarray(weak.get_ylim())/100
    both.add_patch(Rectangle((x0,y0),x1-x0,y1-y0,fill=False,edgecolor=theme.INK,
                             linewidth=.9,linestyle=(0,(3,2)),zorder=3))
    both.set_ylim(min(both.get_ylim()[0],y0-.015),both.get_ylim()[1])
    theme.panel_heading(infrared,both.get_position().x0,.93,"a","Stretch–overtone spacing")
    theme.panel_heading(infrared,weak.get_position().x0,.93,"b","Fermi-mixed bend overtone")
    save(infrared, out/"methyl-paired-ir")
    np.savetxt(out/"paired-curves.csv", np.column_stack(list(data.values())),
               delimiter=",", header=",".join(data), comments="", fmt="%.10g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("measurement", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    plot(args.source, args.measurement, args.out)
