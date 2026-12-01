"""Render the methyl band comparison, atop CO control and frozen methyl snapshots."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT/'figures'
FIGURES.mkdir(exist_ok=True)
METHYL = ROOT/'data/methyl'
CO = ROOT/'data/co'
ORIGINAL, CORRECTED, EXP = "#42444A", "#BA4034", "#244687"


def save(fig, stem):
    for extension in ("pdf", "svg", "png"):
        fig.savefig(FIGURES / f"{stem}.{extension}", dpi=450, facecolor="white")
    plt.close(fig)


def methyl():
    fig, ax = plt.subplots(figsize=(4.6, 2.35))
    fig.subplots_adjust(left=.15, bottom=.22, top=.82, right=.98)
    folder = METHYL
    curves = (("quantum_original", "Original potential", ORIGINAL, "--"),
              ("quantum_corrected", "Corrected potential", CORRECTED, "-"),
              ("experiment", "Experiment (fit)", EXP, "-"))
    for key, label, color, style in curves:
        frequency, intensity = np.loadtxt(folder / f"{key}.csv", delimiter=",", skiprows=1).T
        in_band = (frequency >= 2710) & (frequency <= 3010)
        x, y = frequency[in_band], intensity[in_band]
        ax.plot(x, y / y.max(), color=color, ls=style, lw=1.35, label=label)
    ax.set(xlim=(2710, 3010), ylim=(-.025, 1.05), yticks=(0, .5, 1),
           xlabel=r"Wavenumber (cm$^{-1}$)", ylabel="Normalized SFG intensity")
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1.02), ncol=3,
              columnspacing=1.1, handlelength=2.1, fontsize=7.2)
    save(fig, "methyl-paired-sfg")


def carbon_monoxide():
    rows = np.genfromtxt(CO / "potentials.csv", names=True, delimiter=",")
    comparison = CO
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.5, 2.55))
    fig.subplots_adjust(left=.098, right=.97, top=.85, bottom=.23, wspace=.50)
    for field, color, style, label in (("surface_pbe_eV", ORIGINAL, "--", "Original"),
                                      ("surface_revised_eV", CORRECTED, "-", "Corrected")):
        visible = (rows["bond_A"] >= 1.06) & (rows["bond_A"] <= 1.26) & (rows[field] <= .48)
        left.plot(rows["bond_A"][visible], rows[field][visible], c=color, ls=style, label=label)
    left.set(xlim=(1.06, 1.26), ylim=(-.045, .48), xlabel="C–O bond length (Å)",
             ylabel="Relative energy (eV)")
    left.legend(frameon=False, fontsize=7.4)
    left.set_title("(a)  Atop C–O potential", loc="left")
    curves = np.loadtxt(comparison / "optical-profiles.csv", delimiter=",", skiprows=1)
    measured = np.loadtxt(comparison / "published-fit.csv", delimiter=",", skiprows=1)
    lo, hi = 1980, 2175
    for trace, color, style, label in ((curves[:, [0, 2]], ORIGINAL, "--", "Original"),
                                      (curves[:, [0, 4]], CORRECTED, "-", "Corrected"),
                                      (measured, EXP, "-", "Experiment (fit)")):
        freq, intensity = trace.T
        mask = (freq >= lo) & (freq <= hi)
        right.plot(freq[mask], intensity[mask] / intensity[mask].max(), c=color, ls=style, label=label, lw=1.15)
    right.set(xlim=(lo, hi), ylim=(-.03, 1.07), xlabel=r"Wavenumber (cm$^{-1}$)", ylabel="Normalized SFG intensity")
    right.set_title("(b)  Atop stretch spectrum", loc="left")
    right.legend(frameon=False, loc="upper right", fontsize=6.3, handlelength=1.3)
    save(fig, "co-atop-fundamental")


def infrared():
    rows = np.genfromtxt(METHYL / "infrared.csv",
                         names=True, delimiter=",")
    tests = json.loads((METHYL / "bands.json").read_text(encoding="utf-8"))
    pair, = [t for t in tests["tests"] if t["basis"] == "W191" and t["comparison"] == "same_path_linear_matched_Gibbs"]
    shift = pair["revised"]["RAIRS_A"][0]["wavenumber_cm1"] - pair["reference"]["RAIRS_A"][0]["wavenumber_cm1"]
    x = rows["wavenumber_cm1"]
    fig, (full, zoom) = plt.subplots(1, 2, figsize=(6.65, 2.8), gridspec_kw={"width_ratios": [1.55, 1]})
    fig.subplots_adjust(left=.095, bottom=.19, right=.98, top=.745, wspace=.28)
    for ax in (full, zoom):
        for key, dx, label, color, style in (
            ("original", 0, "Original", ORIGINAL, "--"), ("corrected", 0, "Corrected", CORRECTED, "-"),
            ("original", shift, "Rigid shift", "#77777A", ":")
        ):
            band = (x + dx >= 2600) & (x + dx <= 3000)
            y = rows[f"{key}_ir_gaussian4"]
            visible = band if ax is full else (x + dx >= 2620) & (x + dx <= 2800)
            ax.plot((x + dx)[visible], y[visible] / y[band].max(), c=color, ls=style, label=label, lw=1.2)
        exp_bands = [tests["experiments_cm1"]["E_RAIRS"]]
        if ax is full:
            exp_bands.append(tests["experiments_cm1"]["A_RAIRS"])
        for j, position in enumerate(exp_bands):
            ax.axvline(position, c=EXP, ls=(0, (4, 2)), lw=.85, alpha=.85,
                       label="Measured positions" if j == 0 else None, zorder=0)
        ax.set_xlabel(r"Wavenumber (cm$^{-1}$)")
    full.set(xlim=(2600, 3000), ylim=(-.20, 1.08), ylabel="Normalized infrared response")
    zoom.set(xlim=(2620, 2800), ylim=(-.082, .125))
    full.add_patch(Rectangle((2620, -.082), 180, .207, fill=False, edgecolor=".55", lw=.7))
    full.set_title("(a)  Stretch and overtone", loc="left")
    zoom.set_title("(b)  Bending overtone", loc="left")
    handles, labels = full.get_legend_handles_labels()
    fig.legend(handles, labels, ncol=4, frameon=False, fontsize=7.7, loc="upper center")
    save(fig, "methyl-infrared-pair")


def band_profile(axis, centers, strengths):
    """Areas are transition strengths; the common display FWHM is 4 cm−1."""
    sigma = 4 / np.sqrt(8 * np.log(2))
    return sum(s * np.exp(-.5 * ((axis - v) / sigma)**2) for v, s in zip(centers, strengths)) / (sigma * np.sqrt(2*np.pi))


def bend_mixing():
    base = METHYL
    end = json.loads((base / "coupling.json").read_text(encoding="utf-8-sig"))
    bands = end["A_coordinate_overtone_band"]
    with (base / "coupling-controls.csv").open(encoding="utf-8-sig", newline="") as f:
        row, = [c for c in csv.DictReader(f) if c["control"] == "nu_A1_delta_E"]
    fig, (overtone, stretch) = plt.subplots(1, 2, figsize=(6.35, 2.7))
    fig.subplots_adjust(left=.105, bottom=.22, right=.98, top=.75, wspace=.28)
    x = np.linspace(2640, 2860, 6601)
    for status, color, style, label in (("off", ORIGINAL, "--", "Coupling off"),
                                       ("on", CORRECTED, "-", "Coupling on")):
        peak = float(row["transition_cm1"]) + (float(row["full_minus_control_cm1"]) if status == "on" else 0.)
        y = band_profile(x, [peak, *bands[f"{status}_band_gaps_cm1"]],
                         [bands[f"{status}_bright_intensity"], *bands[status]["individual"]])
        y /= y.max()
        for ax, lo, hi in ((overtone, 2640, 2710), (stretch, 2810, 2860)):
            selected = (x >= lo) & (x <= hi)
            ax.plot(x[selected], y[selected], c=color, ls=style, label=label)
            ax.set(xlim=(lo, hi), xlabel=r"Wavenumber (cm$^{-1}$)")
    overtone.set(ylabel="Normalized projected strength", ylim=(-.0015, .065))
    stretch.set_ylim(-.025, 1.05)
    overtone.set_title("(a)  Asymmetric-bend overtones", loc="left")
    stretch.set_title("(b)  Symmetric stretch", loc="left")
    fig.legend(*stretch.get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False)
    save(fig, "methyl-stretch-bend")


def snapshots():
    import adsorbate_figure_style as theme
    theme.apply_style()
    frames = json.loads((METHYL / "snapshots.json").read_text(encoding="utf-8"))["frames"]
    fig, axes = plt.subplots(len(frames), 2, figsize=(7.05, 4.6), sharex="col", sharey="col",
                             gridspec_kw={"width_ratios": [1.45, 1]})
    fig.subplots_adjust(left=.135, right=.971, top=.818, bottom=.115, hspace=.13, wspace=.23)
    x = np.linspace(2630, 2930, 7501)
    for (bend, stretch), frame in zip(axes, frames):
        for key, color, style in (("before", ORIGINAL, "--"), ("after", CORRECTED, "-")):
            states = [frame[key]["tracked"][str(j)] for j in (7, 8, 9, 10)]
            bend_band = band_profile(x, [s["gap_cm1"] for s in states[:3]], [s["A_strength"] for s in states[:3]])
            stretch_band = band_profile(x, [states[3]["gap_cm1"]], [states[3]["A_strength"]])
            divisor = (bend_band + stretch_band).max()
            for ax, lo, hi, y in ((bend, 2645, 2832, bend_band), (stretch, 2810, 2920, stretch_band)):
                sel = (x >= lo) & (x <= hi)
                ax.plot(x[sel], y[sel] / divisor, c=color, ls=style, lw=1.25)
                ax.set_xlim(lo, hi)
        for ax, position in ((bend, 2755), (stretch, 2883)):
            ax.axvline(position, c=EXP, lw=.85, ls=(0,(4,2)), zorder=0)
            ax.spines["left"].set_visible(False)
            ax.set_yticks([])
        bend.set_ylim(-.008, .19)
        stretch.set_ylim(-.035, 1.07)
        bend.text(-.235, .5, f"{frame['time_fs']/1000:g} ps", transform=bend.transAxes, va="center", ha="left", fontsize=8.5)
    for axis, ticks in ((axes[0, 0], [0, .15]), (axes[0, 1], [0, 1])):
        axis.set_yticks(ticks)
        axis.tick_params(axis="y", length=2, labelsize=7, pad=2)
    for row in axes[1:]:
        for axis in row:
            axis.tick_params(axis="y", left=False, labelleft=False)
    theme.panel_heading(fig, axes[0,0].get_position().x0,.857,"a","Bending overtones")
    theme.panel_heading(fig, axes[0,1].get_position().x0,.857,"b","Symmetric stretch")
    fig.supxlabel(r"Wavenumber (cm$^{-1}$)", fontsize=9, y=.025)
    handles = [Line2D([], [], ls=s, color=c, label=l) for s, c, l in
               (("--", ORIGINAL, "Original potential"), ("-", CORRECTED, "Corrected potential"),
                ((0,(4,2)), EXP, "Measured positions"))]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=7.8)
    save(fig, "si-methyl-snapshots")


if __name__ == "__main__":
    plt.rcParams.update({"font.family": "Arial", "font.size": 8.5, "axes.titlesize": 9,
                         "axes.linewidth": .65, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "svg.fonttype": "none", "axes.formatter.useoffset": False})
    methyl()
    infrared()
    bend_mixing()
    carbon_monoxide()
    snapshots()
