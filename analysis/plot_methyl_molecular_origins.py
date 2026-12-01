"""Plot the molecular origins of the methyl stretch shift and overtone intensity."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.interpolate import PchipInterpolator


INK, TEAL, RED, GREY = "#263846", "#22767A", "#AD4839", "#666972"


def build(data, output, audit=None):
    supplement = data / "supplement"
    with np.load(supplement / "stretch-cuts.npz") as cuts:
        symmetric = cuts["pure_A"]
        quadratic = symmetric - cuts["A_nonquadratic"]
        asymmetric = cuts["pure_E"][:, 4]
        pair = cuts["A_E"][:, :, 4]
        q_unit = cuts["scales"][0]
    sample = np.genfromtxt(supplement / "pes_samples.csv", delimiter=",", names=True)
    reference, = sample[(sample["mode_number"] == 64) & (sample["x"] == 1)]
    scale = q_unit / reference["Q_sqrt_amu_A"]
    np.testing.assert_allclose(scale, .90, rtol=2e-6)
    nodes = hermegauss(9)[0] * scale
    with np.load(supplement / "stretch-bend-coordinate-maps.npz") as states:
        grid = states["grid"]
        density = [np.trapezoid(states[key], x=grid, axis=1) / scale for key in ("ground", "bright")]
    assert np.all(np.diff(grid) > 0)
    for p in density:
        np.testing.assert_allclose(np.trapezoid(p, x=scale*grid), 1, atol=2e-7)
    with (data / "methyl/coupling-controls.csv").open(encoding="utf-8-sig", newline="") as f:
        control, = [row for row in csv.DictReader(f) if row["control"] == "nu_A1_delta_E"]
    bands = json.loads((data / "methyl/coupling.json").read_text(encoding="utf-8-sig"))
    bands = bands["A_coordinate_overtone_band"]

    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.labelsize": 8,
                         "axes.titlesize": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": .65, "legend.frameon": False, "legend.fontsize": 7,
                         "pdf.fonttype": 42, "svg.fonttype": "none", "axes.labelcolor": INK,
                         "text.color": INK, "xtick.color": INK, "ytick.color": INK})
    fig = plt.figure(figsize=(7.05, 4.88), facecolor="white")
    panels = [fig.add_axes([left, bottom, .349, .295])
              for bottom in (.582, .115) for left in (.105, .612)]
    well, surface, overtone, stretch = panels
    titles = ("Stretch potential and states", "Coupling between stretches",
              "Asymmetric-bend overtones", "Symmetric-stretch fundamental")
    for ax, letter, title in zip(panels, "abcd", titles):
        box = ax.get_position()
        fig.text(box.x0-.057, box.y1+.067, letter, fontsize=12, fontweight="bold", va="baseline")
        fig.text(box.x0, box.y1+.067, title, fontsize=9.5, fontweight="bold", va="baseline")
        ax.tick_params(length=3, pad=2.5)

    # Densities and energy have independent vertical units and share only the displacement axis.
    prob = well.inset_axes([0, .655, 1, .360])
    pot = well.inset_axes([0, 0, 1, .602])
    well.set_axis_off()
    limit = nodes[-1]
    fine = np.linspace(-limit, limit, 501)
    for p, colour, label in zip(density, (TEAL, RED), ("Ground", "Stretch-bright")):
        values = np.interp(fine, scale*grid, p)
        prob.fill_between(fine, 0, values, color=colour, lw=0, alpha=.14)
        prob.plot(fine, values, color=colour, lw=1.3, label=label)
    prob.set(xlim=(-limit, limit), ylim=(0, .47), yticks=[0, .4], xticks=[], ylabel="Density")
    prob.legend(loc="lower center", bbox_to_anchor=(.5, .98), ncol=2, handlelength=1.4,
                columnspacing=1.1, borderpad=0)
    full = PchipInterpolator(nodes, symmetric)(fine)
    harmonic = np.polynomial.Polynomial.fit(nodes, quadratic, 2)
    np.testing.assert_allclose(harmonic(nodes), quadratic, atol=3e-10)
    pot.fill_between(fine, full, harmonic(fine), color="#DDC5AF", alpha=.45, lw=0)
    pot.plot(fine, harmonic(fine), color=GREY, ls="--", lw=1.05, label="Quadratic")
    pot.plot(fine, full, color=INK, lw=1.4, label="Anharmonic")
    pot.set(xlim=(-limit, limit), ylim=(-.05, 2.22), xticks=[-4, -2, 0, 2, 4], yticks=[0, 1, 2],
            xlabel=r"Symmetric stretch ($Q_{\rm s}/q_{0,\rm s}$)", ylabel="Energy (eV)")
    pot.legend(loc="upper center", ncol=2, columnspacing=.8, handlelength=1.35, borderpad=.05)

    # Equal-energy contours compare actual total potentials, holding the other four coordinates at zero.
    map_grid = np.linspace(-3.6, 3.6, 401)
    def smooth(values):
        intermediate = PchipInterpolator(nodes, values, axis=0)(map_grid)
        return PchipInterpolator(nodes, intermediate, axis=1)(map_grid).T

    independent = symmetric[:, None] + asymmetric[None, :]
    coupled = smooth(independent+pair)
    palette = LinearSegmentedColormap.from_list("energy", ["#FCF8EC", "#C5DFD8", "#69AAA9", "#397480"])
    bounds = [0, .2, .4, .65, 1, 1.5]
    surface.contourf(map_grid, map_grid, coupled, levels=bounds, cmap=palette, extend="max")
    surface.contour(map_grid, map_grid, smooth(independent), levels=[.65], colors=[INK], linewidths=1.2, linestyles="dashed")
    surface.contour(map_grid, map_grid, coupled, levels=[.65], colors=[INK], linewidths=1.35)
    surface.set(xlim=(-3.6,3.6), ylim=(-3.6,3.6), xticks=[-3,0,3], yticks=[-3,0,3],
                xlabel=r"Symmetric stretch ($Q_{\rm s}/q_{0,\rm s}$)",
                ylabel=r"Asymmetric stretch ($Q_{\rm e}/q_{0,\rm e}$)")
    surface.legend([Line2D([],[],color=INK,ls=s) for s in ("--","-")],
                   ["Independent", "Coupled"], loc="lower center", bbox_to_anchor=(.5,1.01),
                   ncol=2, columnspacing=1.1, handlelength=1.6, borderpad=0)

    frequency = np.linspace(2640,2860,6601)
    sigma = 4/np.sqrt(8*np.log(2))
    for state, colour, style, label in (("off", GREY, "--", "Coupling off"), ("on", RED, "-", "Coupling on")):
        fundamental = float(control["transition_cm1"])
        if state == "on":
            fundamental += float(control["full_minus_control_cm1"])
        centers = np.array([fundamental, *bands[f"{state}_band_gaps_cm1"]])
        weights = np.array([bands[f"{state}_bright_intensity"], *bands[state]["individual"]])
        profile = np.exp(-.5*((frequency[:,None]-centers)/sigma)**2) @ weights
        profile /= profile.max()
        for ax, lo, hi in ((overtone, 2642, 2707), (stretch, 2812, 2855)):
            visible = (frequency >= lo) & (frequency <= hi)
            ax.plot(frequency[visible], profile[visible], color=colour, ls=style, lw=1.35, label=label)
    overtone.set(xlim=(2642,2707), ylim=(-.0016,.064), xticks=[2650,2675,2700],
                 yticks=[0,.02,.04,.06], ylabel="Normalized intensity")
    stretch.set(xlim=(2812,2855), ylim=(-.027,1.07), xticks=[2820,2835,2850], yticks=[0,.5,1],
                ylabel="Normalized intensity")
    for ax in (overtone,stretch):
        ax.set_xlabel(r"Wavenumber (cm$^{-1}$)")
    stretch.legend(loc="lower center", bbox_to_anchor=(.5, 1.01), ncol=2,
                   handlelength=1.5, columnspacing=1.1, borderpad=0)
    fig.canvas.draw()
    if audit:
        audit(fig, panels)
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / "methyl-molecular-origins.pdf")
    fig.savefig(output / "methyl-molecular-origins.svg")
    fig.savefig(output / "methyl-molecular-origins.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parents[1]
    parser.add_argument("--data", type=Path, default=root/"data")
    parser.add_argument("--out", type=Path, default=root/"figures")
    args = parser.parse_args()
    build(args.data, args.out)
