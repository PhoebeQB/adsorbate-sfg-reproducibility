"""Rebuild SI Fig. S3 from archived optical matrix elements and nuclear spectra."""
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ATTR = ROOT / "data/supplement"
SOURCE = ATTR
OUT = ROOT / "figures"
TEAL, SLATE = "#304C96", "#636D78"


def main():
    mpl.rcParams.update({
        "font.family": "Times New Roman", "font.size": 8, "mathtext.fontset": "stix",
        "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.65,
        "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 3,
        "ytick.major.size": 3, "legend.frameon": False, "legend.fontsize": 7.5,
    })
    OUT.mkdir(parents=True,exist_ok=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.20, 2.34))
    fig.subplots_adjust(left=.085, right=.97, bottom=.24, top=.84, wspace=.38)
    for panel, letter, title in [(a, "a", "Static overtone strength"), (b, "b", "Observation-time sensitivity")]:
        panel.text(-.18, 1.10, letter, transform=panel.transAxes, fontfamily="Times New Roman",
                   fontsize=10, weight="bold", va="baseline")
        panel.set_title(title, loc="left", fontsize=9, weight="bold", pad=9)

    results = json.loads((ATTR / "optical-curvature.json").read_text())["results"]
    s = np.linspace(-.05, .05, 101)
    for state, color, style in [("on", TEAL, "-"), ("off", SLATE, "--")]:
        coeff = results[state]["overtones"]
        strength = coeff["xx"] + 2*s*coeff["xb_real"] + s*s*coeff["bb"]
        a.plot(s, strength, color=color, ls=style, lw=1.55, label="Stretch–bend coupling" if state=="on" else "Coupling removed")
        for j in (0, 50, 100):
            np.testing.assert_allclose(strength[j], coeff["equal_operator_sum"][str(round(s[j], 2))])
            a.plot(s[j], strength[j], "o", ms=3.7, mfc="white", mec=color, mew=.9)
    a.set(xlim=(-.053, .053), ylim=(-.0038,.117), xticks=[-.05, 0, .05], yticks=[0,.04,.08],
          xlabel="Quadratic optical coefficient, $s$", ylabel="Summed transition strength")
    a.legend(loc="center right", handlelength=1.8)

    path = ATTR / "window-10000fs-spectra.csv"
    long = np.genfromtxt(path, delimiter=",", names=True)
    profiles = {}
    for t in (4, 6, 8, 10):
        if t < 8:
            data = np.genfromtxt(SOURCE / f"spectrum-{1000*t}fs.csv", delimiter=",", names=True)
            x, y = data["wavenumber_cm1"], data["normalized_intensity"]
        else:
            x, y = long["frequency_cm1"], long[f"normalized_intrinsic_{1000*t}fs"]
        mask = (x >= 2645) & (x <= 2690)
        profiles[t] = (x[mask], 100*y[mask])
    grid, selected = profiles[8]
    for other_grid, _ in profiles.values():
        np.testing.assert_allclose(other_grid, grid, atol=1.e-9, rtol=0)
    values = np.stack([y for _, y in profiles.values()])
    b.fill_between(grid, values.min(axis=0), values.max(axis=0), color="#D9E0F3",
                   lw=0, label="One trajectory, 4–10 ps")
    b.plot(grid, selected, color=TEAL, lw=1.55, label="8 ps")
    b.set(xlim=(2645,2690), ylim=(0,1.72), xticks=[2650,2660,2670,2680,2690], yticks=[0,.5,1,1.5],
          xlabel="Wavenumber (cm⁻¹)", ylabel="Intensity (% of main peak)")
    b.legend(loc="upper right", handlelength=1.7)
    fig.canvas.draw()
    assert np.isclose(a.get_position().y0, b.get_position().y0)
    assert np.isclose(a.get_position().height, b.get_position().height)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"figure-S1-weak-band.{ext}", dpi=450, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
