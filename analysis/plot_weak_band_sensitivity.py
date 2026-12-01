"""Rebuild SI Fig. S3 from archived optical matrix elements and nuclear spectra."""
import json
from pathlib import Path

import matplotlib as mpl
import adsorbate_figure_style as theme
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ATTR = ROOT / "data/supplement"
SOURCE = ATTR
OUT = ROOT / "figures"
ON, OFF = theme.BRIGHT, theme.CONTROL


def main():
    theme.apply_style()
    OUT.mkdir(parents=True,exist_ok=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.05, 2.58))
    fig.subplots_adjust(left=.10, right=.975, bottom=.22, top=.77, wspace=.42)
    for panel, letter, title in [(a,"a","Overtone strength"), (b,"b","Observation time")]:
        theme.panel_heading(fig,panel.get_position().x0,.925,letter,title)

    results = json.loads((ATTR / "optical-curvature.json").read_text())["results"]
    s = np.linspace(-.05, .05, 101)
    for state, color, style in [("on", ON, "-"), ("off", OFF, "--")]:
        coeff = results[state]["overtones"]
        strength = coeff["xx"] + 2*s*coeff["xb_real"] + s*s*coeff["bb"]
        a.plot(s, strength, color=color, ls=style, lw=1.55, label="Coupling on" if state=="on" else "Coupling off")
        for j in (0, 50, 100):
            np.testing.assert_allclose(strength[j], coeff["equal_operator_sum"][str(round(s[j], 2))])
            a.plot(s[j], strength[j], "o", ms=3.7, mfc="white", mec=color, mew=.9)
    a.set(xlim=(-.053, .053), ylim=(-.0038,.117), xticks=[-.05, 0, .05], yticks=[0,.04,.08],
          xlabel="Quadratic optical coefficient, $s$", ylabel="Summed transition strength")
    a.legend(loc="lower center", bbox_to_anchor=(.5, 1.005), ncol=2, columnspacing=.9, handlelength=1.5, borderpad=0)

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
    b.fill_between(grid, values.min(axis=0), values.max(axis=0), color="#C5DFD8",
                   lw=0, label="One trajectory, 4–10 ps")
    b.plot(grid, selected, color=theme.GROUND, lw=1.55, label="8 ps")
    b.set(xlim=(2645,2690), ylim=(0,1.72), xticks=[2650,2660,2670,2680,2690], yticks=[0,.5,1,1.5],
          xlabel=r"Wavenumber (cm$^{-1}$)", ylabel="Intensity (% of main peak)")
    b.legend(loc="lower center", bbox_to_anchor=(.5, 1.005), ncol=2, columnspacing=.9, handlelength=1.5, borderpad=0)
    fig.canvas.draw()
    assert np.isclose(a.get_position().y0, b.get_position().y0)
    assert np.isclose(a.get_position().height, b.get_position().height)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"figure-S1-weak-band.{ext}", dpi=450, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
