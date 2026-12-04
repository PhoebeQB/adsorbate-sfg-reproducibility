# A molecular model for polarization-resolved vibrational spectra of small adsorbates on metals

This repository provides the data and plotting code for two tests on Pt(111). The model combines an independent gas-phase molecular deformation potential with the adsorption interaction. Vibrational propagation gives a signed dipole–polarizability response, which determines how the bands appear in different optical polarizations.

| Dynamic observable (cm⁻¹) | Original potential | Model with gas-phase reference | Experiment |
|---|---:|---:|---:|
| Near-atop CO stretch | 2006.27 | 2080.13 | 2083.5 |
| Methyl symmetric stretch, infrared projection | 2828.71 | 2900.23 | 2883 |
| Methyl bending overtone, infrared projection | 2666.26 | 2772.76 | 2755 |
| Methyl band separation | 162.45 | 127.47 | 128 |

**Reproduce the figures.** Install the dependencies with `python -m pip install -r requirements.txt`, then run `python reproduce_article.py`. The figures appear in `figures/article/`. View the [method figure](figures/article/adsorbate-method.png) and the [four polarization spectra](figures/article/methyl-polarized-sfg-10ps.png). The calculation diagram and the SFG beam and level diagram can also be used separately. See the [article data guide](article/README.md) for individual file descriptions.

CO uses the continuous 2.544 ps near-atop interval on each potential and the surface-normal optical response. For methyl, both Hamiltonians evolve on the same two 10 ps environment histories from one preparation at 200 K, each with its own initial thermal density matrix. The infrared projection gives the two-band test. The SFG calculation additionally uses the dipole and polarizability tensor and the polarization projection. The band positions above refer to intrinsic CO and infrared-projected methyl, respectively. The experimental SFG intensity maximum and the fitted resonance centre are separate observables.

**Experiments and electronic references.** The methyl SFG comparison uses digitized intensities from [Marsh et al.](https://doi.org/10.1021/jp051718+), the methyl doublet uses infrared bands from [Ueta et al.](https://doi.org/10.1039/C3CP52244J), and the CO comparison uses the resonance and published fit from [Roeterdink et al.](https://doi.org/10.1063/1.1802291). The gas-phase electronic surfaces are those of [Adam et al. for methyl](https://doi.org/10.1063/1.4938253) and [Koput for CO](https://doi.org/10.1021/acs.jctc.4c01082).

The [previous edition](README-previous-edition.md) documents the earlier static benchmarks and scalar-response analysis. Its entry point, `reproduce.py`, and its [file guide](FILE_GUIDE.md) remain available for those results.
