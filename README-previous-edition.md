# Gas-phase potential corrections for adsorbates on Pt(111)

Source data and analysis for *Transferring gas-phase intramolecular potential corrections to adsorbate vibrations on Pt(111)*. The methyl test follows both the symmetric stretch and a bending overtone. CO provides a fixed-atop check of the stretch fundamental on the same metal.

**Find a file.** The [file guide](FILE_GUIDE.md) explains every script, spectrum, structure and table. To compare correction methods directly, run `python analysis/compare_static_stretches.py` from the repository root.

## Reproduce the results

Use Python 3.12. The pinned environment is in `requirements.txt`. The main and supplementary figures use Arial lettering. Figures S1–S7 share their type sizes, panel headings and colour scales through [the figure style module](analysis/adsorbate_figure_style.py).

```sh
python -m pip install -r requirements.txt
python reproduce.py
```

The command transforms the signed methyl responses, solves the one-dimensional CO nuclear Hamiltonian, compares five ways of predicting the static stretch fundamentals (Table 1) and renders Figures 1–4 and S1–S7 in `figures/`. It also integrates the matched methyl wavefunctions in the coupling control. Use `python reproduce.py --check-only` for the numerical results without rendering the figures. The calculations start from the deposited time responses and electronic potential cuts.

| Observable (cm⁻¹) | Original | Corrected | Experiment |
|---|---:|---:|---:|
| Methyl projected SFG stretch, intrinsic maximum | 2827.56 | 2899.39 | 2883.06 (fitted resonance centre) |
| Methyl infrared stretch | 2826.08 | 2898.50 | 2883 |
| Methyl infrared bending overtone | 2664.17 | 2770.03 | 2755 |
| Methyl infrared band separation | 161.91 | 128.47 | 128 |
| CO fixed-atop stretch fundamental | 2013.54 | 2082.65 | 2083.50 (resonance centre) |

## Data and figure map

| Figure | Scientific inputs | Output stem in `figures/` |
|---|---|---|
| 1 | `data/methyl/response-10ps.csv`, measured SFG points and fitted optical coefficients | `methyl-paired-sfg` |
| 2 | Same 10 ps response, 4 cm⁻¹ Gaussian infrared profile, two measured band positions | `methyl-infrared-pair` |
| 3 | Symmetric-stretch potential and state probabilities, symmetric–asymmetric stretch energy contours, and projected stretch and overtone spectra with stretch–bend coupling removed or restored | `methyl-molecular-origins` |
| 4 | `data/co/potentials.csv`, reduced mass, signed transition moments, visible bandwidths and published fit | `co-atop-fundamental` |
| S1 | Optimized structure, normal modes in Molden format and direct electronic potential cuts | `figure-S1-dft-vibrations` |
| S2 | PBE fit checks and corrected stretch and overtone spectra at two propagation basis sizes and window lengths | `figure-2-validation` |
| S3 | Optical matrix elements and windows from one trajectory | `figure-S1-weak-band` |
| S4 | Optimized geometry, 8 ps relative atomic positions, atomic rendering and projected surface Hessian | `figure-1-dft-reference` |
| S5 | Stretch potentials, state probability densities and matched transition controls | `figure-1-stretch-matching` |
| S6 | Matched ground, bright and overtone wavefunctions and the stretch–bend pair potential | `figure-3-anharmonicity` |
| S7 | Four tracked transitions at each of five prespecified geometries | `si-methyl-snapshots` |

The [static stretch table inputs](data/tables/static-stretch-inputs.csv) use the calculated methyl gas fundamental of 3003.4 cm⁻¹ (Adam et al.) and the CO gas fundamental of 2143.03568 cm⁻¹ from the Koput Born–Oppenheimer potential. The twelve SI tables are transcribed at manuscript precision in `data/tables/as-printed/`. Adjacent files retain more digits for the corresponding controls. The C–H and C–O overlays use their respective experimental optical responses. Each curve is divided by its own maximum over the complete plotted interval. Insets retain the same divisor.

**Methyl.** Time is in fs. The two W191 columns give signed linear responses from Gibbs states prepared separately at 200 K on the original and corrected potentials, evaluated on the same previously propagated surface histories. The setting labelled 7 cm⁻¹ is the assumed infrared intensity bandwidth for the methyl display. Separate nonresonant backgrounds are calibrated at temporary peak alignment and evaluated on the original axis. The 150 K reflection absorption infrared measurement supplies two band positions. The five snapshot spectra use squared projected matrix elements, with a common 4 cm⁻¹ Gaussian display width. The CO and methyl static display widths carry no material lifetime assignment.

**CO.** The isotope is ¹²C¹⁶O. The 1/9-monolayer fixed-atop potential cuts share a range of absolute C–O bond lengths in ångström and an energy reference in eV. The radial Hamiltonian uses the reduced nuclear mass. The optical calculation combines signed dipole and polarizability transition moments with the population difference. The CO measurement is at 273 K and 0.11 monolayer. The main figure uses the upper end of the 3.5–6.1 cm⁻¹ visible *intensity* bandwidth range, applied to the *field* before the intensity is formed. Both bandwidths can be recalculated with `analysis/co_optics.py`.

**Gas-phase correction.** The energy added to the adsorbed potential at a given molecular geometry is the reference gas energy minus the PBE gas energy, up to a constant. `data/methyl/gas-pbe/` contains the gas-phase PBE electronic samples, fitted fifth-order coefficients and switching interval. `analysis/methyl_delta.py` evaluates the permutation-invariant fit at Cartesian C,H,H,H coordinates (Å) given the Adam PES-1 energy above its planar minimum (eV). To supply that energy independently, the optional Linux/gfortran adapter `analysis/adam_reference.py` reads the two authors’ files `ch3_pes_f90.txt` and `ch3_pes_inp.txt` from `reference/adam/`. The published PES-1 equilibrium bond is 1.07736927 Å and the Morse parameter used here is 2.4 Å⁻¹. To build the author evaluator, instantiate `AdamPotential(build=True)`; `gas_delta(xyz, params, reference)` then returns the switched correction in eV. The main figure rebuild is independent of this optional adapter. [Author dataset](https://doi.org/10.5281/zenodo.2607733) · [PES-1 paper](https://doi.org/10.1021/acs.jpca.9b02919).

## Experimental and electronic-structure sources

- Methyl SFG intensities were digitized from the 300 K preparation trace of Marsh, Becraft and Somorjai. The retained points and fitted single-resonance parameters are in `data/methyl/measured-sfg.json`. [Article](https://doi.org/10.1021/jp051718+)
- The methyl infrared stretch and overtone positions are from Ueta *et al.* [Article](https://doi.org/10.1039/C3CP52244J)
- The CO experimental curve is the published fit in Fig. 1a of Roeterdink, Berg and Bonn. The fitted resonance centre is from their Table I. [Article](https://doi.org/10.1063/1.1802291)
- The electronic gas-phase reference for methyl is the Adam *et al.* potential. The CO gas-phase potential and dipole use Koput’s tabulations. The axial CO polarizability is based on Maroulis. [Methyl](https://doi.org/10.1063/1.4938253) · [CO potential and dipole](https://doi.org/10.1021/acs.jctc.4c01082) · [CO polarizability](https://doi.org/10.1021/jp960412n)
