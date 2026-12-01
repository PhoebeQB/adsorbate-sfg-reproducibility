# Guide to the reproducibility files

For the fastest route to a result, start with the figure map in the [README](README.md). This guide identifies the contents of each tracked file. All wavenumbers are in cm⁻¹ unless indicated otherwise. SFG denotes sum-frequency generation and RAIRS denotes reflection–absorption infrared spectroscopy. Intensities are in relative units unless a matrix element or probability is explicitly specified.


## Project overview

| File | What it contains and how it is used |
|---|---|
| [README.md](README.md) | Start here for the two adsorbates, how their experiments differ, the figure-to-data map and the Python commands. |
| [FILE_GUIDE.md](FILE_GUIDE.md) | This index links to every versioned file. Figure numbers follow the manuscript and Supporting Information (SI). |
| [requirements.txt](requirements.txt) | Install these versions with the README command. The optional adapter for the published methyl potential also requires gfortran. |
| [reproduce.py](reproduce.py) | Run from the repository root. The --check-only option runs the numerical comparisons without rendering figures. |
| [.gitattributes](.gitattributes) | Git line-ending rules for this release. |
| [.gitignore](.gitignore) | The figures directory is populated by reproduce.py. Local environments and bytecode are excluded. |

## Analysis scripts

[check_corrected_convergence.py](analysis/check_corrected_convergence.py) recalculates the corrected methyl peak positions at the reported propagation basis sizes, observation times and time steps, including the optical readout of Figure 1. It also repeats the corrected CO radial grid and boundary tests.

| File | What it contains and how it is used |
|---|---|
| [analysis/adsorbate_figure_style.py](analysis/adsorbate_figure_style.py) | Sets type sizes, panel headings, spectral line colours and continuous field scales for Figures S1–S7. The plotted quantities and their units are defined in the individual figure scripts. |
| [analysis/README.md](analysis/README.md) | Entry points for spectroscopy, validation and figure generation. |
| [analysis/adam_reference.py](analysis/adam_reference.py) | Optional adapter for the authors’ PES-1 code. Reads C,H,H,H positions in Å and evaluates the reference energy; the README links to the external code and parameter files. |
| [analysis/check_bands.py](analysis/check_bands.py) | Uses the signed 10 ps responses, fitted optical parameters and CO potential cuts. Prints the methyl SFG peak, infrared peaks and spacing, and C–O energy gaps in cm⁻¹. |
| [analysis/co_optics.py](analysis/co_optics.py) | Uses CO transition energies, signed optical weights and fitted complex backgrounds to reproduce the 3.5 and 6.1 cm⁻¹ profiles in optical-profiles.csv. |
| [analysis/compare_static_stretches.py](analysis/compare_static_stretches.py) | Reads static-stretch-inputs.csv and prints Table 1. The gas references set the additive and multiplicative corrections independently of surface experiments. |
| [analysis/methyl_delta.py](analysis/methyl_delta.py) | Converts C,H,H,H positions in Å to internal coordinates and applies the permutation-invariant fit and its energy taper. Output is an energy in eV. |
| [analysis/molden.py](analysis/molden.py) | Parses the geometry, frequencies and vibrational displacements from reference.mol for the structure and vibrational-mode figures. |
| [analysis/plot_methyl_molecular_origins.py](analysis/plot_methyl_molecular_origins.py) | Rebuilds Figure 3 from the stretch potentials and state probability densities in `data/supplement/` and the matched transition strengths in `data/methyl/`. The upper panels explain the stretch red shift. The lower panels show how restoring stretch–bend coupling changes overtone intensity. |
| [analysis/plot_atop_surface.py](analysis/plot_atop_surface.py) | Combines the optimized geometry, two 8 ps coordinate histories and the projected surface stiffness. |
| [analysis/plot_dft_reference.py](analysis/plot_dft_reference.py) | Uses the CP2K modes, atomic geometry and one-coordinate energy cuts to connect the surface structure to the six internal vibrations. |
| [analysis/plot_molecular_potential_tests.py](analysis/plot_molecular_potential_tests.py) | Builds the measured and calculated spectral overlays, the stretch–bend comparison, the atop CO potential and spectra, and five frozen methyl snapshots. |
| [analysis/plot_stretch_state_matching.py](analysis/plot_stretch_state_matching.py) | Uses the stretch cuts, wavefunction maps and tracked level gaps to display how a matched transition responds to coupling. |
| [analysis/plot_weak_band_sensitivity.py](analysis/plot_weak_band_sensitivity.py) | Compares trial quadratic optical operators and spectra calculated with different observation windows. |
| [analysis/rebuild_wavefunction_maps.py](analysis/rebuild_wavefunction_maps.py) | Uses five pairs of stored wavefunctions and the pair potential. Rebuilds projected probabilities and energy contributions for comparison with the archived maps. |
| [analysis/redesign_numerical_figures.py](analysis/redesign_numerical_figures.py) | Plots DFT force and curvature checks, numerical refinements, wavefunction marginals and node-resolved contributions to the gap. |
| [analysis/spectral_response.py](analysis/spectral_response.py) | Defines the Fourier convention, window and experimental bandwidth operations used by check_bands.py. |
| [analysis/vibrational_dvr.py](analysis/vibrational_dvr.py) | Builds the sinc discrete-variable Hamiltonian from a bond grid (Å), potential (eV) and reduced nuclear mass (u). Returns level spacings in cm⁻¹. |

## CO at a fixed atop site

| File | What it contains and how it is used |
|---|---|
| [data/README.md](data/README.md) | Directory map for experimental curves, calculated responses, potential cuts and tabulated results. |
| [data/co/model.json](data/co/model.json) | Masses in u, common bond range and energy-reference length in Å, experimental band centre in cm⁻¹ and fixed-geometry display window in fs. |
| [data/co/optical-profiles.csv](data/co/optical-profiles.csv) | Wavenumber and four calculated optical curves, with the visible intensity bandwidth in each header (cm⁻¹). Rebuilt by co_optics.py; Figure 4 uses the 6.1 cm⁻¹ profiles. |
| [data/co/optics.json](data/co/optics.json) | Separate original and corrected transition lists and fitted complex-background parameters for each visible bandwidth. Used by co_optics.py. |
| [data/co/potentials.csv](data/co/potentials.csv) | Bond length in Å; surface PBE, corrected surface, gas PBE, gas reference and their difference in eV. Input to the CO eigenvalue calculation and Figure 4a. |
| [data/co/published-fit.csv](data/co/published-fit.csv) | Wave numbers in cm⁻¹ and normalized intensities from the Roeterdink et al. fitted curve at 0.11 monolayer. Experimental comparison in Figure 4b. |
| [data/co/radial-optical-functions.csv](data/co/radial-optical-functions.csv) | Bond length in Å, gas correction in eV, dipole and parallel/perpendicular polarizabilities in atomic units, with the indicated derivatives per Å. |
| [data/co/response.csv](data/co/response.csv) | Time in fs and original/corrected signed resonant signals. The 16 ps window displays fixed-site transitions; the environment is held fixed. |
| [data/co/spectrum.csv](data/co/spectrum.csv) | Wave numbers in cm⁻¹ and complex resonant response components and squared moduli for each potential, before the experimental optical mapping. |

## Methyl spectroscopy and vibrational states

| File | What it contains and how it is used |
|---|---|
| [data/methyl/bands.json](data/methyl/bands.json) | Experimental RAIRS reference positions and calculated peak lists in cm⁻¹. Distinguishes the strongest overtone from other local maxima. |
| [data/methyl/corrected-optics.json](data/methyl/corrected-optics.json) | Assumed infrared bandwidth in cm⁻¹ and calibrated complex-background parameters used to turn its resonant signal into the normalized intensity in Figure 1. |
| [data/methyl/coupling-controls.csv](data/methyl/coupling-controls.csv) | Transition gaps and full-minus-control shifts in cm⁻¹, wavefunction overlaps, projected strengths and eigenpair residuals for the fixed reference geometry. |
| [data/methyl/coupling.json](data/methyl/coupling.json) | Individual and summed squared stretch-coordinate matrix elements and transition gaps in cm⁻¹ for Figure 3. |
| [data/methyl/endpoint-energies.json](data/methyl/endpoint-energies.json) | Ground, bright and transition energy changes in cm⁻¹ from restoring the stretch–bend interaction. Checks integrals of the wavefunction maps. |
| [data/methyl/experiment.csv](data/methyl/experiment.csv) | Wavenumber in cm⁻¹ and fitted normalized intensity. The digitized measurements used to obtain this smooth curve are in measured-sfg.json. |
| [data/methyl/gas-pbe/electronic-samples.json](data/methyl/gas-pbe/electronic-samples.json) | Coordinates of the four atoms in Å and electronic energies in hartree for the multidimensional grid and planar scan. |
| [data/methyl/gas-pbe/parameters.json](data/methyl/gas-pbe/parameters.json) | Fifth-order permutation-invariant coefficients in eV, included features, training range, taper energies and held-out fit statistics for methyl_delta.py. |
| [data/methyl/infrared.csv](data/methyl/infrared.csv) | Original and corrected 10 ps infrared profiles with a 4 cm⁻¹ Gaussian resolution. Figure 2 uses each curve’s own normalization. |
| [data/methyl/matched-states.npz](data/methyl/matched-states.npz) | on and off each contain five coefficient vectors on a 373,248-function basis. levels, indices and the pair_eV grid define the projection used by rebuild_wavefunction_maps.py. |
| [data/methyl/measured-sfg.json](data/methyl/measured-sfg.json) | Digitized Marsh et al. intensities, experimental wavenumbers in cm⁻¹ and the fitted resonance parameters. The resonance centre and the intensity maximum are distinct observables. |
| [data/methyl/original-optics.json](data/methyl/original-optics.json) | Original potential's fitted background and assumed infrared bandwidth, used with the original 10 ps response to reconstruct Figure 1. |
| [data/methyl/quantum_corrected.csv](data/methyl/quantum_corrected.csv) | Calculated display intensity versus original wavenumber axis (cm⁻¹), including the corrected potential's optical mapping. See response-10ps.csv for the time signal. |
| [data/methyl/quantum_original.csv](data/methyl/quantum_original.csv) | Calculated intensity versus wavenumber (cm⁻¹) from the original potential and its optical mapping. Compared with experiment.csv and quantum_corrected.csv. |
| [data/methyl/response-10ps.csv](data/methyl/response-10ps.csv) | Time in fs and signed responses from separately prepared 200 K Gibbs states in the shared 191-state basis. Both potentials use the same original surface histories. |
| [data/methyl/snapshots.json](data/methyl/snapshots.json) | Snapshot times in fs, angular momenta in eV fs, branch identity, before/after level gaps in cm⁻¹, projected strengths and state overlaps. Source for Figure S7. |

## Supplementary structural and spectroscopic data

| File | What it contains and how it is used |
|---|---|
| [data/supplement/AE-matched-state-observables.json](data/supplement/AE-matched-state-observables.json) | Full and matched control gaps in cm⁻¹ for Figure S5. The lower matched control state is identified by overlap. |
| [data/supplement/corrected-response-history.csv](data/supplement/corrected-response-history.csv) | Signed corrected Gibbs responses versus time in fs. The 159-state record ends at 10 ps and the 191-state record at 10.58 ps. |
| [data/supplement/corrected-response-profiles.csv](data/supplement/corrected-response-profiles.csv) | Normalized infrared spectra used in Fig. S2c,d. |
| [data/supplement/corrected-response-convergence.csv](data/supplement/corrected-response-convergence.csv) | Corrected stretch and overtone peaks, spacing and apparent intrinsic SFG width in cm⁻¹. |
| [data/supplement/corrected-static-convergence.json](data/supplement/corrected-static-convergence.json) | Fixed-geometry methyl transitions under potential-grid, harmonic-oscillator basis and Watson kinetic quadrature refinement, with target-state eigenpair residuals. Includes the corrected CO fixed-atop grid and boundary checks. |
| [data/supplement/corrected-response-steps-191.csv](data/supplement/corrected-response-steps-191.csv) | Signed methyl responses on each stored environment history for propagation steps of 1, 0.5 and 0.25 fs. The three 191-state calculations start from the same corrected 200 K Gibbs state. Time is in fs. |
| [data/supplement/corrected-response-steps-8ps.csv](data/supplement/corrected-response-steps-8ps.csv) | Full 8 ps corrected methyl time-step comparison. The 1 fs response is the mean of the original two histories. Average the two 0.5 fs-step responses before Fourier transformation. All traces are sampled at integer times in fs. |
| [data/supplement/DFT-reference-input.json](data/supplement/DFT-reference-input.json) | Atom identifiers, positions and cell in Å, masses in u, fixed atoms, mode vectors, harmonic frequencies and zero-point scales for Figures S1 and S4. |
| [data/supplement/anharmonic-controls.csv](data/supplement/anharmonic-controls.csv) | Full and control transition energies in cm⁻¹, signed changes, overlap with the bright state and a physical definition of each control. |
| [data/supplement/atop-8ps-coordinates.npz](data/supplement/atop-8ps-coordinates.npz) | time_fs and relative_CHHH_A contain two branches of relative C,H,H,H coordinates in Å. Used to map the distribution of positions in Figure S4. |
| [data/supplement/atop-space-filling.tif](data/supplement/atop-space-filling.tif) | Raster structural illustration used in Figure S4. Coordinates for quantitative analysis are in DFT-reference-input.json. |
| [data/supplement/directional-force-consistency.csv](data/supplement/directional-force-consistency.csv) | Two environment and six internal generalized-force errors per configuration (meV per unit dimensionless displacement), Cartesian RMS in meV/Å and energy error in meV. Figure S2. |
| [data/supplement/harmonic-consistency.csv](data/supplement/harmonic-consistency.csv) | One-based mode number, both harmonic wavenumbers in cm⁻¹ and their signed difference. Source for the mode comparison in Figure S2. |
| [data/supplement/optical-curvature.json](data/supplement/optical-curvature.json) | Stretch, cross and quadratic matrix-element contributions with the stretch–bend interaction on and off. Trial coefficients in Figure S3 vary the optical operator at fixed potential. |
| [data/supplement/pes_samples.csv](data/supplement/pes_samples.csv) | Mode index, dimensionless displacement, mass-weighted displacement in √u Å, relative energy and slope versus dimensionless displacement in cm⁻¹. |
| [data/supplement/reference.mol](data/supplement/reference.mol) | Molden vibrational output. Includes atomic coordinates, harmonic frequencies and normal displacements used by molden.py for Figures S1 and S4. |
| [data/supplement/refinement.json](data/supplement/refinement.json) | Historical basis and quadrature tests for the original potential. |
| [data/supplement/spectrum-4000fs.csv](data/supplement/spectrum-4000fs.csv) | Wavenumber in cm⁻¹ and normalized original-potential spectrum up to 4 ps. Compare with the longer windows in Figure S3. |
| [data/supplement/spectrum-6000fs.csv](data/supplement/spectrum-6000fs.csv) | Wavenumber in cm⁻¹ and normalized original-potential spectrum up to 6 ps, using the same initial condition as the other windows. |
| [data/supplement/stretch-bend-coordinate-maps.npz](data/supplement/stretch-bend-coordinate-maps.npz) | Projected ground/bright densities, pair potential in meV, node contributions to the gap in cm⁻¹, and overtone strength densities on two internal coordinates. Figures S5–S6. |
| [data/supplement/stretch-cuts.npz](data/supplement/stretch-cuts.npz) | pure_A, A_nonquadratic, pure_E and A_E are potential cuts, with six mode scales. Figure S5 compares the single-coordinate and coupled surfaces. |
| [data/supplement/ueta-reported-infrared-bands.csv](data/supplement/ueta-reported-infrared-bands.csv) | Reported assignment, position (cm⁻¹), measurement temperature (K), resolution, figure and DOI for the Ueta et al. RAIRS comparison. |
| [data/supplement/update-nodes.json](data/supplement/update-nodes.json) | Differences in the A-state gap in cm⁻¹ when changing the node representation. Historical control on the original potential. |
| [data/supplement/window-10000fs-spectra.csv](data/supplement/window-10000fs-spectra.csv) | Normalized intrinsic responses versus cm⁻¹ for 5, 7.5, 8 and 10 ps cut from one history. Used for the window test in Figure S3. |

## Numerical tables and full-precision controls

| File | What it contains and how it is used |
|---|---|
| [data/tables/AE-matched-state-comparison.csv](data/tables/AE-matched-state-comparison.csv) | Observable, value, unit and definition, including how the optically active state pair was selected for the local comparison. |
| [data/tables/five-snapshots.csv](data/tables/five-snapshots.csv) | Times in ps, temperatures in K, original and corrected band positions and spacings in cm⁻¹, for both strongest and intensity-weighted overtone definitions. |
| [data/tables/state-composition.csv](data/tables/state-composition.csv) | Squared coefficients summed by vibrational sector or for individual product configurations. Probabilities are dimensionless. |
| [data/tables/static-stretch-inputs.csv](data/tables/static-stretch-inputs.csv) | All columns are in cm⁻¹ after the adsorbate label. Independent gas references, PBE harmonic and anharmonic values, fixed-geometry potential replacement and measured SFG centres feed compare_static_stretches.py. |
| [data/tables/stretch-bend-blocks.csv](data/tables/stretch-bend-blocks.csv) | Full-precision ground- and bright-level changes and their difference in cm⁻¹ for the resolved operator blocks. |
| [data/tables/table-S10-co-stretch.csv](data/tables/table-S10-co-stretch.csv) | Gas and fixed-atop results and the adsorbed-minus-gas shift in cm⁻¹. Includes experimental references for Table S10. |
| [data/tables/table-S11-functional-curvatures.csv](data/tables/table-S11-functional-curvatures.csv) | Force constants in eV/(u Å²), projected harmonic wavenumbers in cm⁻¹, and frequency changes from energies and forces for Table S11. |
| [data/tables/table-S11-functional-points.csv](data/tables/table-S11-functional-points.csv) | Functional, mode, signed displacement in √u Å, energy relative to each functional’s centre (eV) and generalized force in eV/(√u Å). |
| [data/tables/table-S4-nuclear-windows.csv](data/tables/table-S4-nuclear-windows.csv) | Window in fs, intrinsic maximum and finite-window apparent FWHM in cm⁻¹. Historical widths on the original potential. |
| [data/tables/table-S7-stretch-bend-shift.csv](data/tables/table-S7-stretch-bend-shift.csv) | Matrix-element class, ground-level shift, bright-level shift and transition shift in cm⁻¹ for the stretch–bend switch. |
| [data/tables/table-S8-product-state-couplings.csv](data/tables/table-S8-product-state-couplings.csv) | Channel and symmetry labels, absolute energy separation and coupling singular values in cm⁻¹ for Table S8. |
| [data/tables/table-S9-electronic-response.csv](data/tables/table-S9-electronic-response.csv) | Geometry and integration resolution in meV, nuclear-plus-electronic peak and width and their changes in cm⁻¹ for the 8 ps comparison. |
| [data/tables/zone-centre-phonons.csv](data/tables/zone-centre-phonons.csv) | Phonon frequencies and pole shifts in cm⁻¹, resolution in meV, q weight and the real and imaginary parts of the self-energy in eV for each included channel. |

## Tables at manuscript precision

| File | What it contains and how it is used |
|---|---|
| [data/tables/as-printed/S01.csv](data/tables/as-printed/S01.csv) | Table S1. Symmetry label, one-based slab mode index and zero-point amplitude in √u Å. |
| [data/tables/as-printed/S02.csv](data/tables/as-printed/S02.csv) | Table S2. Corrected static methyl stretch and overtone frequencies and summed overtone strength. |
| [data/tables/as-printed/S03.csv](data/tables/as-printed/S03.csv) | Table S3. Signed full-minus-control shift in cm⁻¹ and squared bright-state overlap for each control. |
| [data/tables/as-printed/S04.csv](data/tables/as-printed/S04.csv) | Table S4. Corrected methyl peaks and infrared spacing on identical environment histories. |
| [data/tables/as-printed/S05.csv](data/tables/as-printed/S05.csv) | Table S5. Percent weight in each vibrational sector for the two states. |
| [data/tables/as-printed/S06.csv](data/tables/as-printed/S06.csv) | Table S6. Matched control frequency and full-minus-control shift in cm⁻¹ for each stretch–bend term removed. |
| [data/tables/as-printed/S07.csv](data/tables/as-printed/S07.csv) | Table S7. Ground and bright level changes and their difference in cm⁻¹. |
| [data/tables/as-printed/S08.csv](data/tables/as-printed/S08.csv) | Table S8. Product-state channels, energy separations and coupling strengths in cm⁻¹. |
| [data/tables/as-printed/S09.csv](data/tables/as-printed/S09.csv) | Table S9. Geometry, electronic terms, integration resolution and changes in the apparent 8 ps spectrum. |
| [data/tables/as-printed/S10.csv](data/tables/as-printed/S10.csv) | Table S10. Results in cm⁻¹ from local harmonic, Morse and direct numerical treatments alongside experimental references. |
| [data/tables/as-printed/S11.csv](data/tables/as-printed/S11.csv) | Table S11. PBE and r²SCAN force constants in eV/(u Å²) and projected shifts in cm⁻¹ from force and energy differences. |
| [data/tables/as-printed/S12.csv](data/tables/as-printed/S12.csv) | Table S12. Original and corrected methyl SFG stretch, RAIRS stretch and overtone, their separation, and fixed-atop CO fundamental in cm⁻¹. |
