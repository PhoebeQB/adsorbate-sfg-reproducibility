"""Recalculate band positions, compare the static corrections and render the figures."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--check-only',action='store_true',help='Verify inputs and spectral results without rendering the figures.')
args=parser.parse_args()
scripts=['check_bands','co_optics','compare_static_stretches','check_corrected_convergence']
if not args.check_only:
    scripts+=['rebuild_wavefunction_maps','plot_molecular_potential_tests','plot_dft_reference','redesign_numerical_figures',
              'plot_weak_band_sensitivity','plot_atop_surface','plot_stretch_state_matching',
              'plot_methyl_molecular_origins']
for script in scripts:
    subprocess.run([sys.executable,str(ROOT/'analysis'/(script+'.py'))],cwd=ROOT,check=True)
