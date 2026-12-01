"""Check archived input hashes, recalculate band positions, and render Figs. 1–4 and S1–S7."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--check-only',action='store_true',help='Verify inputs and spectral results without rendering the figures.')
args=parser.parse_args()
for line in (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
    digest, name = line.split('  ',1)
    with (ROOT/name).open('rb') as stream:
        if hashlib.file_digest(stream,'sha256').hexdigest()!=digest:
            raise ValueError(f'SHA-256 mismatch: {name}')
scripts=['check_bands','co_optics']
if not args.check_only:
    scripts+=['rebuild_wavefunction_maps','plot_molecular_potential_tests','plot_dft_reference','redesign_numerical_figures',
              'plot_weak_band_sensitivity','plot_atop_surface','plot_stretch_state_matching']
for script in scripts:
    subprocess.run([sys.executable,str(ROOT/'analysis'/(script+'.py'))],cwd=ROOT,check=True)
