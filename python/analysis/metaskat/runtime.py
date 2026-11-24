"""Small R launcher; core package versions are checked inside worker.R."""
import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
LIBRARY = Path(os.environ.get('METASKAT_R_LIB', HERE.parents[2]/'.local/metaskat/R-library')).resolve()
VERSIONS = {'SKAT': '2.2.5', 'MetaSKAT': '0.90'}


def run_r(mode, args=(), log=None):
    env = dict(os.environ, R_LIBS_USER=str(LIBRARY))
    for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
        env[key] = '1'
    command = ['Rscript', '--vanilla', str(HERE/('install.R' if mode == 'install' else 'worker.R')), mode, *map(str, args)]
    if log is None:
        subprocess.run(command, env=env, check=True)
    else:
        with Path(log).open('w') as stream:
            subprocess.run(command, env=env, stdout=stream, stderr=subprocess.STDOUT, check=True)
