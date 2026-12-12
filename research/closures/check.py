"""Run one or more archived verification suites in isolated Python processes."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SUITES = {
    'rings': ['annuli'],
    'returns': ['return_blocks'],
    'projection': ['projection', 'projection_cube', 'projection_sites', 'projection_valuation'],
    'product': ['product'],
    'optimizer': ['optimizer_ribbons', 'optimizer_cold', 'optimizer_adamax', 'optimizer_switch', 'optimizer_wings', 'optimizer_rates'],
    'controllers': ['steps_runge_kutta', 'steps_threshold'],
    'sinkhorn': ['steps_sinkhorn', 'steps_shadow'],
    'flows': ['flows_sync', 'flows_slider', 'flows_optical', 'flows_entropy'],
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite', choices=SUITES, action='append',
                        help='repeat to select several suites, default runs every suite')
    suites = parser.parse_args().suite or list(SUITES)
    environment = {**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'}
    # Some earlier verifiers rely on assert. Never run with -O.
    environment.pop('PYTHONOPTIMIZE', None)
    if not __debug__:
        parser.error('run the checker without -O')
    for suite in suites:
        for name in SUITES[suite]:
            path = HERE / (name + '.py')
            print(f'[{suite}] {path.name}', flush=True)
            subprocess.run([sys.executable, str(path)], cwd=ROOT, env=environment, check=True)
    print(f'Passed {sum(len(SUITES[k]) for k in suites)} verifiers across {len(suites)} suites.')


if __name__ == '__main__':
    main()
