"""Replay the numerical and interval checks for the shape lab.

The fast suite avoids long trajectories and large subdivisions. Lean replays
have a separate toolchain and are documented in the individual reports.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SUITES = {
    'observability': ['normalization', 'one_path', 'grid_law', 'sampling',
                      'information', 'symmetry', 'actuator'],
    'interventions': ['kick', 'pulses', 'hidden_types', 'thin', 'noise', 'cubic',
                      'four_links', 'scattering', 'few_links'],
    'observations': ['five', 'transplant', 'loop_cost', 'twelve', 'plykin', 'solid', 'paired', 'many'],
    'quick': ['basins', 'twins', 'polynomial', 'polynomial_small', 'holonomy', 'marked', 'cover_degrees', 'rotor', 'volume', 'product_cables', 'flow_knots check',
              'flow_framing', 'product_pair', 'cascade 5 64 192'],
    'starts': ['site_horseshoes', 'site_periods', 'torus_starts', 'residual_tori', 'residual_products', 'discrete_yogi'],
    'windows': ['polynomial 3 17 42 100 192', 'islands', 'cascade', 'return_view', 'twist'],
    'geometry': ['projection_shells --diagnostics', 'product_rings', 'projection_spheres',
                 'projection_return', 'projection_gate', 'projection_starts', 'product_constellation', 'projection_scroll'],
    'optimizer': ['optimizer_crescent', 'optimizer_peak', 'optimizer_interior',
                  'optimizer_sheets', 'optimizer_wing_basin', 'optimizer_crown',
                  'optimizer_dimension', 'optimizer_switches'],
    'controllers': ['steps_graph', 'steps_rounding', 'steps_phase', 'steps_positive',
                    'steps_trace', 'steps_cells', 'steps_escape', 'steps_mirror'],
    'flows': ['flow_sync', 'flow_eight', 'flow_eight --regular', 'flow_bands', 'flow_triplet'],
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite',action='append',choices=SUITES,
                        help='repeat to select suites, default runs every suite')
    suites = parser.parse_args().suite or list(SUITES)
    if not __debug__:
        parser.error('run without optimization, some verifiers use assertions')
    env = {**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'}
    env.pop('PYTHONOPTIMIZE',None)
    checks = 0
    for suite in suites:
        for command in SUITES[suite]:
            name,*args = command.split()
            file = HERE/(name+'.py')
            t = time.monotonic()
            print(f'[{suite}] {command}',flush=True)
            subprocess.run([sys.executable,str(file),*args],cwd=ROOT,env=env,check=True)
            print(f'Passed {command} in {time.monotonic()-t:.1f} seconds',flush=True)
            checks += 1
    print(f'Passed {checks} checks across {len(suites)} suites.')


if __name__=='__main__':
    main()
