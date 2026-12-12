"""Generate compact numerical inputs. Rendering uses the project portrait tools."""
from pathlib import Path
import importlib
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tools'))
from render_portraits import camera, render
from animate_portraits import render as animate
import subprocess

FOLDER = ROOT / 'results' / 'atlas'
IMAGES = ROOT / 'docs' / 'assets' / 'portraits'
PAIRS = {'solenoid': (7, 19), 'graph': (4, 17), 'lace': (1, 2)}
COUNT = 400_000
MOTION = 5000


def prepare(family, pair):
    module = importlib.import_module(family)
    FOLDER.mkdir(exist_ok=True, parents=True)
    still = f'docs/assets/portraits/atlas-{family}.png'
    study = dict(id='atlas-'+family, title={
        'solenoid':'Equal dimension, different solenoids',
        'lace':'Spatial sections of tent maps',
        'graph':'Rough attracting tori'}[family],
        group='Exact constructions', report=f'docs/atlas-{family}.md',
        source_portrait=still, description='Mixing and attraction are proved for both parameter sets.',
        panels=[], coordinates='Orthographic view of '+('the central section.' if family == 'lace' else 'the embedded state.'))
    for i in pair:
        row = module.records()[i-1]
        q = module.points(row, COUNT)
        assert np.isfinite(q).all() and q.shape == (COUNT,3)
        center = (q.min(0) + q.max(0))/2
        xy = (q-center) @ camera().T
        half = np.abs(xy).max()*1.04
        h = np.histogram2d(*xy.T, bins=760, range=[[-half,half]]*2)[0].T[::-1]
        assert h.sum() == COUNT
        file = FOLDER / (row['id']+'.npz')
        # A complete density plot is small even at 400k samples. The separate
        # animation uses all states of its own shorter, unthinned run.
        data = dict(histogram=h.astype('<u4'), projection=camera(), center=center, half=half)
        if family == 'solenoid':
            data['states'] = module.points(row, MOTION)
            meta = file.with_suffix('.json')
            meta.write_text(json.dumps(dict(basis=np.eye(3).tolist(), center=center.tolist(),
                projection=camera().tolist()), indent=2)+'\n')
            study['featured'] = True
            study.setdefault('animation_panels', []).append(dict(source=file.relative_to(ROOT).as_posix(),
                metadata_source=meta.relative_to(ROOT).as_posix(), key='states', last_count=MOTION))
        np.savez_compressed(file, **data)
        assert file.stat().st_size < 256*1024, file
        study['panels'].append(dict(label=str(i), source=file.relative_to(ROOT).as_posix(),
                                    key='histogram', mode='histogram'))
    return study


if __name__ == '__main__':
    # Always print receipts outside the repository. Do not overwrite the
    # full catalog manifests with a partial render.
    for family in sys.argv[1:]:
        study = prepare(family, PAIRS[family])
        static = render(study, IMAGES)
        subprocess.run([sys.executable, str(ROOT/'tools/render_dates.py'), 'record',
                        static['file']], check=True)
        packet = dict(catalog=study, still=static)
        if study.get('featured'):
            packet['movie'] = animate(study, IMAGES)
        print(json.dumps(packet), flush=True)
