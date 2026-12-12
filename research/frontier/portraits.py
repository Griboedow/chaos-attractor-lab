"""Build the frontier portraits. Print manifest entries outside the checkout."""
from pathlib import Path
import argparse
import json
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT/'tools'))
from animate_portraits import render as movie  # noqa: E402
from render_portraits import camera, render  # noqa: E402

DATA = ROOT/'results/frontier'
DEST = ROOT/'docs/assets/portraits'
# Report, figure title, panel labels, elevation, whether to animate.
PAIRS = {
    'shells': ('projection-shells', 'A sphere and a surface of genus 53', (1,54), 27, True),
    'linked': ('flow-knots', 'Linked sections of coexisting attractors', (1,7), 83, True),
    'combs': ('combs', 'One signal and two branching patterns', (1,2), 90, False),
    'rotor': ('rotor', 'A tunnel at finite resolution', (32,256), 28, False),
    'volume': ('volume', 'Positive volume and zero volume', (1,2), 54, False),
    'cables': ('product-cables', 'One cable and twenty-seven components', (5,27), 70, False),
}


def sample(family, case):
    if family=='shells':
        from projection_shells import sample as shell
        return shell(case), shell(case,6000)
    if family=='linked':
        from flow_knots import DESIGNS, section_cloud
        states,labels = section_cloud(DESIGNS[case])
        # Each basin contributes equally to the separate, shorter rotation.
        n = 6000//DESIGNS[case].n
        short = np.vstack([states[labels==i][:n] for i in range(DESIGNS[case].n)])
        return states,short
    if family=='cables':
        from product_cables import sample as cable
        return cable(case,400000),None
    if family=='combs':
        s = np.mod(np.arange(1,300001)*(np.sqrt(5)-1)/2,1)
        n = -np.ceil(np.log2(s))-1
        a = 2**(-n-1)
        v = 6*s-3*a
        z = np.where((case==2)&(n%2==1),np.minimum(np.minimum(v,a),3*a-v),0)
        x = np.where(s>=.5,2-2*s,a+np.maximum(0,v-2*a)+z)
        y = np.where(s>=.5,0,np.maximum(0,np.minimum(v,2*a-v))-z)
        return np.column_stack((x,y,np.zeros_like(x))),None
    if family=='rotor':
        from rotor import sample as rotor
        return rotor(case),None
    if family=='volume':
        from volume import sample as volume
        return volume(case),None
    raise KeyError(family)


def prepare(family):
    report,title,pair,elevation,animate = PAIRS[family]
    code = 'frontier-'+family
    source = f'docs/assets/portraits/{code}.png'
    study = dict(id=code, title=title, group='Exact constructions',
                 report=f'docs/frontier-{report}.md', source_portrait=source,
                 description='The linked proof specifies the sampled set and the dynamics.',
                 panels=[], coordinates=f'Cartesian orthographic projection at {elevation} degrees elevation.')
    if animate:
        study.update(featured=True,animation_panels=[])
    DATA.mkdir(parents=True,exist_ok=True)
    view = camera(elevation,-90 if family=='combs' else -45)
    for case in pair:
        points,short = sample(family,case)
        if points.ndim!=2 or points.shape[1]!=3 or not np.isfinite(points).all():
            raise ValueError(f'Bad coordinate sample {case}')
        center = (points.min(0)+points.max(0))/2
        xy = (points-center)@view.T
        half = np.abs(xy).max()*1.04
        h = np.histogram2d(*xy.T,bins=760,range=[[-half,half]]*2)[0].T[::-1]
        if h.sum()!=len(points):
            raise ValueError('Clipped points')
        path = DATA/f'{family}-{case}.npz'
        np.savez_compressed(path,histogram=h.astype('<u4'),projection=view,center=center,half=half)
        study['panels'].append(dict(label=str(case),source=path.relative_to(ROOT).as_posix(),
                                    key='histogram',mode='histogram'))
        if animate:
            motion = DATA/f'{family}-{case}-rotation.npz'
            meta = motion.with_suffix('.json')
            np.savez_compressed(motion,states=short)
            meta.write_text(json.dumps(dict(basis=np.eye(3).tolist(),center=center.tolist(),
                                           projection=view.tolist()),indent=2)+'\n')
            study['animation_panels'].append(dict(source=motion.relative_to(ROOT).as_posix(),
                metadata_source=meta.relative_to(ROOT).as_posix(),key='states',last_count=len(short)))
        if path.stat().st_size>=262144 or (animate and motion.stat().st_size>=262144):
            raise ValueError('Move the input outside Git')
    return study


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('families',choices=list(PAIRS),nargs='+')
    for family in parser.parse_args().families:
        study = prepare(family)
        still = render(study,DEST)
        subprocess.run([sys.executable,str(ROOT/'tools/render_dates.py'),'record',
                        still['file']],check=True)
        packet = dict(catalog=study,still=still)
        if study.get('featured'):
            packet['movie'] = movie(study,DEST)
        print(json.dumps(packet),flush=True)


if __name__=='__main__':
    main()
