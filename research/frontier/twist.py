"""Certify four twist maps, a second attracting set and basin decisions."""
import argparse
from fractions import Fraction
import hashlib
import json
from math import factorial
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

from flint import arb, arb_mat, ctx
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent/'closures'))
from return_blocks import column, require, rotate, validated_paths, values  # noqa: E402

BOUNDS = {1709:535, 3254:4199, 2603268:3612, 3203938:3141}
SOURCE = ROOT/'results/twist-geometry'
SCALE = 2048
EYE = [[int(i==j) for i in range(3)] for j in range(3)]


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def parameters(case):
    if case in (1709,3254):
        rows = read(SOURCE/'candidates.json')['candidates']
        return next(r['parameters'] for r in rows if r['id']==case)
    data = read(ROOT/f'results/shape_search_20261121/maps/checks/{case}.json')
    require(data['case']==case, 'case')
    return data['params']


def check_paths(case):
    raw = read(ROOT/f'records/frontier-twist-{case}.json')
    p = list(map(arb, parameters(case)))
    require(0<p[0]<1 and raw['case']==case and len(p)==10, 'twist parameters')
    m, index, rows = (raw[name] for name in ('first','marker','frames'))
    n = len(rows)-m
    require(m<=index<m+n, 'long path marker')

    def step(x, derivative):
        return rotate(values(x), p, arb_mat(EYE) if derivative else None)
    boxes = validated_paths(rows,m,step,case)
    for j,box in enumerate(boxes):
        require(sum(t*t for t in values(box))<1, (case,'unit ball',j))
        if j != index:
            require(any(abs(t)>0 for t in values(box-boxes[index])),(case,'marker',j))
    h = Fraction(BOUNDS[case],100000)
    def lower(t):
        return sum((-t)**k/factorial(k) for k in range(36))
    require(h>0 and lower(m*h)+lower(n*h)>1, 'entropy inequality')
    print(case, 'lengths', m, n, 'marker',index, 'entropy >', float(h), flush=True)
    return boxes


def period_three(p):
    # The coordinates below propose a center and a real basis.
    c = column([-.17647757555864282,-.12655857017900773,-.008066014544079375])
    V = arb_mat([[.331994,.345763,-.051862],[-.259649,.120999,.465453],
                 [.829560,0.,.883552]])
    W = V.inv()
    radius = arb(10)**-8
    u, J = c+V*column([arb(0,radius)]*3), V
    center = c
    for _ in range(3):
        require(u[1,0] < -arb(1)/16, 'separate from sail')
        center,_ = rotate(values(center),p)
        u,J = rotate(values(u),p,J)
    initial = c+V*column([arb(0,radius)]*3)
    require(abs((rotate(values(initial),p)[0]-initial)[0,0])>0, 'proper period')
    Q = W*J
    gram = Q.transpose()*Q
    for k in range(3):
        require(sum(abs(gram[k,j]) for j in range(3)) < (arb(82)/100)**2, 'norm')
    require(sum(abs(v) for v in values(W*(center-c))) < radius/10, 'residual')
    return c,W,radius


def starts():
    # Match the first block of the original 96-row generator exactly.
    x = np.random.default_rng(20261105).uniform(-2,2,(96,3))[:32]
    digest = hashlib.sha256(x.astype('<f8').tobytes()).hexdigest()
    require(digest=='c4f757d5febc42ffc00a19220335872fc8a32b3308cdb071de0f6a6ec02d5b8d',
            'changed starts')
    return x


def cell(x):
    bounds = []
    for side in ('lower','upper'):
        for t in values(x):
            q = getattr(SCALE*t,side)().floor().unique_fmpz()
            require(q is not None, 'entry cell')
            bounds.append(str(q))
    return ' '.join(bounds)


def check_sail(boxes):
    data = parameters(1709)
    require(data[7:]==[0,0,0], 'linear twist')
    p = list(map(arb,data))
    c,W,radius = period_three(p)
    ctx.prec = 2200
    period, irregular = [], []
    for i,x in enumerate([[.1,.2,.3],*starts()],start=-1):
        u = column(list(map(float,x)))
        for t in range(451):
            if abs(u[0,0]-c[0,0])<arb(1)/10000:
                if sum(v*v for v in values(W*(u-c)))<radius*radius:
                    period.append(i)
                    break
            if t==450:
                irregular.append((i,cell(u)))
                break
            u,_ = rotate(values(u),p)
    print('Sink',period,'candidate sail entries',[i for i,_ in irregular],flush=True)
    require(period==[1,3,5,7,9,11,12,17,19,22,23,24,27,28,31], 'periodic lanes')
    archived = read(SOURCE/'summary.json')['candidates'][0]
    require(archived['id']==1709, 'wrong numerical summary')
    observed = {v['lane'] for v in archived['regular_basin_outcomes']}
    require(len(observed)==14 and set(period)^observed=={1,6,7,11,13,18,27,28,30},
            'different numerical report')
    require(irregular[0][0]==-1 and len(irregular)==18, 'primary start')
    bits = [str(int.from_bytes(struct.pack('>d',v),'big')) for v in data[:7]]
    entries = [v for _,v in irregular]+[cell(u) for u in boxes]
    payload = '\n'.join(bits+[str(len(entries))]+entries)+'\n'
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'sail'
        subprocess.run(['g++','-std=c++20','-ffp-contract=off','-O3',str(HERE/'sail.cpp'),
                        '-o',str(exe)],check=True)
        subprocess.run([exe],input=payload,text=True,check=True)
    print('All remaining starts and every symbolic box lie in the same grid.',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--paths-only', action='store_true')
    args = parser.parse_args()
    ctx.prec = 256
    frames = {case:check_paths(case) for case in BOUNDS}
    if not args.paths_only:
        check_sail(frames[1709])


if __name__ == '__main__':
    main()
