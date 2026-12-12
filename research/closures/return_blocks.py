"""Verify periodic-word certificates in four twist traps and two Gaussian FastICA traps.

Python 3.12, python-flint, C++20 with binary64 and round-to-nearest.
The optional --words-only skips construction of the two FastICA trapping sets.
"""
import argparse
from fractions import Fraction
import json
from math import factorial
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

from flint import arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parents[2]
MAPS = ROOT/'results/shape_search_20261121'
sys.path.insert(0, str(ROOT/'research/shape_search_20261121/maps'))
from verify_boxes import frames, column, values, rotate  # noqa: E402

GAUSS = {204: (2, 256, -1), 351: (0, 2048, 1)}
CASES = {2303801: 4, 2401313: 5, 2000254: 14, 2302642: 12, 204: 2, 351: 1}


def require(ok, label):
    if not ok:
        raise ValueError(label)


def read(path):
    return json.loads(path.read_text(encoding='ascii'))


def gauss(X, v, deriv):
    """Homogeneous chart numerator H, normalized by its last component."""
    inv = 1/sum(x*x for x in v)
    H, D = [arb(0) for _ in v], [[arb(0) for k in range(3)] for i in v]
    for a in X:
        t = sum(x*y for x, y in zip(v, a))
        g = t*inv
        r = g*t
        e = (-r/2).exp()
        for i in range(4):
            h = a[i]*t+(r-1)*v[i]
            H[i] += e*h
            if deriv:
                for k in range(3):
                    D[i][k] += e*(a[i]*a[k]+(r-1)*(i==k)+(2*v[i]-h)*g*(a[k]-g*v[k]))
    require(abs(H[3]) > 0, 'chart denominator')
    y = [h/H[3] for h in H[:3]]
    if not deriv:
        return column(y), H[3]
    return column(y), arb_mat([[(D[i][k]-y[i]*D[3][k])/H[3]
                                for k in range(3)] for i in range(3)])


def empirical(case):
    a = read(ROOT / f'results/fastica/follow-01/case-{case}-input.json')
    pivot, scale, sign = GAUSS[case]
    order = [k for k in range(4) if k != pivot] + [pivot]
    require(a['case']==case and a['kind']==1, 'frozen data')
    X = [[arb(row[k]) for k in order] for row in a['X']]
    # The binary64 observations are fixed. No exact whitening is assumed.
    require(all(sum(t*t for t in row) < arb(49)/4 for row in X), 'row radius')
    for i in range(4):
        norm = sum(abs(sum(row[i]*row[k] for row in X)) for k in range(4))
        require(1000*norm < 1001*len(X), 'covariance row')
    v = [arb(a['start'][k]) for k in order]
    for _ in range(19):
        # H is positively homogeneous, divide by the absolute pivot.
        y, h = gauss(X, v, False)
        v = [t*(1 if h>0 else -1) for t in [*values(y),arb(1)]]
    orientation = 1 if v[3]>0 else -1
    seed = column([v[i]/v[3] for i in range(3)])
    require(orientation == 1, 'positive chart after 19 steps')
    print(case, 'pivot sign after 19 steps', orientation, flush=True)

    def evaluate(x, derivative):
        return gauss(X, [*values(x),arb(1)], derivative)

    def grid(executable, boxes):
        from gauss_basins import check_ensemble
        boxes = boxes + check_ensemble(case, a['X'], gauss, require, column, values)
        lines = [f'{len(X)} {scale} {sign}']
        for row in X:
            # Require round-trip to the original dyadic value.
            require(all(arb(float(q))==q for q in row), 'nonbinary input')
            lines.append(' '.join(str(int.from_bytes(struct.pack('>d', float(q)), 'big')) for q in row))
        lines.append(str(len(boxes)+1))
        for x in [seed,*boxes]:
            lo = [int((scale*t).lower().floor().unique_fmpz()) for t in values(x)]
            hi = [int((scale*t).upper().floor().unique_fmpz()) for t in values(x)]
            lines.append(' '.join(map(str,lo+hi)))
        run = subprocess.run([executable], input='\n'.join(lines)+'\n', text=True,
                             stdout=subprocess.PIPE, check=True)
        print(case, run.stdout.strip().replace('\n',' '), flush=True)
    return evaluate, grid


def twist(case):
    file = (MAPS/f'maps/certificates/{case}-box.json' if case in (2303801,2401313)
            else MAPS/f'extension/maps/traps/{case}-0.json')
    raw = read(file)
    packet = raw.get('box', raw)
    require(packet['case']==case and packet['case_order']==CASES[case], 'twist ID')
    base, _, inv = frames(packet)
    params = [arb(a) for a in packet['params']]

    def evaluate(x, derivative):
        J = arb_mat([[int(i==j) for j in range(3)] for i in range(3)]) if derivative else None
        return rotate(values(x), params, J)

    def inside(x):
        return all(abs(v)<1 for v in values(inv[0]*(x-base[0])))
    return evaluate, inside


def validated_paths(rows, m, evaluate, case):
    """Check all return transitions and the separation needed to read the words."""
    N = len(rows)
    require(0 < m < N and all(len(row) == 12 for row in rows), 'invalid frame series')
    c = [column(row[:3]) for row in rows]
    A = [arb_mat([row[3:6],row[6:9],row[9:12]]) for row in rows]
    inv = [M.inv() for M in A]
    unit = column([arb(0,1)]*3)
    boxes = [x+M*unit for x,M in zip(c,A)]
    # Separate the first two closed frames in at least one local coordinate.
    require(any(abs(t)>1 for i,j in ((0,m),(m,0))
                for t in values(inv[i]*(c[j]-c[i])+inv[i]*A[j]*unit)), 'separation')
    for i in range(N):
        y, _ = evaluate(c[i],False)
        _, J = evaluate(boxes[i],True)
        for j in ([0,m] if i in (m-1,N-1) else [i+1]):
            offset = inv[j]*(y-c[j])
            D = inv[j]*J*A[i]
            for k in range(3):
                other = sum(abs(D[k,l]) for l in range(3) if k or l)
                if k:
                    good = abs(offset[k,0])+other < 1
                else:
                    good = abs(D[0,0]) > 1+abs(offset[0,0])+other
                require(good, (case,i,j,k,offset[k,0],D[k,0],other))
    return boxes


def verify(case, executable):
    raw = read(ROOT/f'records/return-{case}.json')
    rows, m = raw['frames'], raw['first']
    N = len(rows)
    require(raw['case']==case and 0<m<N and m%CASES[case]==N%CASES[case]==0, 'block lengths')
    require(all(len(row)==12 for row in rows), 'frame row')
    evaluate, region = empirical(case) if case in GAUSS else twist(case)
    boxes = validated_paths(rows, m, evaluate, case)
    if case not in GAUSS:
        require(any(region(x) for x in boxes[:m]) and any(region(x) for x in boxes[m:]),
                'must visit archived return box within either block')
    # Rational lower bound with exp(-x) >= 1-x+...-x¹³/13! for x>=0.
    h = Fraction(ENTROPY[case],100000)
    def lower(t):
        return sum((-t)**k/factorial(k) for k in range(14))
    require(h>0 and lower(m*h)+lower((N-m)*h)>1, 'entropy inequality')
    print(case, 'lengths', m, N-m, 'entropy >', float(h), flush=True)
    if case in GAUSS and executable:
        region(executable,boxes)


ENTROPY = {2303801: 2900, 2401313: 1190, 2000254: 284, 2302642: 598, 204: 2500, 351: 2630}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--words-only',action='store_true')
    parser.add_argument('--case',type=int,choices=list(CASES))
    args = parser.parse_args()
    ctx.prec = 256
    selected = list(CASES) if args.case is None else [args.case]
    with tempfile.TemporaryDirectory() as tmp:
        exe = None
        if not args.words_only and set(selected)&GAUSS.keys():
            exe = Path(tmp)/'gauss_grid'
            src = Path(__file__).with_name('gauss_grid.cpp')
            subprocess.run(['g++','-std=c++20','-O3','-ffp-contract=off',str(src),'-o',str(exe)],
                           check=True)
        for case in selected:
            verify(case,exe)


if __name__ == '__main__':
    main()
