"""Validate periodic sources and saddles in the three-, four- and five-ring traps."""
import json
from math import gcd
from pathlib import Path

from flint import acb, arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parents[2]
TRAPS = ROOT/'results/wow_search_20261122/symmetry/annuli.json'
# Case, first return modulo symmetry, rotation, Newton seed, type.
CERTIFICATES = [
    (5529, 104, 9, 0.38542066715333456, -0.01346872302835368, 'saddle'),
    (5529, 284, -10, -0.05547076979597398, 0.3723040514996373, 'source'),
    (5529, 416, 0, -0.26753877582647023, -0.2686408347080502, 'source'),
    (205188, 117, -10, 0.051139050811518656, 0.1854858317351525, 'source'),
    (205188, 129, 7, -0.0301050209267041, -0.18404381071086034, 'source'),
    (205188, 258, -4, 0.06387287415798969, -0.1994723853915942, 'saddle'),
    (202080, 255, -2, 0.24264611244549275, 0.04307280068776794, 'saddle'),
    (202080, 255, -2, 0.018673892867892134, 0.24510678225379087, 'source'),
]


def need(test, label):
    if not test:
        raise ValueError(label)


def column(z):
    return arb_mat(2, 1, [z.real, z.imag])


def derivative(x, y):
    return arb_mat(2, 2, [x.real, y.real, x.imag, y.imag])


def verify(case, m, j, x, y, kind):
    record = json.loads(TRAPS.read_text())[str(case)]
    n, l, a, b, g, w, h, r, t = map(float.fromhex, record['binary64_hex'])
    need(n.is_integer() and n >= 3, 'symmetry')
    n = int(n)
    b, g = arb(b), arb(g)
    rings = record['annuli']
    need(m % len(rings) == 0, 'return time')
    base, radial, high = acb(l, w), acb(a, h), acb(r, t)
    eye = arb_mat([[1, 0], [0, 1]])

    def run(start, *, approximate=False, check=False):
        z, matrix = start, eye
        sine, cosine = (-2*arb(j)/n).sin_cos_pi()
        turn = acb(cosine, sine)
        for k in range(m):
            if check:
                lo, hi = map(arb, rings[k % len(rings)])
                need(lo < abs(z) < hi, ('phase', k))
                if k:
                    need(abs(z**n-start**n) > 0, ('early rotated return', k))
            u = z.conjugate()
            v = u**(n-2)
            v1 = u*v
            zn = z**n
            radius2 = z.real*z.real+z.imag*z.imag
            scale = base+radial*radius2+b*zn.real
            # Wirtinger derivatives and their real-coordinate columns.
            dz = scale+radial*radius2+(n*b/2)*zn
            du = radial*z*z+(n*b/2)*z*v1+g*(n-1)*v+high*(2*n-1)*v1*v1
            matrix = derivative(dz+du, acb(0, 1)*(dz-du))*matrix
            z = scale*z+g*v1+high*u*v1*v1
            if approximate:
                z = acb(z.real.mid(), z.imag.mid())
                matrix = arb_mat(2, 2, [v.mid() for v in matrix.entries()])
        return column(turn*z-start), derivative(turn, acb(0, 1)*turn)*matrix

    # These midpoint iterations only propose a center. The proof below
    # recomputes all values and derivatives with outward rounding throughout.
    center = acb(x, y)
    for bits in (160, 160, 160, 160, 160, 160, 240, 380, 610, 1000, 1700, 3100, 5200, 5200):
        ctx.prec = bits
        value, matrix = run(center, approximate=True)
        move = (matrix-eye).inv()*value
        z = center-acb(move[0, 0], move[1, 0])
        center = acb(z.real.mid(), z.imag.mid())

    ctx.prec = 5400
    eps = arb(2)**-2600
    unit = arb(0, eps)
    value, d0 = run(center)
    _, d = run(center+acb(unit, unit), check=True)
    bmat = (d0-eye).inv()
    need(abs(bmat.det()) > 0, 'preconditioner')
    error = bmat*value
    linear = eye-bmat*(d-eye)
    for i in range(2):
        need(abs(error[i, 0])+eps*sum(abs(linear[i, k]) for k in range(2)) < eps,
             ('interval Newton', case, m, i))
    tr = d[0, 0]+d[1, 1]
    det = d.det()
    plus, minus = 1-tr+det, 1+tr+det
    if kind == 'source':
        need(abs(det) > 1 and plus*det > 0 and minus*det > 0, 'source')
    else:
        need(kind == 'saddle' and plus*minus < 0 and abs(det) > 0, 'saddle')
    print(case, m, j, 'period', m*n//gcd(n, j), kind,
          'trace', tr.str(9), 'det', det.str(9), flush=True)


if __name__ == '__main__':
    for certificate in CERTIFICATES:
        verify(*certificate)
