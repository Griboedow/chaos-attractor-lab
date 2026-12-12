"""Case 39. Positive-volume boxes and a prehistory of the portrait start."""
from math import acosh, sqrt, tanh

from flint import arb as A, arb_mat as Matrix, ctx
import numpy as np
from scipy.optimize import brentq

from optimizer_crescent import B, C, R, Z, activation, case, column, parameters, radii, require

# L, M, H select negative increasing, decreasing, positive increasing roots.
# Read left to right, starting at the portrait box.
WORD = (
    "HHHMMMMMMMLLHHHHHMMHMMMMLLHHHHHHMMHMMMLLHHHHHHMMMMLMLLHHHHHHLMMMMLLHHHHH"
    "MMMMMMLLMHHHHMMMMMMLLHHHHHHMMMLMLLHHHHHHMMMMLLMHHHHMMHMMLLHHHHHMHLMMLLHH"
    "HHHMMMLMLLHHHHHMHMMLLHHHHHMHLMLLHHHHHMMMMLLHHHHHMMMMLLHHHHHMMMLLHHHHHMMM"
    "LLHHHHHMMMLLHHHHHMMMLLHHHHHMMMLLHHHHHMMLLHHHMHLHLLHHHHHMHMLLHHHHHLMLLHHH"
    "HHLMLLHHHHHLMLLHHHHHMMLLHHHHHLMLLHHHHH"
)


def root(p, V, side, g, k):
    weight = g*k*p
    offset = k*(V-p)
    w, y = float(weight), float(offset)
    cut = acosh(sqrt(w)) if w > 1 else 0
    left, right = {"L": (y-w-1, -cut), "H": (cut, y+w+1), "M": (-cut, cut)}[side]
    t = A(brentq(lambda z: z-w*tanh(z)-y, left, right))
    # These midpoint Newton iterations only propose an interval center.
    for _ in range(7):
        T = t.tanh()
        t = (t-(t-weight.mid()*T-offset.mid())/(1-weight.mid()*(1-T**2))).mid()
    T = t.tanh()
    derivative = 1-weight*(1-T**2)
    require(abs(derivative) > 0)
    radius = max(abs((t-weight*T-offset)/derivative).upper(), A(2)**(-ctx.prec+10))
    for _ in range(8):
        radius *= 2
        lo, hi = t-radius, t+radius
        band = t+A(0, radius)
        flo, fhi = lo-weight*lo.tanh()-offset, hi-weight*hi.tanh()-offset
        slope = 1-weight*(1-activation(band)**2)
        if ((side == "M" and flo > 0 > fhi and slope < 0)
                or (side != "M" and flo < 0 < fhi and slope > 0
                    and (band > 0 if side == "H" else band < 0))):
            return t-(t-weight*T-offset)/slope
    raise ValueError("unresolved inverse")


def inverse(X, M, V, b, c, e, k, side):
    require(V > 0)
    a, g = 1-b, 1-c
    s = V.sqrt()
    d = e+s
    x = X+M/d
    m = (M-a*x)/b
    p = x*x
    t = root(p, V, side, g, k)
    T = activation(t)
    q = g*k*p*(1-T**2)
    require(abs(1-q) > 0)
    J = 1/(1-q)
    v = p+t/k if side == "M" else V+g*p*T
    require(v > 0)
    # Rows of the differentials with respect to the incoming state.
    dx = Matrix([[1, 1/d, -M/(2*s*d*d)]])
    dm = (Matrix([[0, 1, 0]])-dx*a)/b
    dv = (Matrix([[0, 0, 1]])-dx*(2*x*(q-g*T)))*J
    # Partial derivatives with respect to b, c, e, k.
    u = Matrix([[0, 0, -M/(d*d), 0]])
    w = Matrix([[(x-m)/b, 0, 0, 0]])-u*(a/b)
    r = (Matrix([[0, -p*T, 0, g*p*(1-T**2)*(v-p)]])-u*(2*x*(q-g*T)))*J
    return (column(x, m, v), Matrix([list(dx), list(dm), list(dv)]),
            Matrix([list(u), list(w), list(r)]))


def main():
    ctx.prec = 512
    require(len(WORD) == 326)
    require(16*abs(B.det()) > A("2e-10"))
    archive = case("render")
    y = column(*(A(str(t)) for t in archive["start"]))
    point = [A(str(t)) for t in archive["parameters"]]
    h = column(*(A(0, A(t)) for t in ("3e-7",)*3+radii))
    for i, t in enumerate(archive["start"]):
        require((y[i, 0]+h[i, 0]).contains(A(t)))
    frame = np.diag([1., .125, .5])
    scale = np.linalg.inv(frame)
    P = Matrix(frame.tolist())
    L = Matrix(np.hstack([scale, np.zeros((3, 4))]).tolist())
    selector = Matrix(np.hstack([np.zeros((4, 3)), np.eye(4)]).tolist())
    require(P*L == Matrix(np.hstack([np.eye(3), np.zeros((3, 4))]).tolist()))
    for side in WORD:
        _, D, H = inverse(*(y+P*L*h), *parameters, side)
        y, center_D, _ = inverse(*y, *point, side)
        # QR proposes frames. Inversion and all tests use Arb.
        q = np.linalg.qr(scale@np.array((center_D*P).tolist(), float))[0]
        Q = Matrix(np.round(frame@q, 10).tolist())
        J = Q.inv()
        L = J*D*P*L+J*H*selector
        P = Q
    reached = C*(R*(y+P*L*h)-Z)
    require(all(abs(t) < A(".89") for t in reached))
    print("326 inverse steps. Entire portrait box lies inside the attracting set.")


if __name__ == "__main__":
    main()
