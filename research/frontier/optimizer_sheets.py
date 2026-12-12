"""Finite capture and an expanding Adamax subsystem. Python 3.12, python-flint 0.9."""
import json
from pathlib import Path

from flint import arb as A, arb_mat as Matrix, ctx
import numpy as np


DATA = Path(__file__).resolve().parents[2] / "results/adamax-geometry/render/analysis.json"


class Unresolved(Exception):
    pass


def require(ok):
    if not ok:
        raise Unresolved("insufficient interval bound")


def column(*x):
    return Matrix([[v] for v in x])


def max_norm_bound(M, q):
    # Positive definiteness of q^2 I - M^T M in dimension two.
    x, y, u, v = M
    p = q*q - x*x - u*u
    r = q*q - y*y - v*v
    return p > 0 and p*r > (x*y + u*v)**2


def cubic(X, M, b, c, e):
    """Enclose the root on the increasing, strictly convex right tail."""
    a = 1-b
    c2 = -X-e
    c1 = -M-(M-a*X)*c/b
    c0 = M*a*c/b

    def value(t):
        return t*(t*(t/c+c2)+c1)+c0

    def slope(t):
        return t*(3*t/c+2*c2)+c1

    # These midpoint iterations only propose a bracket.
    t = A(".8")
    for _ in range(14):
        require(abs(slope(t)) > 0)
        t = (t-value(t)/slope(t)).mid()
    require(abs(slope(t)) > 0)
    radius = max(abs(value(t)/slope(t)).upper(), A(2)**(-ctx.prec+10))
    for _ in range(9):
        radius *= 2
        band = t+A(0, radius)
        if (value(t-radius) < 0 < value(t+radius)
                and slope(band) > 0 and 3*band/c+c2 > 0):
            return t-value(t)/slope(band)
    raise Unresolved("cubic root")


def inverse(y, symbol, parameters, check_sign=False):
    """One or two true updates backwards between consecutive strict resets."""
    if symbol in "Abs":
        reflected = symbol.translate(str.maketrans("Abs", "Bar"))
        point, J = inverse(-y, reflected, parameters)
        return -point, J
    b, c, e = parameters
    a = 1-b
    X, M = y
    j, k = Matrix([[1, 0]]), Matrix([[0, 1]])
    if symbol == "r":
        U = cubic(X, M, b, c, e)
        x = U/c-e
        require(x > 0)
        z = X+M/U
        require(abs(z)+e < U)
        if check_sign:
            require(z < 0)
        m = ((M-a*z)/b-a*x)/b
        denominator = 3*U**2/c-2*(X+e)*U-M-(M-a*X)*c/b
        require(denominator > 0)
        dx = (j*(U**2-a*c/b*U)+k*((1+c/b)*U-a*c/b))/denominator/c
        dm = ((k-(j+k/U-dx*(c*M/U**2))*a)/b-dx*a)/b
    else:
        require(symbol in "aB")
        sign = 1 if symbol == "a" else -1
        P = sign*X+e
        D = P**2+4*sign*M
        require(D > 0)
        U = (P+sign*D.sqrt())/2
        require(U > e and abs(2*U-P) > 0)
        x = sign*(U-e)
        m = (M-a*x)/b
        dx = (j*U+k)/(2*U-P)
        dm = (k-dx*a)/b
    require(abs(X)+e > c*U and abs(X) > 0)
    return column(x, m), Matrix([list(dx), list(dm)])


def polygon():
    # Physical reset coordinates are Z+B*t. The polygon is D*t <= H.
    D = Matrix([[1000, 0], [966, 259], [866, 500], [707, 707], [500, 866], [259, 966],
                [0, 1000], [-259, 966], [-500, 866], [-707, 707], [-866, 500], [-966, 259]])
    D = Matrix(D.tolist()+(-D).tolist())
    H = column(67524, 64959, 66185, 63285, 58159, 55885, 52911, 49800,
               43584, 34741, 25564, 66635, 116386, 158313, 189829, 208445,
               212929, 203009, 179234, 145568, 118569, 115382, 104583, 86872)/1000
    Z = column("-1.85", ".56")
    B = Matrix([[1, 0], [".053", ".13"]])
    return Z, B, D, H


def expanding(parameters):
    Z, B, D, H = polygon()
    C = B.inv()
    require(all(t > 0 for t in H-D*column(A(0, ".01"), A(0, ".01"))))
    require(all(H[i, 0] < 250 for i in [0, 6, 12, 18]))

    def check(center, offset, word):
        p = Z+B*center
        J = B
        for symbol in word:
            _, J0 = inverse(p+J*offset, symbol, parameters, check_sign=True)
            p, _ = inverse(p, symbol, parameters)
            J = J0*J
        require(max_norm_bound(C*J, A(".84")))
        # The folded inverse is -p. Apply facet normals before boxing.
        require(all(t > 0 for t in H-D*C*(-p-Z)+(D*C*J)*offset))

    for word in ["raaaaaaa", "Baaaaaaaa"]:
        pending = [(column(0, 0), A(".25"), 0)]
        count = 0
        while pending:
            center, radius, depth = pending.pop()
            offset = column(A(0, radius), A(0, radius))
            if any(t < 0 for t in H-D*(center+offset)):
                continue
            try:
                check(center, offset, word)
                count += 1
            except Unresolved:
                require(depth < 16)
                for i in [-1, 1]:
                    for j in [-1, 1]:
                        child = center+column(i, j)*(radius/2)
                        pending.append((child, radius/2, depth+1))
        require(count > 0)
        print(word, count, "closed boxes certified")


def capture(case, parameters, start):
    b, c, e = parameters
    a = 1-b
    x, m, u = map(A, start)
    r = A(0, A("1e-5"))
    X, M, U = x+r, m+r, u+r
    require(U > 0)
    if case == 847:
        require(abs(X)+e < c*U)
        m, u = b*m+a*x, c*u
        x -= m/u
        M, U = b*M+a*X, c*U
        X -= M/U
        d = a/(2*(1+b))
        Z = column(d-e, -2*d*(d-e))
        B = Matrix([[1, 0], ["-.029", ".639"]])
        rad = A(0, A(".0005"))
        _, J = inverse(Z+B*column(rad, rad), "b", parameters)
        require(max_norm_bound(B.inv()*J*B, A(".99")))
        word = "ar"+"ba"*100
    else:
        require(case == 4099)
        Z, B, D, H = polygon()
        word = ("braaaaasbbbbraaaaasbbbbbraaaaasbbbbbbraaaaaasbbbbbbB"
                "raaaaaasbbbbbbbraaaaaaasbbbbbbbraaaaaaasbbbbbbb")
    require(abs(X)+e > c*U)
    p = column(x, m)
    h = column(X, M)-p
    C = B.inv()
    P, L = B, C
    for symbol in word:
        _, J = inverse(p+P*L*h, symbol, parameters)
        p, J0 = inverse(p, symbol, parameters)
        # QR proposes frames. All enclosures and inverses use Arb.
        raw = np.array((C*J0*P).tolist(), dtype=float)
        Q = B*Matrix(np.round(np.linalg.qr(raw)[0], 10).tolist())
        L = Q.inv()*J*P*L
        P = Q
    reached = C*(p-Z)+C*P*L*h
    if case == 847:
        require(sum(t*t for t in reached) < A(".0005")**2)
    else:
        require(all(t > 0 for t in H-D*reached))
    print("Case", case, len(word), "reset intervals,", len(word)+sum(s in "rs" for s in word),
          "updates in prehistory")


def main():
    rows = json.loads(DATA.read_text())["runs"]
    require([row["id"] for row in rows] == [847, 4099])
    for row in rows:
        ctx.prec = 1300
        parameters = list(map(A, row["parameters"]))
        capture(row["id"], parameters, row["start"])
        if row["id"] == 4099:
            ctx.prec = 104
            expanding(parameters)


if __name__ == "__main__":
    main()
