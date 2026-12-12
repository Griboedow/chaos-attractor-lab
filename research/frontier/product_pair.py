"""Certify a two-component rotor trap, its golden-mean subsystem and a boundary horseshoe.

Python 3.11+ and python-flint 0.9.0. All box endpoints are given in units
of 1/10000. No trajectory files or floating-point parameter guesses are used.
"""
from itertools import product

from flint import arb as A, ctx

ctx.prec = 128
PI = A.pi()
PHASE = -A("1/4").asin()
E = ((9900, 22000), (-1600, 1350), (6550, 6728))
Q = ((10000, 21980), (-1550, 1345), (6555, 6726))
LEFT = ((12400, 14160), (120, 1340), (6650, 6724))
RIGHT = ((16360, 19180), *LEFT[1:])
TWISTS = (69350, 69450)
WEIGHTS = (A(1), A("55/100"), A("32/1000"))
LIMIT = A("98/100")


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def subinterval(bounds, i, n):
    """Enclose the closed i-th n-adic subinterval of the specified range."""
    a, b = bounds
    lo = A(a*(n-i) + b*i)/(10000*n)
    hi = A(a*(n-i-1) + b*(i+1))/(10000*n)
    return (lo+hi)/2 + A(0, (hi-lo)/2)


def cells(box, shape):
    for index in product(*(range(n) for n in shape)):
        yield index, tuple(subinterval(p, i, n) for p, i, n in zip(box, index, shape, strict=True))


def inside(values, box):
    return all(a < 10000*q < b for (a, b), q in zip(box, values, strict=True))


def nested(small, large):
    return all(a < c <= d < b for (a, b), (c, d) in zip(large, small, strict=True))


def two_steps(p, twist, derivatives=False):
    """Return coordinates after F², carrying x directly through the middle step."""
    theta, beta, norm2 = p
    x = (theta-PHASE-beta-2*PI)/(4*twist)
    if derivatives:
        h = 1/(4*twist)
        dx = (h, -h, A(0))
        dt = (A(1), A(0), A(0))
        ds = (A(0), A(0), A(1))
    for sign in (-1, 1):
        radius = (norm2-x*x).sqrt()
        require(radius > 0 and 3+x > 0, "Invalid polar chart")
        sn, cs = theta.sin(), theta.cos()
        y, z = radius*cs, radius*sn
        if sign == -1:
            require(z > A("64/100"), "Upper half-space")
        else:
            require(z < A("-57/100"), "Lower half-space")
        beta = (y/(3+x)).atan()
        theta = PHASE + twist*z + beta + 2*PI*sign
        if sign == -1:
            require(-PI < theta < 0, "Intermediate angle")
        norm2 = A(9)/16 + 3*x/8 + norm2/16
        if derivatives:
            # One column per initial coordinate (theta, beta, squared norm).
            D = (3+x)**2 + y*y
            next_dt, next_db, next_ds, next_dx = [], [], [], []
            for t, s, v in zip(dt, ds, dx, strict=True):
                dr = (s/2-x*v)/radius
                dy, dz = dr*cs-z*t, dr*sn+y*t
                db = ((3+x)*dy-y*v)/D
                next_dt.append(twist*dz+db)
                next_db.append(db)
                next_ds.append(3*v/8+s/16)
                next_dx.append(dz/4)
            dt, ds, dx = next_dt, next_ds, next_dx
        x = z/4
    return (theta, beta, norm2), (dt, next_db, ds) if derivatives else None


def verify_trap(twist):
    for index, p in cells(E, (512, 3, 2)):
        v, _ = two_steps(p, twist)
        require(inside(v, Q), f"Trap return failed at {index}")


def verify_branch(box, sign, twist):
    for index, p in cells(box, (64, 1, 1)):
        v, jac = two_steps(p, twist, derivatives=True)
        require(inside(v[1:], box[1:]), f"Stable coordinates at {index}")
        cross = sum(WEIGHTS[j]*abs(jac[0][j]) for j in (1, 2))
        require(1+cross < LIMIT*sign*jac[0][0], f"Angular row at {index}")
        for w, row in zip(WEIGHTS[1:], jac[1:], strict=True):
            total = sum(weight*abs(h) for weight, h in zip(WEIGHTS, row, strict=True))
            require(total < LIMIT*w, f"Stable row at {index}")
    full = [subinterval(bounds, 0, 1) for bounds in box[1:]]
    lo, hi = [two_steps((A(t)/10000, *full), twist)[0][0] for t in box[0]]
    if sign == 1:
        require(LEFT[0][1] < lo*10000 < RIGHT[0][0], "Left branch lower face")
        require(hi*10000 > RIGHT[0][1], "Left branch upper face")
    else:
        require(lo*10000 > RIGHT[0][1], "Right branch lower face")
        require(hi*10000 < LEFT[0][0], "Right branch upper face")


def verify_basin():
    # Keep the squared norm by its exact recurrence to avoid angular wrapping.
    for i in range(256):
        twist = subinterval((69400, 69450), i, 256)
        x, y, z = [A(k)/10 + A(0, "1e-6") for k in (1, 2, 3)]
        norm2 = x*x+y*y+z*z
        for _ in range(7):
            norm2 = A(9)/16 + 3*x/8 + norm2/16
            angle = PHASE + twist*z
            sn, cs = angle.sin(), angle.cos()
            x, y, z = z/4, ((3+x)*cs-y*sn)/4, ((3+x)*sn+y*cs)/4
        require(3+x > 0, "Invalid inlet angle")
        beta = (y/(3+x)).atan()
        theta = PHASE + twist*z + beta + 2*PI
        norm2 = A(9)/16 + 3*x/8 + norm2/16
        require(inside((theta, beta, norm2), Q), f"Step-eight entry at {i}")


def verify_external():
    """Clip the angular inverse at ±L and rule out contact at its fixed point."""
    twist = subinterval(TWISTS, 0, 1)
    L = A("0.64")
    low, high = A("0.6")-L/10, A("0.6")+L/10
    radius2 = low-L*L/16
    min_y = (radius2-L*L).sqrt()
    require(min_y > 0, "Degenerate symbolic branch")
    arg = (L/radius2.sqrt()).asin()
    beta = (high.sqrt()/(3-L/4)).atan()
    require(twist*L-PHASE+beta+arg < 2*PI, "Unaccounted angular branch")
    lip_r2 = A("0.1")+L/8
    lip_y = (lip_r2+2*L)/(2*min_y)
    lip_beta = (lip_y+high.sqrt()/(4*(3-L/4)))/(3-L/4)
    lip_arg = (1+L*lip_r2/(2*radius2))/min_y
    require((lip_arg+lip_beta)/twist < A("0.63"), "History contraction")
    for m, (a, b) in enumerate(((-6400, -2000), (-1700, 2500), (2700, 6400)), -1):
        lo = (m*PI-PHASE-beta-arg)/twist
        hi = (m*PI-PHASE+beta+arg)/twist
        require(a < 10000*lo and (m == 1 or 10000*hi < b), "Symbol range")

    # An upper contact z_j = L can only occur at symbol +1.
    # This forces y_{j+1} < 0 and increases the available radius at j+2.
    b0 = ((high-L*L).sqrt()/(3-L/4)).atan()
    b1 = (min_y/(3+L/4)).atan()
    r2 = A(9)/16+3*L/32+low/16-L*L/16
    arg2 = (L/r2.sqrt()).asin()
    bound = (PI+PHASE-b1+arg2)/twist
    require(0 < bound < L, "Next-coordinate bound")
    arg1 = (bound/radius2.sqrt()).asin()
    require((PI-PHASE+b0+arg1)/twist < A("0.638"), "Upper contact not excluded")

    # Characteristic polynomial at the zero-symbol fixed point.
    by = twist*A("0.6").sqrt()
    trace = by+A(1)/16

    def characteristic(t):
        return t**3-trace*t**2+(by/16+A(1)/64)*t-A(1)/64

    require(5 < trace < A("5.5"), "Fixed-point trace")
    require(characteristic(A(5)) < 0 < characteristic(A("5.5")), "Large fixed-point multiplier")

    # For any past, append two zero symbols, then prescribe the terminal z.
    u = subinterval((-1700, 2500), 0, 1)
    z = subinterval((6100, 6200), 0, 1)
    norm2 = A(9)/16+3*u/32+subinterval((5360, 6640), 0, 1)/16
    x = u/4
    y = (norm2-z*z-x*x).sqrt()
    require(y > 0, "Terminal sign")
    for sign in (-1, 1):
        require(3+x > 0, "Connection angle")
        beta = (y/(3+x)).atan()
        angle = PHASE + twist*z
        theta = angle + beta + 2*PI*sign
        norm2 = A(9)/16+3*x/8+norm2/16
        sn, cs = angle.sin(), angle.cos()
        x, y, z = z/4, ((3+x)*cs-y*sn)/4, ((3+x)*sn+y*cs)/4
    require(inside((theta, beta, norm2), Q), "Connection does not reach Q")


def main():
    require(nested(Q, E) and nested(LEFT, Q) and nested(RIGHT, Q), "Box nesting")
    for j in range(2):
        twist = subinterval(TWISTS, j, 2)
        verify_trap(twist)
        verify_branch(LEFT, 1, twist)
        verify_branch(RIGHT, -1, twist)
    require(((1+A(5).sqrt())/2).log()/2 > A("0.2406"), "Entropy bound")
    verify_basin()
    verify_external()
    print("B in [6.935, 6.945], two exchanged components, entropy > 0.2406")
    print("External full three-shift on the local basin boundary")
    print("B in [6.940, 6.945], entry at step 8 for the full initial cube")


if __name__ == "__main__":
    main()
