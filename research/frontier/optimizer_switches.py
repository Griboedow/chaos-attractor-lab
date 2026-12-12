"""Variable-duration crossings for docs/frontier-optimizer-switch.md."""
from fractions import Fraction

import numpy as np
from flint import arb as A, arb_mat as Matrix, ctx

ctx.prec = 128

# Chart origin, columns of the chart written as a matrix, three half-widths,
# strips (left, right, sign of left face image, strict branch word), entropy,
# bounds on derivative norms and transverse dimension exponent.
CASES = {
    44: (
        (0.028770145056769253, 0.4958280871436, 0.1),
        [0.34045493975640084, -0.28818828032119115, 0.11912658213714997],
        [[0.9158866215914888, -0.3483128722497065, 0.044542159888098364],
         [-0.30782166305493475, 0.8839380539172138, -0.9989009550190163],
         [-0.2576771626353863, -0.31198022351137666, 0.01459034114063787]],
        (0.01, 0.01, 0.001),
        [(-0.0007333333333333324, 0.0006666666666666678, 1, '1011'),
         (-0.0019000000000000006, -0.0013500000000000005, -1, '10110110101101')],
        '0.08727', (24, 165), '0.17'
    ),
    7590: (
        (0.7993178686406464, 0.17948984372805632, 1.4848448093079407e-6),
        [-0.030112286567983416, 0.004833968346555625, 0.0028946456526786697],
        [[0.9441391594741083, -0.5618454222494137, 0.6997353061427188],
         [-0.038853723054718826, 0.03899300666132244, -0.11309484240600033],
         [0.026619720634748358, 0.08039392746253474, -0.04365883837969172]],
        (0.004, 0.0016, 0.0004),
        [(-0.002306666666666667, -0.0022333333333333337, 1, '1100111'),
         (0.0009399999999999999, 0.000993333333333333, 1, '111100111')],
        '0.08711', (500, 12000), '0.09'
    )
}


def require(condition):
    if not condition:
        raise ArithmeticError("crossing check failed")


def col(*entries):
    return Matrix([[v] for v in entries])


def verify(case):
    parameters, origin, chart, widths, strips, rate, bounds, exponent = CASES[case]
    b, c, e = (A(x).union(A(str(x))) + A(0, A("1e-7")) for x in parameters)
    require(0 < b < 1 and 0 < c < A(1)/2 and e > 0)
    param = col(b, c, e)
    mid = col(*(x.mid() for x in param))
    deviation = param-mid
    Z, B = col(*origin), Matrix(chart)
    C = B.inv()
    R, V, W = map(A, widths)
    require(min(widths) > 0)
    require(sum((-A(rate)*len(word)).exp() for *_, word in strips) > 1)
    require(len({Fraction(word.count('1'), len(word)) for *_, word in strips}) > 1)
    require(len(strips) == len(bounds) and min(bounds) > 1)
    require(sum(A(bound)**(-A(exponent)) for bound in bounds) > 1)
    for i, (left, right, orientation, word) in enumerate(strips):
        require(-R < A(left) < A(right) < R)
        require(all(right < lo or hi < left for lo, hi, *_ in strips[:i]))
        require(orientation in (-1, 1) and set(word) <= set('01'))

    def step(state, sign, p):
        b, c, e = p
        a, g = 1-b, 1-c
        x, m, v = state
        if not (v > 0 and sign*(v-x*x) > 0):
            return None, None, None
        new_m = b*m + a*x
        new_v = v - sign*g*x*x
        if not new_v > 0:
            return None, None, None
        w = new_v.sqrt()
        d = w+e
        dv = -2*sign*g*x
        f = new_m/(2*w*d*d)
        return col(x-new_m/d, new_m, new_v), Matrix(
            [[1-a/d+f*dv, -b/d, f], [a, b, 0], [dv, 0, 1]]
        ), Matrix([
            [-(m-x)/d, f*sign*x*x, new_m/(d*d)],
            [m-x, 0, 0], [0, sign*x*x, 0]
        ])

    def frames(center, signs):
        # QR only proposes coordinates. All inverses are enclosed with Arb.
        z, P = Z+B*col(center, 0, 0), B
        result = []
        for sign in signs:
            z, J, _ = step(z, sign, mid)
            require(J is not None)
            q, _ = np.linalg.qr(np.array((J*P).tolist(), dtype=float))
            Q = Matrix(np.round(q, 10).tolist())
            result.append((sign, P, Q, Q.inv()))
            P = Q
        return result

    def covers(u, y, w, face, orientation, frame_list, bound):
        p = col(u, y, w)
        center = col(*(x.mid() for x in p))
        offset = p-center
        z = Z+B*center
        L = Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        E = Matrix(3, 3)
        for sign, P, Q, inverse in frame_list:
            _, J, H = step(z+P*(L*offset+E*deviation), sign, param)
            if J is None:
                return False
            z, _, _ = step(z, sign, mid)
            if z is None:
                return False
            D = inverse*J*P
            L = D*L
            E = D*E + inverse*H
        D = C*Q*L
        x1, y1, w1 = C*(z-Z) + D*offset + C*Q*E*deviation
        if face:
            return -face*orientation*x1 > R
        if abs(x1) > R or (abs(y1) < V and abs(w1) < W):
            return all(sum(abs(x) for x in row) < bound for row in D.tolist())
        return False

    for (left, right, orientation, word), bound in zip(strips, bounds):
        frame_list = frames((left+right)/2, [2*int(t)-1 for t in word])
        boxes = [(A(left).union(A(right)), A(0, V), A(0, W), 0),
                 (A(left), A(0, V), A(0, W), -1),
                 (A(right), A(0, V), A(0, W), 1)]
        count = 0
        while boxes:
            u, y, w, face = boxes.pop()
            count += 1
            if covers(u, y, w, face, orientation, frame_list, bound):
                continue
            require(count < 300000)
            weights = [float(u.rad())/(right-left), float(y.rad()/V), float(w.rad()/W)/4]
            axis = np.argmax(weights)
            box = [u, y, w, face]
            old = box[axis]
            for direction in (1, -1):
                box[axis] = old.mid() + A(direction*old.rad()/2, old.rad()/2)
                boxes.append(tuple(box))
        print(case, word, count, flush=True)
    print(case, "entropy >", rate, "dimension > 2 +", exponent, flush=True)


if __name__ == "__main__":
    for case in CASES:
        verify(case)
