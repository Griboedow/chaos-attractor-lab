"""Independent numerical check of the long Ikeda orbit; requires mpmath."""
import mpmath as m

m.mp.dps = 85
b, theta, c, r = map(m.mpf, ("0.96", "2.7", "27", "0.0953431326"))
n = 9216
# Refined seed emitted by the 65-decimal Node calculation.
p = tuple(map(m.mpf, ["3.56863573356643846604325496239447081255716493615442963340910708026","-0.30564037282480813019555716381879453800621004697909981058765984844","7.00722669142862036796671656675059227282205708895308796202509737826"]))


def step(state):
    x, y, u = state
    v = r * u + (1 - r) * (x*x + y*y)
    z = 1 + b * m.mpc(x, y) * m.exp(m.j * (theta - c / (1 + v)))
    return z.real, z.imag, v


def ret(state, phases=None):
    for _ in range(n):
        if phases is not None:
            phases.append(state)
        state = step(state)
    return state


def dist(a, b):
    return max(abs(x - y) for x, y in zip(a, b))


phases = []
residual = dist(p, ret(p, phases))
half = dist(p, phases[n // 2])
ordered = sorted(phases)
gap = half
for i, a in enumerate(ordered):
    for j in range(i + 1, n):
        b_phase = ordered[j]
        if b_phase[0] - a[0] >= gap:
            break
        gap = min(gap, dist(a, b_phase))

# Independent centered differences rather than the Node analytic Jacobian.
for h in (m.mpf("1e-28"), m.mpf("1e-32")):
    jac = m.matrix(3)
    for j in range(3):
        hi = ret(tuple(v + (h if i == j else 0) for i, v in enumerate(p)))
        lo = ret(tuple(v - (h if i == j else 0) for i, v in enumerate(p)))
        for i in range(3):
            jac[i, j] = (hi[i] - lo[i]) / (2*h)
    dominant = max(m.eig(jac, left=False, right=False), key=abs)
    print("Centered difference step:", h, "dominant multiplier:", m.nstr(dominant, 17))
print("Return residual:", m.nstr(residual, 17))
print("Closest phases:", m.nstr(gap, 17))
print("Half-period return error:", m.nstr(half, 17))
