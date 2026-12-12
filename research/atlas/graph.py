"""Lacunary invariant graphs. Only the optional sampler imports NumPy."""
from fractions import Fraction
from hashlib import sha256

MODULUS = 1_000_000_007
BURN = 64
# (trial, caption) per trace in increasing order
PICKS = (
    (7, "Pearl cascade"), (4, "Soft keel"), (6, "Conch"), (0, "Clover valve"),
    (7, "Split gear"), (5, "Lone turret"), (3, "Scallop"), (2, "Sling"),
    (5, "Broken arch"), (3, "Three chambers"), (1, "Corner fins"), (2, "Coiled ram"),
    (2, "Ruffle"), (1, "Twisted blossom"), (5, "Saddle teeth"), (4, "Radial comb"),
    (5, "Thorn bow"), (1, "Double cuff"), (1, "Square window"), (4, "Bell skirt"),
    (3, "Spool"), (1, "Rolled lip"), (0, "Spurred crescent"), (6, "Swallowtail"),
)


def candidate(t, trial):
    s = sha256(f"corrugation/{t}/{trial}".encode("ascii")).digest()
    a, b = 1 + s[0] % 11, s[1] % 6
    d, h = s[2] % 9, s[3] % 5
    return dict(t=t, a=a, b=b, d=d, h=h if a*h != b*d else -h-1,
                f=s[4] % 12, c=1 + s[5] % 9, p=1 + s[6] % 7,
                r=max(42 if t == 3 else 32, 19 + s[7] % 42), e=5 + s[8] % 13)


def certificate(p):
    if set(p) != set("tabdhfcpre") or any(type(i) is not int for i in p.values()):
        raise ValueError("the profile requires ten integer parameters")
    t, r, e = p["t"], Fraction(p["r"], 100), Fraction(p["e"], 100)
    if not (t >= 3 and 0 < r < 1 and 0 < e < 1 and p["p"] >= 1 and 0 <= p["c"] <= 10):
        raise ValueError("invalid shape or contraction")
    if p["a"]*p["h"] == p["b"]*p["d"]:
        raise ValueError("dependent profile modes")
    # r > 1/L iff r^2 - t*r + 1 < 0 for 0 < r < 1.
    excess = t*r - r*r - 1
    if excess <= 0:
        raise ValueError("roughness threshold failed")
    return dict(wall=str((1-r)/20), roughness=str(excess), fixed=t-2,
                ripple=str(e*(1-r)), radius_min="11/200", axis_margin="31/200")


def records():
    out = []
    for t, (trial, name) in enumerate(PICKS, 3):
        p = candidate(t, trial)
        rate = str(Fraction(p["r"], 100))
        out.append(dict(id=f"graph-{t-2:02d}", name=name, family="graph", params=p,
                        trial=trial, bounds=certificate(p), rate=rate,
                        entropy=f"log L, L = ({t} + √{t*t-4})/2",
                        theorem=f"A mixing attracting torus with {t-2} fixed "
                                f"{'point' if t == 3 else 'points'} and box dimension "
                                f"3 + log({rate})/log L. The whole surface is the attractor."))
    return out


def verify(rows):
    if len(rows) != 24 or rows != records():
        raise ValueError("incorrect graph census")
    for t in range(3, 27):
        for trial in range(8):
            certificate(candidate(t, trial))
    for row in rows:
        if certificate(row["params"]) != row["bounds"]:
            raise ValueError(row["id"])


def points(row, n):
    import numpy as np
    p = row["params"]
    t, r, e = p["t"], p["r"]/100, p["e"]/100
    u, v = 161_803_399, 141_421_357
    phase = np.empty((n+BURN, 2))
    for j in range(len(phase)):
        u, v = v, (t*v-u) % MODULUS
        phase[j] = u, v
    x, y = phase.T * (2*np.pi/MODULUS)
    wave = (1-r)*np.sin(x)
    w = 0.0
    for j in range(len(wave)):
        w = wave[j] = r*w+wave[j]
    x, y, wave = x[BURN:], y[BURN:], wave[BURN:]
    ridge = ((1+np.cos(p["a"]*x+p["b"]*y))/2)**p["p"]
    beat = (10+p["c"]*np.cos(p["d"]*x+p["h"]*y+p["f"]*np.pi/6))/(10+p["c"])
    z = (1-e)*(2*ridge*beat-1) + e*wave
    tube = 1+.9*z
    radius = 2.1+tube*np.cos(y)
    return np.column_stack((radius*np.cos(x), radius*np.sin(x), tube*np.sin(y)))


def net_prefix(t, g, n):
    """First complete g by g phase grid among n states after warmup."""
    u, v = 161_803_399, 141_421_357
    seen = bytearray(g*g)
    missing = g*g
    for j in range(1-BURN, n+1):
        u, v = v, (t*v-u) % MODULUS
        if j > 0:
            i = (g*u//MODULUS)*g + g*v//MODULUS
            if not seen[i]:
                seen[i] = 1
                missing -= 1
                if missing == 0:
                    return j
    raise ValueError(f"Trace {t}, grid {g}, {missing} missing cells at {n} steps")


def net_error(p, g):
    """Upper bound in (u,v,z-C) for frequency and amplitude multipliers one."""
    t = p["t"]
    r, e = Fraction(p["r"], 100), Fraction(p["e"], 100)
    a, b = 1, 0  # first row of A^{-j}
    power, total = Fraction(1), Fraction(0)
    while True:
        change = Fraction(44*(abs(a)+abs(b)), 7*g)
        if change >= 2:
            break
        total += power*change
        a, b = t*a+b, -a
        power *= r
    residual = e*(r**(BURN+1)+(1-r)*total+2*power)
    return max(Fraction(1, g), residual)


def check_nets():
    from math import ceil

    verify(records())
    for g, n, prefix, bound in [(99, 120_000, 111_724, 174_493),
                                (171, 400_000, 391_626, 144_328)]:
        print("mesh", g, "samples", n)
        print("trace first-complete selected-millionths all-trials-millionths")
        for row in records():
            p = row["params"]
            t = p["t"]
            first = net_prefix(t, g, n)
            chosen = net_error(p, g)
            worst = max(net_error(candidate(t, trial), g) for trial in range(8))
            if first > prefix or chosen > worst or worst*10**6 > bound:
                raise ValueError(f"Trace {t}, grid {g}, report bound failed")
            print(t, first, ceil(chosen*10**6), ceil(worst*10**6))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nets", action="store_true", help="check the two sample sizes")
    if parser.parse_args().nets:
        check_nets()
    else:
        verify(records())
        print("Verified 24 selected maps and all 192 trials.")
