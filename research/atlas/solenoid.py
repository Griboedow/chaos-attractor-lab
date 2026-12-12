"""Variable-ratio solenoids. Exact tests use the standard library only."""
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt

MODULUS = 1_000_000_007
SEED = 161_803_399
BURN = 64
DEGREES = tuple(d for d in range(2, 39)
                if all(d % (i * i) for i in range(2, isqrt(d) + 1)))
# Retained trial number (zero based) and descriptive name in increasing degree.
SELECTED = (
    (10, "Needle and eye"), (8, "Woven petals"), (11, "Split chalice"),
    (14, "Rippled saddle"), (13, "Tidal ring"), (10, "Descending curl"),
    (3, "Toothed crown"), (11, "Double bell"), (6, "Woven loop"),
    (2, "Open spiral"), (9, "Squared vortex"), (11, "Pleated collar"),
    (14, "Breaking wave"), (5, "Crooked horn"), (2, "Finned wheel"),
    (11, "Treble clef"), (6, "Crossed wings"), (7, "Fluted mask"),
    (2, "Folded heart"), (12, "Fan shell"), (15, "Wave bridge"),
    (0, "Twin trumpets"), (6, "Spiked wreath"), (4, "Beaded garland"),
)


def radial_bounds(d, b):
    """Upper bound on the disk radius and lower bound on sin(pi/d)."""
    t = Fraction(3, d)
    r = Fraction(100 + b, 100 * d) ** 3
    return Fraction(isqrt(10**8 * r.numerator // r.denominator) + 1, 10_000), t - t**3 / 6


def candidate(d, trial):
    """Use a fixed design independent of Python's random-number library."""
    s = sha256(f"polygon/{d}/{trial}".encode("ascii")).digest()
    b = 4 + s[0] % ({2: 10, 3: 42}.get(d, 88))
    rho, sine = radial_bounds(d, b)
    amin = int(100 * rho / sine) + 1
    room = 99 - int(100 * rho) - amin
    # Allocate radial freedom between polygon size, oscillation and displacement.
    a = amin + (room * s[1] ** 2) // 256**2
    free = room - (a - amin)
    u = free * (s[2] % 6) // 5
    c = free - u
    h = 1 + s[3] % 10
    k = (1 + s[4] % 8) * (1 if s[5] < 128 else -1)
    coprime = [v for v in range(1, 4 * d) if gcd(v, d) == 1]
    m = coprime[s[6] % len(coprime)]
    return dict(d=d, p=3, q=2, b=b, a=a, u=u, c=c, h=h, l=1 + s[7] % 6,
                k=k, m=m, v=s[8] % 31, f=s[9] % 63, j=s[10] % 15 - 7)


def certificate(params):
    """Check all premises by integer and rational operations, failing closed."""
    if set(params) != set("dpqbauchlkmvfj") or any(
            type(n) is not int for n in params.values()):
        raise ValueError("incorrect parameter set or non-integer coefficient")
    d, b = params["d"], params["b"]
    if not (d >= 2 and 0 < b < 100 and (params["p"], params["q"]) == (3, 2)
            and gcd(d, params["m"]) == 1 and params["l"] > 0):
        raise ValueError("invalid exponent, branching, bias, or winding")
    a, u, c = (Fraction(params[key], 100) for key in "auc")
    rho, sine = radial_bounds(d, b)
    if rho**2 <= Fraction(100 + b, 100 * d)**3:
        raise ValueError("radius estimate fails the rational square test")
    wall = 1 - rho - a - u - c
    gap = 2 * (a * sine - rho)
    if min(a, u, c) < 0 or min(wall, gap) <= 0:
        raise ValueError("wall or sibling separation not certified")
    return dict(radius=str(rho), wall=str(wall), separation=str(gap),
                dimension="5/3")


def points(row, n):
    """Consecutive samples after burn-in. Only plotting needs NumPy."""
    import numpy as np
    p = row["params"]
    certificate(p)
    d = p["d"]
    t = SEED
    phases = np.empty(n + BURN + 1)
    for i in range(len(phases)):
        phases[i] = t
        t = d * t % MODULUS
    phases *= 2 * np.pi / MODULUS
    x, y = phases[:-1], phases[1:]
    amp = (p["a"] + p["u"] * ((1 + np.cos(p["h"] * y)) / 2)**p["l"]) / 100
    arg = p["m"] * x + p["v"] / 10 * np.sin(p["h"] * y) + p["f"] / 10
    center = amp * np.exp(1j * arg) + p["c"] / 100 * np.exp(1j * p["k"] * y)
    r = ((1 + p["b"] / 100 * np.cos(x)) / d)**(p["p"] / p["q"])
    linear = r * np.exp(1j * p["j"] * x)
    z = 0j
    orbit = np.empty_like(center)
    for i in range(len(center)):
        z = center[i] + linear[i] * z
        orbit[i] = z
    y, z = y[BURN:], orbit[BURN:]
    return np.column_stack(((1.05 + z.real) * np.cos(y),
                            (1.05 + z.real) * np.sin(y), z.imag))


def records():
    rows = []
    for i, (d, (trial, name)) in enumerate(zip(DEGREES, SELECTED, strict=True), 1):
        params = candidate(d, trial)
        bounds = certificate(params)
        rows.append(dict(
            id=f"solenoid-{i:02}", name=name, family="solenoid", trial=trial,
            params=params, bounds=bounds, entropy=f"log {d}", rate=bounds["radius"],
            theorem=f"Mixing degree-{d} solenoid with {d-1} fixed "
                    f"{'point' if d == 2 else 'points'} and Hausdorff dimension 5/3. "
                    "Almost every orbit in the tube has this entire set as its omega-limit."
        ))
    return rows


def verify(rows):
    """Check selected cases, all trial margins, and the plotted base orbit period."""
    rows = list(rows)
    if len(rows) != len(DEGREES):
        raise ValueError("incomplete solenoid collection")
    half = (MODULUS - 1) // 2
    for p in (half, MODULUS):
        if any(p % k == 0 for k in range(2, isqrt(p) + 1)):
            raise ValueError("invalid sampler modulus")
    seen = set()
    for row, expected in zip(rows, records(), strict=True):
        if certificate(row["params"]) != row["bounds"] or any(
                row[key] != value for key, value in expected.items()):
            raise ValueError(f"mismatch in {expected['id']}")
        d = row["params"]["d"]
        if not (0 < SEED < MODULUS and d**2 % MODULUS != 1):
            raise ValueError("short base period")
        for trial in range(16):
            params = candidate(d, trial)
            certificate(params)
            fingerprint = tuple(sorted(params.items()))
            if fingerprint in seen:
                raise ValueError("repeated design")
            seen.add(fingerprint)
    return True


def net_bound(row, count):
    """Bound the exact sample's Hausdorff distance to K by a rational in 3D."""
    p = row["params"]
    rho = Fraction(certificate(p)["radius"])
    d, ell = p["d"], p["l"]
    if count <= BURN:
        raise ValueError("net test requires more than 64 plotted states")

    # Sharp derivative bound for ((1 + cos t)/2)^ell, rounded up.
    sq = Fraction(ell, 2) * Fraction(2*ell-1, 2*ell)**(2*ell-1)
    pulse = Fraction(isqrt(10**8 * sq.numerator // sq.denominator) + 1, 10000)
    if pulse**2 <= sq:
        raise ValueError("pulse bound fails the rational square test")
    freq = abs(p["h"]) * d
    lipschitz = (
        Fraction(p["u"] * freq, 100) * pulse
        + Fraction(p["a"] + p["u"], 100) * (abs(p["m"]) + Fraction(abs(p["v"]) * freq, 10))
        + Fraction(p["c"] * abs(p["k"]) * d, 100)
        + abs(p["j"]) * rho + Fraction(3 * p["b"], 200 * d)
    )

    # Every base state from BURN through count has its next BURN updates
    # inside the plotted block [BURN+1, BURN+count].
    t = SEED * pow(d, BURN, MODULUS) % MODULUS
    nums = []
    for _ in range(BURN, count + 1):
        nums.append(t)
        t = d * t % MODULUS
    nums.sort()
    nums.append(nums[0] + MODULUS)
    gap = max(nums[i] - nums[i-1] for i in range(1, len(nums)))
    delta = Fraction(22 * gap, 7 * MODULUS)
    err = 2
    bounds = []
    for shift in range(1, BURN + 1):
        err = rho * err + lipschitz * delta
        delta *= d
        squared = err**2 + (Fraction(41, 20) * delta)**2
        bounds.append((squared, shift))
        if delta > 1:
            break
    best, shift = min(bounds)
    best = max(best, (2 * rho**(BURN + 1))**2)
    millesimal = isqrt(10**6 * best.numerator // best.denominator) + 1
    if Fraction(millesimal, 1000)**2 <= best:
        raise ValueError("distance bound fails the rational square test")
    return gap, shift, millesimal


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nets", action="store_true", help="bound both sample sizes for all selected cases")
    args = parser.parse_args()
    batch = records()
    verify(batch)
    print("384 designs certified. Margins for the 24 selected cases:")
    print("id d trial radius_upper wall_lower gap_lower")
    for row in batch:
        print(row["id"], row["params"]["d"], row["trial"], row["rate"],
              row["bounds"]["wall"], row["bounds"]["separation"])

    if args.nets:
        print("id gap120 shift120 milli120 gap400 shift400 milli400")
        for row in batch:
            print(row["id"], *net_bound(row, 120_000), *net_bound(row, 400_000))
