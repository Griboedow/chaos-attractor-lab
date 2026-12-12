"""Six-branch solenoids. Generate the v=0 sections and check their geometry.

sample("knot", count), sample("split", count) and sample("rosette", count)
return arrays of shape (count, 3). The optional atlas view is a rigid rotation.
Run without arguments for consistency tests. The proof is in
docs/frontier-product-cables.md. Only NumPy is needed for sampling.
"""
import argparse
from fractions import Fraction
from math import gcd
from operator import index
from pathlib import Path

import numpy as np


VARIANTS = {"knot": 5, "split": 9, "rosette": 27}
RADIUS = Fraction(7, 8)
CONTRACTION = Fraction(1, 10)
MAJOR = Fraction(11, 8)
SEED = 20261212
DEPTH = 12


def winding(variant):
    if isinstance(variant, str):
        a = VARIANTS[variant] if variant in VARIANTS else int(variant)
    else:
        a = index(variant)
    if a % 2 == 0:
        raise ValueError("The winding must be an odd integer")
    return a


def component_count(variant, level=None):
    """Components of a finite stage or, with level=None, of the section."""
    a = winding(variant)
    if level is not None:
        level = index(level)
        if level < 0:
            raise ValueError("Negative level")
        return gcd(3**level, a*2**level)
    count = 1
    while a % 3 == 0:
        a //= 3
        count *= 3
    return count


def _camera(elevation):
    e, a = np.deg2rad([elevation, -45])
    x = np.array([-np.sin(a), np.cos(a), 0.0])
    y = np.array([-np.cos(a)*np.sin(e), -np.sin(a)*np.sin(e), np.cos(e)])
    return np.stack((x, y, np.cross(x, y)))


def _fiber(u, v, digits, a):
    """Truncate the uniformly convergent history series at the stated depth."""
    z = np.zeros(len(u), dtype=np.complex128)
    factor = 1.0
    for d in digits:
        prev_u = (u+d % 2)/2
        prev_v = np.remainder((v-a*prev_u+d//2)/3, 1)
        z += factor*float(RADIUS)*np.exp(2j*np.pi*prev_v)
        factor = factor*float(CONTRACTION)*np.exp(2j*np.pi*(prev_u-prev_v))
        u, v = prev_u, prev_v
    return z


def sample(variant, count, *, atlas=False, seed=SEED, depth=DEPTH):
    """Sample a section, stratifying u and drawing equiprobable inverse digits.

    The output contains embedded section points, not successive orbit samples.
    atlas=True aligns a 70-degree view with the atlas's 27-degree camera.
    """
    a = winding(variant)
    count = index(count)
    depth = index(depth)
    if count <= 0 or depth <= 0:
        raise ValueError("Sample count and history depth must be positive")
    rng = np.random.Generator(np.random.PCG64(seed))
    points = np.empty((count, 3), dtype=np.float64)
    rotation = _camera(70).T @ _camera(27) if atlas else None
    batch = 65536
    for lo in range(0, count, batch):
        hi = min(lo+batch, count)
        u = (np.arange(lo, hi, dtype=np.float64)+0.5)/count
        digits = rng.integers(6, size=(depth, hi-lo), dtype=np.uint8)
        z = _fiber(u, np.zeros_like(u), digits, a)
        rho = float(MAJOR)+z.real
        theta = 2*np.pi*u
        xyz = np.column_stack((rho*np.cos(theta), rho*np.sin(theta), z.imag))
        if atlas:
            xyz = xyz @ rotation
        points[lo:hi] = xyz
    return points


def check():
    if not (RADIUS+CONTRACTION < 1 and 2*CONTRACTION < RADIUS and MAJOR > 1):
        raise ArithmeticError("Invalid trap, gap or section embedding")
    for a in range(-255, 256, 2):
        residues = {(2*j-a*i) % 6 for j in range(3) for i in range(2)}
        if residues != set(range(6)):
            raise ArithmeticError("Centers coincide")
        if component_count(a, 9) != component_count(a):
            raise ArithmeticError("Wrong stabilization")
    for variant, a in VARIANTS.items():
        # One inverse digit must reconstruct the forward model.
        rng = np.random.Generator(np.random.PCG64(SEED))
        u, v = rng.random((2, 1024))
        digits = rng.integers(6, size=(DEPTH, len(u)), dtype=np.uint8)
        i, j = digits[0] % 2, digits[0]//2
        s = (u+i)/2
        t = np.remainder((v-a*s+j)/3, 1)
        tail = _fiber(s, t, digits[1:], a)
        z = float(RADIUS)*np.exp(2j*np.pi*t) + float(CONTRACTION)*np.exp(2j*np.pi*(s-t))*tail
        np.testing.assert_allclose(_fiber(u, v, digits, a), z, atol=1e-14, rtol=0)
        np.testing.assert_allclose(np.exp(2j*np.pi*(a*s+3*t)), np.exp(2j*np.pi*v),
                                   atol=1e-13, rtol=0)
        x = sample(variant, 4096)
        np.testing.assert_array_equal(x, sample(a, 4096))
        view = sample(variant, 4096, atlas=True)
        np.testing.assert_allclose(view@_camera(27).T, x@_camera(70).T, atol=1e-14, rtol=0)
        modulus = np.hypot(np.hypot(x[:, 0], x[:, 1])-float(MAJOR), x[:, 2])
        if not (np.isfinite(x).all() and np.max(modulus) < 1):
            raise ArithmeticError("Out of range")
        print(f"{variant}, a={a}, {component_count(a)} section components")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant", default="knot", help="knot, split, rosette or an odd integer")
    parser.add_argument("--count", type=int, default=250000)
    parser.add_argument("--atlas", action="store_true")
    parser.add_argument("--output", type=Path, help="External NPZ path for the section sample")
    args = parser.parse_args()
    if args.output is None:
        check()
    else:
        xyz = sample(args.variant, args.count, atlas=args.atlas)
        np.savez_compressed(args.output, points=xyz, winding=winding(args.variant),
                            depth=DEPTH, seed=SEED, atlas=args.atlas)


if __name__ == "__main__":
    main()
