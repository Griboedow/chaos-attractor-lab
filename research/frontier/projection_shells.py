"""Chaotic perforated shells with equal entropy and different genus.

The state has three native coordinates. The sampler follows a single periodic
orbit through all 279,936 microtriangles. See docs/frontier-projection-shells.md.
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np


SIDE, M, STEPS = 12, 9, 16
HALF = SIDE // 2
PINS = ((4, 2), (7, 2), (7, 5))
POINTS = 24 * SIDE**2 * M**2


@dataclass(frozen=True)
class Design:
    """All dimensions and coefficients other than harmonic orders are in hundredths."""
    name: str
    masks: tuple[str, ...]  # 3-by-3 patches on +x,-x,+y,-y,+z,-z, numbered 0 to 8
    aperture: int
    thickness: int
    petals: int
    waves: int
    amplitude: int
    ripples: int
    fourth: int
    twist: int
    curl: int
    shear: int


DESIGNS = {
    1: Design("One mouth", ("", "", "", "", "4", ""), 182, 23, 6, 2, 45, -19, 10, 95, 14, 17),
    2: Design("Double iris", ("", "", "", "", "4", "4"), 193, 24, 5, 1, 41, 28, -24, 95, 25, -13),
    6: Design("Six windows", ("4",)*6, 190, 31, 4, 2, 8, 2, -64, 10, 0, 0),
    21: Design("Loaded die", ("4", "023568", "08", "02468", "048", "0268"),
               169, 20, 3, 2, 3, 4, -59, 0, 0, 0),
    30: Design("Crosslight", ("13457",)*6, 164, 23, 4, 3, 28, -12, -24, 29, 17, 7),
    36: Design("Reeds", ("023568","012678")*3, 172, 16, 5, 3, 22, -15, 20, 140, -14, 3),
    48: Design("Eightfold vents", ("01235678",)*6, 167, 14, 3, 2, 14, -12, 34, 41, 8, -15),
    54: Design("Whorl", ("012345678",)*6, 176, 12, 5, 2, 25, 16, -24, 145, 22, 12),
}


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


@lru_cache(maxsize=54)
def design(case):
    if not 1 <= case <= 54:
        raise ValueError("Case must be the number of apertures, from 1 to 54")
    if case in DESIGNS:
        return DESIGNS[case]
    order = [(17*i+7) % 54 for i in range(case)]
    masks = tuple("".join(str(j % 9) for j in order if j//9 == face) for face in range(6))
    return Design(f"Shell {case}", masks, 167, 16, 3+case % 5, 1+case % 3,
                  11+case % 17, 8-case % 19, 3*(case % 25)-36,
                  17*(case % 13)-102, 3*(case % 11)-15, 8-case % 17)


def model_mask(spec):
    require(len(spec.masks) == 6 and 0 < spec.aperture < 200, "Patch dimensions")
    require(0 < spec.thickness <= 40, "Radial dimensions")
    return np.asarray([[str(j) in mask for j in range(9)] for mask in spec.masks])


def mesh(spec):
    """Integer vertices (cubical surface coordinates, layer). Black angles are right."""
    mask = model_mask(spec)
    triangles = []

    def square(vertices):
        if sum(vertices[0]) % 2 == 0:
            vertices = vertices[1:] + vertices[:1]
        a, b, c, d = vertices
        triangles.extend(((a, b, c), (a, d, c)))

    for face in range(6):
        k = face//2

        def vertex(i, j, layer):
            q = [0, 0, 0]
            q[k] = HALF if face % 2 == 0 else -HALF
            q[(k+1) % 3] = i-HALF
            q[(k+2) % 3] = j-HALF
            return (*q, layer)

        for i, j in product(range(SIDE), repeat=2):
            patch = i//4 + 3*(j//4)
            if mask[face, patch] and i % 4 in (1, 2) and j % 4 in (1, 2):
                continue
            for z in range(2):
                square([vertex(i, j, z), vertex(i+1, j, z),
                        vertex(i+1, j+1, z), vertex(i, j+1, z)])
        for patch in np.flatnonzero(mask[face]):
            x, y = 4*int(patch % 3)+1, 4*int(patch//3)+1
            for i, j in product(range(2), repeat=2):
                a, b = x+i, y+2*j
                square([vertex(a, b, 0), vertex(a+1, b, 0),
                        vertex(a+1, b, 1), vertex(a, b, 1)])
                a, b = x+2*j, y+i
                square([vertex(a, b, 0), vertex(a, b+1, 0),
                        vertex(a, b+1, 1), vertex(a, b, 1)])

    # Pair edges. A shared leg has the same right-angle endpoint in both triangles.
    adjacency = np.full((len(triangles), 3), -1, dtype=np.int32)
    swap = np.zeros_like(adjacency, dtype=bool)
    edges = {}
    for i, tri in enumerate(triangles):
        require([sum(v) % 2 for v in tri] == [1, 0, 1], "Endpoint parity")
        for a in range(3):
            u, v = [p for j, p in enumerate(tri) if j != a]
            edge = tuple(sorted((u, v)))
            if edge not in edges:
                edges[edge] = i, a
                continue
            j, b = edges[edge]
            require(adjacency[j, b] == -1, "Nonmanifold edge")
            adjacency[i, a], adjacency[j, b] = j, i
            flip = a != b if a != 1 else tri[0] != triangles[j][0]
            perm = (2, 1, 0) if flip else (0, 1, 2)
            require(b == perm[a] and all(tri[r] == triangles[j][perm[r]]
                                        for r in range(3) if r != a), "Chart alignment")
            swap[i, a] = swap[j, b] = flip
    require(np.min(adjacency) >= 0 and len(triangles) == 24*SIDE**2, "Mesh boundary")
    return np.array(triangles, dtype=np.int16), adjacency, swap


def microtriangles():
    """Each entry lists the scaled preimages of (0,0), (1,0), (1,1) before redirection."""
    cells, redirect = [], []
    for i in range(M):
        for j in range(i+1):
            square = [(i, j), (i+1, j), (i+1, j+1), (i, j+1)]
            if (i+j) % 2:
                square = square[1:] + square[:1]
            for k in ([1] if i == j else [1, 3]):
                tri = sorted((square[0], square[k], square[2]), key=lambda v: v[0] % 2+v[1] % 2)
                flags = [h for h, center in enumerate(PINS) if center in tri]
                require(len(flags) <= 1, "Intersecting stars")
                if flags:
                    require(tri[flags[0]] == PINS[flags[0]], "Star color")
                cells.append(tri)
                redirect.append(flags[0] if flags else -1)
    require(Counter(redirect) == {-1: M*M-20, 0: 8, 1: 4, 2: 8}, "Star valences")
    return np.array(cells, dtype=np.int64), np.asarray(redirect)


def graph(spec):
    triangles, adjacency, swap = mesh(spec)
    cells, redirect = microtriangles()
    face = np.arange(len(triangles), dtype=np.int32)
    target = np.where(redirect < 0, face[:, None], adjacency[:, redirect])
    flipped = (redirect >= 0) & swap[:, redirect]
    require(np.all(np.bincount(target.ravel()) == M*M), "Graph balance")
    return triangles, cells, target, flipped


def circuit(target):
    """Hierholzer's algorithm. Every edge occurs once, including all parallel edges."""
    degree = M*M
    flat = target.ravel().tolist()
    counts = [0]*len(target)
    stack, reverse = [-1], []
    while stack:
        i = 0 if stack[-1] == -1 else flat[stack[-1]]
        k = counts[i]
        if k == degree:
            reverse.append(stack.pop())
        else:
            counts[i] += 1
            stack.append(i*degree + (8*k+13*i+17) % degree)
    tour = np.asarray(reverse[-2::-1], dtype=np.int32)
    require(len(tour) == POINTS and np.all(np.bincount(tour) == 1), "Incomplete Euler circuit")
    require(np.all(target.ravel()[tour] == np.roll(tour, -1)//degree), "Invalid itinerary")
    return tour


def material(case, count=None):
    triangles, cells, target, flipped = graph(design(case))
    tour = circuit(target)
    if count is not None and count < POINTS:
        if count < 1:
            raise ValueError("A positive sample size is required")
        starts = np.sort(np.random.default_rng(12803+case).choice(len(tour), count, replace=False))
    else:
        starts = np.arange(len(tour))

    # Integer arithmetic through sixteen inverse steps, then round the final fractions once.
    uv, den = np.zeros((len(starts), 2), dtype=np.int64), 1
    for j in reversed(range(STEPS)):
        edge = tour[(starts+j) % len(tour)]
        parents = cells[edge % (M*M)]
        mirrored = flipped.ravel()[edge]
        parents[mirrored] = parents[mirrored, ::-1]
        a, b, c = np.moveaxis(parents, 1, 0)
        uv = den*a + (b-a)*uv[:, 0:1] + (c-b)*uv[:, 1:2]
        den *= M
    require(np.all((uv[:, 1] >= 0) & (uv[:, 1] <= uv[:, 0]) & (uv[:, 0] <= den)), "Chart range")
    a, b, c = np.moveaxis(triangles[tour[starts]//(M*M)], 1, 0)
    return a+(b-a)*(uv[:, 0:1]/den)+(c-b)*(uv[:, 1:2]/den)


def face_coordinates(q):
    i = np.arange(len(q))
    k = np.argmax(abs(q), axis=1)
    face = 2*k+(q[i, k] < 0)
    u, v = (k+1) % 3, (k+2) % 3
    uv = np.column_stack((q[i, u], q[i, v]))
    patch = np.clip(np.floor((uv+HALF)/4).astype(int), 0, 2)
    return i, (u, v), face, patch[:, 0]+3*patch[:, 1], patch*4+2-HALF, uv


def round_holes(spec, q):
    """Map each square aperture to a circle before the cubed-sphere transform."""
    i, (u, v), face, patch, center, uv = face_coordinates(q)
    y = uv-center
    r = np.max(abs(y), axis=1)
    length = np.linalg.norm(y, axis=1)
    active = model_mask(spec)[face, patch] & (r > 0)
    radius = spec.aperture / 100
    with np.errstate(divide="ignore", invalid="ignore"):
        new = np.where(r <= 1, radius*r, radius+(r-1)*(2*length/r-radius))
        factor = np.divide(new, length, out=np.ones_like(r), where=active)
    result = q.copy()
    result[i, u], result[i, v] = (center+y*factor[:, None]).T
    return result


def embed(spec, coords):
    """The actual ambient placement, in equal Cartesian units."""
    q = round_holes(spec, coords[:, :3])
    d = np.tan(q*(np.pi/(4*HALF)))
    d /= np.linalg.norm(d, axis=1)[:, None]
    x, y, z = d.T
    meridian = spec.waves*np.pi*z
    shape = (spec.amplitude*np.real((x+1j*y)**spec.petals)
             + spec.ripples*np.cos(meridian) + spec.fourth*(x**4+y**4+z**4-0.6))
    r = np.exp(shape/100)*(1+spec.thickness*(2*coords[:, 3]-1)/100)
    angle = (spec.twist*z+spec.curl*np.sin(meridian))/100
    a, b = r*(x*np.cos(angle)-y*np.sin(angle)), r*(y*np.cos(angle)+x*np.sin(angle))
    return np.column_stack((a, b, r*z+spec.shear*(a*a-b*b)/100))


def sample(case, count=None):
    """All orbit points in time order, or a sorted reproducible subset of the specified size."""
    return embed(design(case), material(case, count))


def unembed(spec, point):
    """Undo the shear, latitude twist, radial scale and angular chart."""
    a, b, z = np.asarray(point, dtype=float)
    z -= spec.shear*(a*a-b*b)/100
    length = float(np.sqrt(a*a+b*b+z*z))
    if length <= 0:
        raise ValueError("The origin lies outside the collar")
    z /= length
    meridian = spec.waves*np.pi*z
    angle = (spec.twist*z+spec.curl*np.sin(meridian))/100
    x = (a*np.cos(angle)+b*np.sin(angle))/length
    y = (b*np.cos(angle)-a*np.sin(angle))/length
    shape = (spec.amplitude*np.real((x+1j*y)**spec.petals)
             + spec.ripples*np.cos(meridian) + spec.fourth*(x**4+y**4+z**4-0.6))
    layer = ((length*np.exp(-shape/100)-1)*100/spec.thickness+1)/2
    q = np.arctan(np.array([x, y, z])/max(abs(x), abs(y), abs(z)))*(4*HALF/np.pi)
    _, (u, v), face, patch, center, uv = face_coordinates(q[None, :])
    w = (uv-center)[0]
    ell = np.linalg.norm(w)
    if model_mask(spec)[face[0], patch[0]] and ell > 0:
        a0 = spec.aperture/100
        ratio = max(abs(w))/ell
        r = ell/a0 if ell <= a0 else 1+(ell-a0)/(2/ratio-a0)
        q[[u[0], v[0]]] = center[0] + w*r/(ratio*ell)
    return np.r_[q, layer]


def transport(spec, coords, offset=None):
    """Split into surface position and collar parameter, or reassemble with a new offset."""
    q = coords[:3].copy()
    layer = coords[3]
    _, (u, v), face, patch, center, uv = face_coordinates(q[None, :])
    active = model_mask(spec)[face[0], patch[0]]
    displacement = (uv-center)[0]
    radius = max(abs(displacement)) if active else 2
    distance = min(radius-1, layer, 1-layer)
    t = distance if offset is None else offset
    if not abs(t) <= 1/16+1e-12:
        raise ValueError("State is outside the specified collar")

    def change(w):
        if offset is None:
            return w-t*min(1, max(0, 2-8*w))
        if w <= 1/8-t:
            return w+t
        if w <= 1/4:
            return (w+2*t)/(1+8*t)
        return w

    if active:
        q[[u[0], v[0]]] = center[0] + displacement*(1+change(radius-1))/radius
    level = change(layer) if layer <= 1/2 else 1-change(1-layer)
    return np.r_[q, level], t


def locate(triangles, point):
    """All charts are right isosceles. Either chart works on a shared edge."""
    a, b, c = np.moveaxis(triangles, 1, 0)
    d, e = b-a, c-b
    u, v = np.sum((point-a)*d, axis=1), np.sum((point-a)*e, axis=1)
    residual = np.max(abs(a+u[:, None]*d+v[:, None]*e-point), axis=1)
    candidates = np.flatnonzero(np.maximum.reduce((u-1, v-u, -v, residual)) < 1e-9)
    if len(candidates) == 0:
        raise ValueError("Point outside the chart")
    i = candidates[0]
    return i, np.array([u[i], v[i]])


@lru_cache(maxsize=3)
def cached_graph(case):
    return graph(design(case))


def surface_step(case, coords):
    triangles, cells, target, flipped = cached_graph(case)
    f, p = locate(triangles, coords)
    i, uv = locate(cells, M*p)
    if flipped[f, i]:
        uv = 1-uv[::-1]
    a, b, c = triangles[target[f, i]]
    return a+(b-a)*uv[0]+(c-b)*uv[1]


def step(case, point):
    """One numerical iterate in native Cartesian coordinates on the collar."""
    spec = design(case)
    foot, t = transport(spec, unembed(spec, point))
    next_point = surface_step(case, foot)
    lifted, _ = transport(spec, next_point, t/3)
    return embed(spec, lifted[None, :])[0]


def check(case, check_sample=False):
    """Discrete incidence checks and optional floating-point implementation diagnostics."""
    spec = design(case)
    require(model_mask(spec).sum() == case, "Aperture count")
    triangles, cells, target, flipped = graph(spec)
    tour = circuit(target)
    vertex_count = len(set(map(tuple, triangles.reshape(-1, 4))))
    face_count, edge_count = len(triangles), 3*len(triangles)//2
    require(vertex_count-edge_count+face_count == 4-2*case, "Euler characteristic")
    fixed = int((target == np.arange(face_count)[:, None]).sum()) - M*edge_count + vertex_count
    require(fixed == 165892-2*case, "Fixed count")

    # Check all redirections by incidence in a single prototype. Each switch
    # changes only one interior vertex and swaps precisely one vertex star.
    labels = {}
    _, redirect = microtriangles()
    for i, tri in enumerate(cells):
        a, b, c = tri
        basis = np.stack((b-a, c-b))
        require(np.array_equal(basis @ basis.T, np.identity(2)), "Microtriangle isometry")
        for color, v in enumerate(tri):
            label = (color, bool(redirect[i] == color))
            require(labels.setdefault(tuple(v), label) == label, "Discontinuous vertex label")
            if v[0] == M or v[1] == 0 or v[0] == v[1]:
                require(not label[1], "Redirected boundary")
    require(len(labels) == (M+1)*(M+2)//2 and len(tour) == POINTS, "Incomplete subdivision")
    if check_sample:
        cloud = sample(case)
        for i in np.linspace(0, POINTS-1, 47, dtype=int):
            x = cloud[i]
            require(np.linalg.norm(step(case, x)-cloud[(i+1) % POINTS]) < 1e-9, "Orbit check")
            p, _ = transport(spec, unembed(spec, x))
            for t in (1/29, -1/29):
                q, _ = transport(spec, p, t)
                lifted = embed(spec, q[None, :])[0]
                out = unembed(spec, step(case, lifted))
                foot, delta = transport(spec, out)
                require(abs(delta-t/3) < 1e-10, "Normal contraction")
                require(np.linalg.norm(foot-surface_step(case, p)) < 1e-9, "Projection")
    return dict(case=case, genus=case-1, vertices=vertex_count, fixed=fixed, period=POINTS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=range(1, 55))
    parser.add_argument("--diagnostics", action="store_true")
    parser.add_argument("--out", type=Path, help="Optional external .npy sample path for one case")
    args = parser.parse_args()
    if args.out:
        if not args.case or args.out.suffix != ".npy":
            parser.error("--out needs --case and a .npy extension")
        with args.out.open("xb") as stream:
            np.save(stream, sample(args.case))
    for k in [args.case] if args.case else range(1, 55):
        print(check(k, args.diagnostics), flush=True)


if __name__ == "__main__":
    main()
