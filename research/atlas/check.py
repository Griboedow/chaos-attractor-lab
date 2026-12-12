"""Rebuild or replay the complete parameter search, using exact certificates."""
import argparse
import json
from pathlib import Path
import distinctions
import graph
import lace
import solenoid

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = ROOT / "records/atlas.json"
DATA = ROOT / "records/atlas-trials"
FAMILIES = {"solenoid": solenoid, "graph": graph, "lace": lace}


def trials():
    for d in solenoid.DEGREES:
        for i in range(16):
            yield "solenoid", d, i, solenoid.candidate(d, i)
    for t in range(3, 27):
        for i in range(8):
            yield "graph", t, i, graph.candidate(t, i)
    for r in range(3, 8):
        for i in range(600):
            yield "lace", 2*r+1, i, lace.candidate(r, i)


def unique():
    seen = set()
    for family, axis, trial, params in trials():
        bounds = FAMILIES[family].certificate(params)
        key = (family, json.dumps(params, sort_keys=True))
        if key in seen:
            continue
        seen.add(key)
        yield family, axis, trial, params, bounds


def build():
    selected = [row for m in FAMILIES.values() for row in m.records()]
    keys = {(r["family"], json.dumps(r["params"], sort_keys=True)) for r in selected}
    if len(keys) != len(selected):
        raise ValueError("duplicate selection")
    extras = {}
    counts = dict.fromkeys(FAMILIES, 0)
    for family, axis, trial, params, bounds in unique():
        counts[family] += 1
        key = (family, json.dumps(params, sort_keys=True))
        if key in keys:
            keys.remove(key)
            continue
        if family == "lace":
            # Three hex digits are the exact x,y,z indices of one retained cell.
            params = dict(m=axis, hex="".join("%x%x%x" % tuple(p) for p in params["digits"]))
            part = f"lace-{axis:02d}-{trial//300}"
        else:
            part = family
        extras.setdefault(part, []).append(dict(id=f"{family}-{axis}-{trial}", family=family,
                                               params=params, trial=trial, bounds=bounds))
    if keys:
        raise ValueError("selected case outside the search")
    return dict(schema=1, rows=selected, counts=counts, alternates=list(extras)), extras


def serialized(obj):
    return json.dumps(obj, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def files():
    registry, extra = build()
    yield REGISTRY, json.dumps(registry, ensure_ascii=False, indent=2)+"\n"
    for part, rows in extra.items():
        yield DATA/(part+".json"), "[\n" + ",\n".join(map(serialized, rows)) + "\n]\n"


def verify(write=False):
    for path, body in files():
        if len(body.encode()) >= 256*1024:
            raise ValueError(f"Oversized registry part: {path}")
        if write:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(body, encoding="utf-8", newline="\n")
        if path.read_text(encoding="utf-8") != body:
            raise ValueError(f"Stale or altered certificate file: {path}")
    registry = json.loads(REGISTRY.read_text(encoding="utf-8"))
    rows = registry["rows"]
    for family, module in FAMILIES.items():
        module.verify([r for r in rows if r["family"] == family])
    if {p.stem for p in DATA.glob("*.json")} != set(registry["alternates"]):
        raise ValueError("unreferenced search results")
    seen = {r["id"] for r in rows}
    for part in registry["alternates"]:
        for row in json.loads((DATA/(part+".json")).read_text(encoding="utf-8")):
            if row["id"] in seen:
                raise ValueError("duplicate id")
            seen.add(row["id"])
            p = row["params"]
            if row["family"] == "lace":
                digits = p.pop("hex")
                p["digits"] = [[int(x, 16) for x in digits[i:i+3]] for i in range(0, len(digits), 3)]
            if FAMILIES[row["family"]].certificate(p) != row["bounds"]:
                raise ValueError(row["id"])
    if len(seen) != sum(registry["counts"].values()):
        raise ValueError("coverage mismatch")
    witnesses = distinctions.verify()
    index = ROOT / "records/atlas-geometries.json"
    if write:
        index.write_text(json.dumps(witnesses, indent=2)+"\n", encoding="utf-8")
    if json.loads(index.read_text(encoding="utf-8")) != witnesses:
        raise ValueError("Incorrect list of geometric representatives")
    print(f"{len(rows)} named cases, {len(seen)} distinct certified parameter tuples", registry["counts"])


def samples():
    """Optional independent reference points for testing the web sampler."""
    import numpy as np
    reference = {}
    for module in FAMILIES.values():
        for row in module.records():
            q = module.points(row, 4096)
            if q.shape != (4096, 3) or not np.isfinite(q).all():
                raise ValueError(row["id"])
            reference[row["id"]] = q[[0, 1, 100, -1]].tolist()
    print(serialized(reference))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    opts = parser.add_mutually_exclusive_group()
    opts.add_argument("--write", action="store_true", help="regenerate the tracked search and replay it")
    opts.add_argument("--samples", action="store_true", help="print browser reference points, requires NumPy")
    args = parser.parse_args()
    if args.samples:
        samples()
    else:
        verify(args.write)
