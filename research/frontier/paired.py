"""Exhaust all 7! simultaneous relabelings for the three-dimensional pair."""
from collections import Counter
from itertools import permutations, product

from plykin import BRANCHES, ID, LETTERS, compose, dual


def experiment():
    words = {ID: ""}
    while True:
        size = len(words)
        for g, w in list(words.items()):
            for name, a in zip("ABCD", BRANCHES):
                words.setdefault(compose(g, a), w + name)
        if size == len(words):
            break
    group = list(words)
    assert len(group) == 168
    lines = [dual(g) for g in group]
    matches = Counter()
    for perm in permutations(sorted(LETTERS)):
        sigma = (0,) + perm
        good = [i for i, g in enumerate(group)
                if compose(sigma, g) == compose(lines[i], sigma)]
        matches.update(product(good, repeat=2))
    fixed = lambda g: {i for i in LETTERS if g[i] == i}
    pts, lns = map(lambda action: list(map(fixed, action)), (group, lines))
    counts = Counter()
    examples = {}
    for i, j in product(range(len(group)), repeat=2):
        assert matches[i, i] and len(pts[i]) == len(lns[i])
        if len(pts[i] & pts[j]) != len(lns[i] & lns[j]):
            assert not matches[i, j]
            kind = "different fixed counts"
        elif not matches[i, j]:
            kind = "equal counts, no relabeling"
        else:
            kind = "simultaneous relabeling"
        counts[kind] += 1
        examples.setdefault(kind, (words[group[i]], words[group[j]]))
    assert counts == {"different fixed counts": 4452, "equal counts, no relabeling": 19656,
                      "simultaneous relabeling": 4116}
    assert examples["equal counts, no relabeling"] == ("A", "C")
    print(counts, examples)
    return counts


if __name__ == "__main__":
    experiment()
