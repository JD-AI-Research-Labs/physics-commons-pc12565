"""Finite diagnostics for absorbing boxes, fractional storage and the expansion."""

from fractions import Fraction
from itertools import product
from random import Random


def absorb(side, dimension, rng):
    points = list(product(range(side), repeat=dimension))
    center = (side // 2,)*dimension
    points.remove(center)
    boundary = [x for x in points if any(z in (0, side-1) for z in x)]
    nbr = {x: [y for y in points if sum(abs(i-j) for i, j in zip(x, y)) == 1]
           for x in points}

    def run(arrivals, bulk):
        mass = dict.fromkeys(points, 0)
        jumps = mass.copy()
        batches = [arrivals] if bulk else [[x] for x in arrivals]
        for batch in batches:
            for x in batch:
                mass[x] += 1
            while True:
                site = next((x for x in points if mass[x] > 1), None)
                if site is None:
                    break
                dest = nbr[site][jumps[site] % len(nbr[site])]
                mass[site] -= 1
                mass[dest] += 1
                jumps[site] += 1
                assert jumps[site] <= 20*len(points)**3
        assert sum(mass.values()) == len(arrivals)
        assert center not in mass
        return mass, jumps

    cap = side**dimension // 4
    for _ in range(100):
        v = rng.choices(boundary, k=cap)
        assert run(v, False) == run(v, True)
    return 100


def tree(side, dimension, rng):
    points = list(product(range(side), repeat=dimension))
    cap = Fraction(3, 5)
    counts = dict.fromkeys(points, 0)
    for x in rng.choices(points, k=int(cap*len(points))):
        counts[x] += 1
    stored = dict.fromkeys(points, Fraction(0))

    def store(box):
        axes = []
        for lo, hi in box:
            mid = (lo + hi) // 2
            axes.append([(lo, mid), (mid, hi)] if hi-lo > 1 else [(lo, hi)])
        cells = list(product(*(range(a, b) for a, b in box)))
        total = sum(counts[x] for x in cells)
        if len(cells) == 1:
            excess = Fraction(total)
        else:
            excess = sum(store(child) for child in product(*axes))
        before = sum(stored[x] for x in cells) + excess
        for x in cells:
            add = min(cap-stored[x], excess)
            stored[x] += add
            excess -= add
        assert total == before == sum(stored[x] for x in cells) + excess
        assert excess == max(0, total-cap*len(cells))
        return excess

    assert store([(0, side)]*dimension) == 0
    assert sum(stored.values()) == sum(counts.values())
    assert all(0 <= z <= cap for z in stored.values())


def factorial_checks():
    """Compare (E1) with exact binomial falling factorial moments."""
    from math import prod
    trials = 0
    for s in (Fraction(3, 10), Fraction(2, 7), Fraction(5, 6)):
        # D_a(s,z) as a sparse polynomial in z via the exponential recurrence
        symbols = [{0: Fraction(1)}]
        for a in range(1, 17):
            coef = {}
            for b in range(1, a+1):
                g = (-1)**b * s * b / ((b+1)*a)
                for j, c in symbols[a-b].items():
                    coef[j+b+1] = coef.get(j+b+1, 0) + g*c
            symbols.append(coef)
        for m in range(17):
            # E[(n)_m]/v^m = product(s-i/N) for i=0,...,m-1
            exact = [Fraction(1)]
            for i in range(m):
                exact = [s*b - i*c for b, c in
                         zip(exact+[0], [0]+exact)]
            for a, poly in enumerate(symbols):
                calc = sum(c * prod(range(m-j+1, m+1)) * s**(m-j)
                           for j, c in poly.items() if j <= m)
                assert calc == (exact[a] if a <= m else 0)
                trials += 1
    return trials


if __name__ == "__main__":
    rng = Random(12565)
    print("Rotor replays", sum(absorb(l, d, rng) for l, d in
                                [(9, 1), (21, 1), (5, 2), (7, 2), (5, 3)]))
    trials = 0
    for d in [1, 2, 3]:
        for l in range(3, 10):
            for _ in range(4):
                tree(l, d, rng)
                trials += 1
    print("Capped profiles", trials)
    print("Expansion coefficients", factorial_checks())
