"""Exact verification of the six-copy quotient-space protocol. Standard library only."""
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction
from itertools import product
from math import factorial, prod

FIELD = range(3)
POINTS = tuple(product(FIELD, repeat=4))
DIRECTIONS = tuple(u for u in POINTS if any(u) and next(x for x in u if x) == 1)


def representative(point):
    return (0, *point, -sum(point) % 3)


def word_type(word):
    return tuple(sorted(word.count(i) for i in FIELD))


def measurement_record(point):
    a, b, c, d = point
    j = (b - c if d == 0 else b + c) % 3
    k = (c if j == d else a + c) % 3
    return d, j, k


def orbit_coefficients(point, frequency):
    """Coefficients of sqrt(3) times the orbit amplitude in Z[omega]."""
    word = representative(point)
    bins = defaultdict(lambda: [0, 0, 0])
    for shift in FIELD:
        shifted = tuple((x + shift) % 3 for x in word)
        monomial = tuple(shifted.count(i) for i in FIELD)
        bins[monomial][frequency * shift % 3] += 1
    return {monomial: (n0 - n2, n1 - n2) for monomial, (n0, n1, n2) in bins.items()
            if n0 != n2 or n1 != n2}


def equivalent_polynomials(left, right):
    for _ in FIELD:
        if left == right:
            return True
        # omega*(x + y omega) = -y + (x-y)omega.
        left = {monomial: (-y, x - y) for monomial, (x, y) in left.items()}
    return False


def coordinate_mean(poly):
    return sum(
        Fraction(2 * (x*x - x*y + y*y) * prod(factorial(j) for j in monomial),
                 3 * factorial(8))
        for monomial, (x, y) in poly.items()
    )


def verify_tree(frequency):
    leaves = defaultdict(list)
    for point in POINTS:
        leaves[measurement_record(point)].append(point)
    assert len(leaves) == 27 and all(len(leaf) == 3 for leaf in leaves.values())
    counts = Counter()
    mean = Fraction(0)
    for leaf in leaves.values():
        live = [(orbit_coefficients(point, frequency), word_type(representative(point)))
                for point in leaf]
        live = [(poly, kind) for poly, kind in live if poly]
        if len(live) != 2:
            continue
        (first, kind), (second, other_kind) = live
        if not equivalent_polynomials(first, second):
            continue
        assert kind == other_kind
        counts[kind] += 1
        mean += coordinate_mean(first) + coordinate_mean(second)
    assert counts == {(1, 1, 4): 12, (0, 3, 3): 6} and mean == Fraction(1, 20)
    return counts, mean


def optimal_diagonal_tree():
    # Eigenspace labels in the canonical nonzero sector. Each split measures
    # one more nonconstant linear functional on the surviving affine flat.
    kinds = [word_type(representative(x)) for x in POINTS]
    evaluations = [tuple(sum(a*b for a,b in zip(x,u)) % 3 for x in POINTS)
                   for u in DIRECTIONS]

    @cache
    def solve(flat):
        if len(flat) == 3:
            leaf = Counter(kinds[i] for i in flat)
            if leaf[(2, 2, 2)] == 1:
                if leaf[(1, 1, 4)] == 2:
                    return 2
                if leaf[(0, 3, 3)] == 2:
                    return 3
            return 0
        seen = set()
        best = 0
        for values in evaluations:
            children = tuple(tuple(i for i in flat if values[i] == value) for value in FIELD)
            if not all(children):
                continue
            partition = tuple(sorted(children))
            if partition in seen:
                continue
            seen.add(partition)
            best = max(best, sum(solve(child) for child in children))
        return best

    return Fraction(solve(tuple(range(81))), 840)


if __name__ == "__main__":
    for k in (1, 2):
        counts, mean = verify_tree(k)
        print(f"Canonical sector k={k}: {counts[(1, 1, 4)]} type-411 leaves, "
              f"{counts[(0, 3, 3)]} type-330 leaves, Haar contribution {mean}.")
    assert optimal_diagonal_tree() == mean
    print(f"Eight syndrome sectors give {8 * mean}; restricted tree optimum verified.")
