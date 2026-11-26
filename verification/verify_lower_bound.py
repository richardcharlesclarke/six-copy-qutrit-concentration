"""Exhaustively verify the four-direction lemma for qutrits, with exact arithmetic.

Run with Python 3. The two tables count ordered quadruples of projective
balanced checks, one per Pauli direction in the fixed order X, Z, XZ, XZ².
These count witness quadruples, not stabilizer codes, circuits, or syndromes.
"""
from collections import Counter
from itertools import product

DIRECTIONS = ((1, 0), (0, 1), (1, 1), (1, 2))


def rank_mod_three(matrix):
    rows = [list(row) for row in matrix]
    pivot_row = 0
    for column in range(len(rows[0])):
        index = next((j for j in range(pivot_row, len(rows)) if rows[j][column]), None)
        if index is None:
            continue
        rows[pivot_row], rows[index] = rows[index], rows[pivot_row]
        # Both nonzero elements of F_3 are their own multiplicative inverses.
        inverse = rows[pivot_row][column]
        rows[pivot_row] = [(inverse * entry) % 3 for entry in rows[pivot_row]]
        for j in range(pivot_row + 1, len(rows)):
            scale = rows[j][column]
            rows[j] = [(a - scale * b) % 3 for a, b in zip(rows[j], rows[pivot_row])]
        pivot_row += 1
        if pivot_row == len(rows):
            break
    return pivot_row


def audit(copies):
    balanced = [
        row for row in product(range(3), repeat=copies)
        if sum(row) % 3 == 0 and next((entry for entry in row if entry), 0) == 1
    ]
    orthogonal = {
        row: {other for other in balanced if sum(a*b for a,b in zip(row, other)) % 3 == 0}
        for row in balanced
    }
    all_quadruples, admissible = Counter(), Counter()
    for u in balanced:
        for v in orthogonal[u]:
            for w in orthogonal[u] & orthogonal[v]:
                for x in orthogonal[u] & orthogonal[v] & orthogonal[w]:
                    witness = (u, v, w, x)
                    checks = [
                        tuple(s*t % 3 for s in direction for t in component)
                        for direction, component in zip(DIRECTIONS, witness)
                    ]
                    rank = rank_mod_three(checks)
                    all_quadruples[rank] += 1
                    # A character nonzero on all four chosen checks exists iff
                    # H b = c is consistent for a c with every entry nonzero.
                    consistent = any(
                        rank_mod_three([row+(value,) for row, value in zip(checks, character)]) == rank
                        for character in product((1, 2), repeat=4)
                    )
                    if consistent:
                        admissible[rank] += 1
                        if rank <= 3:
                            repeated, count = Counter(witness).most_common(1)[0]
                            assert rank == 3 and count == 3
                            # We normalized the first nonzero entry to one.
                            assert repeated.count(1) == 3 and repeated.count(2) == 0
    return len(balanced), dict(all_quadruples), dict(admissible)


def check_triple_projection():
    """Check (I + omega^-k X^3 + omega^-2k (X^3)^2) after the Z check.

    Here X^3 in the displayed sum denotes the threefold tensor product.
    Record each cubic monomial by its three exponents. Its coefficient
    is a list of three counts for phases 1, omega and omega squared.
    Such a coefficient is zero precisely when the three counts coincide.
    """
    for word in product(range(3), repeat=3):
        if sum(word) % 3:
            continue
        for outcome in (1, 2):
            contributions = {}
            for shift in range(3):
                source = tuple((index - shift) % 3 for index in word)
                monomial = tuple(source.count(index) for index in range(3))
                counts = contributions.setdefault(monomial, [0, 0, 0])
                counts[(-outcome * shift) % 3] += 1
            if len(set(word)) == 3:
                assert contributions == {(1, 1, 1): [1, 1, 1]}
            else:
                assert len(set(word)) == 1
                # This row is omega^(-k word[0]) times the row for (0,0,0).
                for value in range(3):
                    monomial = tuple(3 if index == value else 0 for index in range(3))
                    phase = (outcome * (value - word[0])) % 3
                    assert contributions[monomial] == [int(index == phase) for index in range(3)]


if __name__ == "__main__":
    check_triple_projection()
    print("Verified both nontrivial triple-projection outcomes on all computational words.")
    expected = {
        4: (13, {2: 4, 3: 48}, {3: 48}),
        5: (40, {2: 10, 3: 480, 4: 2880}, {3: 480, 4: 2880}),
    }
    for n in (4, 5):
        rays, total, usable = audit(n)
        assert (rays, total, usable) == expected[n]
        print(f"{n} copies: {rays} balanced rays; counts by span dimension")
        print(f"  all {dict(sorted(total.items()))}")
        print(f"  admitting a nonzero syndrome on each chosen check {dict(sorted(usable.items()))}")
