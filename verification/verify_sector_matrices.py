"""Check the complete six-qutrit Kraus matrices. Optional dependency: NumPy."""
from collections import defaultdict
from functools import reduce
from itertools import product
from math import sqrt

import numpy as np

LABELS = range(3)
OMEGA = np.exp(2j * np.pi / 3)
WORDS = list(product(LABELS, repeat=6))
INDEX = {word: i for i, word in enumerate(WORDS)}
REJECT = ((0, 1, 2), (1, 2, 1), (2, 2, 1))


def tensor_six(matrix):
    return reduce(np.kron, [matrix] * 6)


def symmetric_basis():
    counts = [tuple(word.count(t) for t in LABELS) for word in WORDS]
    columns = [np.array([m == kind for m in counts], dtype=float) for kind in sorted(set(counts))]
    return np.column_stack([column / np.linalg.norm(column) for column in columns])


def canonical_kraus(k):
    lines = defaultdict(list)
    for a, b, c, d in product(LABELS, repeat=4):
        i = d
        j = (b-c if i == 0 else b+c) % 3
        h = (c if i == j else a+c) % 3
        if h != REJECT[i][j]:
            lines[i, j, h].append((0, a, b, c, d, (-a-b-c-d) % 3))
    assert len(lines) == 18

    branches = []
    for (i, j, _), words in lines.items():
        branch = np.zeros((3, 729), dtype=complex)
        live = 0
        for word in words:
            counts = [word.count(label) for label in LABELS]
            if counts == [2, 2, 2]:
                row, correction = 0, 1
            else:
                marker = counts.index(0 if i == j else 4)
                live += 1
                row, correction = live, OMEGA**(k * marker)
            for shift in LABELS:
                shifted = tuple((x + shift) % 3 for x in word)
                branch[row, INDEX[shifted]] = correction * OMEGA**(k*shift) / sqrt(3)
        assert live == 2
        branches.append(branch)
    return np.stack(branches)


def main():
    fourier = OMEGA ** np.outer(np.arange(3), np.arange(3)) / sqrt(3)
    chirp = np.diag([1, OMEGA, OMEGA])
    basis = symmetric_basis()
    canonical = {k: canonical_kraus(k).reshape(-1, 729) for k in (1, 2)}
    shifted_columns = [INDEX[tuple((x+1) % 3 for x in word)] for word in WORDS]
    clock_phases = np.array([OMEGA**(sum(word) % 3) for word in WORDS])
    all_rows, contributions = [], []
    for p, q in product(LABELS, repeat=2):
        if (p, q) == (0, 0):
            continue
        if q == 0:
            k, rotation = p, np.eye(3)
        else:
            u = -p * pow(q, -1, 3) % 3
            k, rotation = -q % 3, fourier @ np.linalg.matrix_power(chirp, u)
        rows = canonical[k] @ tensor_six(rotation)
        # These rows already act only on the selected joint eigenspace.
        assert np.allclose(rows[:, shifted_columns], OMEGA**p * rows)
        assert np.allclose(rows * clock_phases, OMEGA**q * rows)
        symmetric_rows = (rows @ basis).reshape(18, 3, 28)
        assert np.max(np.abs(symmetric_rows[:, 0])) < 1e-12
        assert np.max(np.abs(symmetric_rows[:, 1] - symmetric_rows[:, 2])) < 1e-12
        contribution = np.linalg.norm(symmetric_rows)**2 / 28
        assert abs(contribution - 1/20) < 1e-12
        all_rows.append(rows)
        contributions.append(contribution)

    rows = np.vstack(all_rows)
    assert rows.shape == (432, 729)
    assert np.max(np.abs(rows @ rows.conj().T - np.eye(432))) < 1e-12
    compressed = rows @ basis
    spectrum = np.linalg.eigvalsh(compressed.conj().T @ compressed)
    assert np.allclose(spectrum, [0]*12 + [3/5]*8 + [4/5]*8, atol=1e-12)
    stabilizers = list(np.eye(3)) + [
        np.array([1, OMEGA**i, OMEGA**j])/sqrt(3) for i, j in product(LABELS, repeat=2)
    ]
    for ray in stabilizers:
        assert np.linalg.norm(rows @ tensor_six(ray)) < 1e-12
    strange = np.array([0, 1, -1])/sqrt(2)
    assert abs(np.linalg.norm(rows @ tensor_six(strange))**2 - 1/2) < 1e-12
    print("144 accepted records verified on the full symmetric subspace.")
    print(f"Haar mean {sum(contributions):.12f}. Strange-state success 0.5.")
    print("Symmetric-space eigenvalues 0, 3/5 and 4/5 with multiplicities 12, 8 and 8.")


if __name__ == "__main__":
    main()
