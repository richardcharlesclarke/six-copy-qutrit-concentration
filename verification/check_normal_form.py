"""Numerical stress tests independent of the integer proof. Requires NumPy."""

from collections import Counter
from itertools import product
from math import sqrt

import numpy as np

OMEGA = np.exp(2j * np.pi / 3)
X = np.roll(np.eye(3, dtype=complex), 1, axis=0)
Z = np.diag(OMEGA ** np.arange(3))
FOURIER = OMEGA ** np.outer(np.arange(3), np.arange(3)) / sqrt(3)
PAULIS = np.array([
    np.linalg.matrix_power(X, r) @ np.linalg.matrix_power(Z, s)
    for r, s in product(range(3), repeat=2)
])


def tensor(factors):
    matrix = np.ones((1, 1), dtype=complex)
    for factor in factors:
        matrix = np.kron(matrix, factor)
    return matrix


def weyl(shift, clock):
    return tensor(PAULIS[3*r+s] for r, s in zip(shift, clock))


def projectors(matrix):
    square = matrix @ matrix
    identity = np.eye(len(matrix))
    return [(identity + OMEGA**(-j)*matrix + OMEGA**(-2*j)*square) / 3 for j in range(3)]


def measurements(n):
    for direction in product(range(3), repeat=2*n):
        if next((x for x in direction if x), 0) != 1:
            continue
        shift, clock = direction[:n], direction[n:]
        for outcome, projector in enumerate(projectors(weyl(shift, clock))):
            yield shift, clock, outcome, projector


def check_ancilla_elimination():
    for logical in (1, 2):
        ancillas = 3 - logical
        encoding = np.eye(27)[:, ::3**ancillas]
        largest_error = 0.
        for shift, clock, j, projector in measurements(3):
            compressed = encoding.conj().T @ projector @ encoding
            if any(shift[logical:]):
                expected = np.eye(3**logical) / 3
            else:
                expected = projectors(weyl(shift[:logical], clock[:logical]))[j]
            largest_error = max(largest_error, np.max(abs(compressed - expected)))
        assert largest_error < 1e-12
        print(f"{logical} logical, {ancillas} ancillas: 1092 outcomes, error {largest_error:.2e}")


def check_final_readout():
    # One logical input, one zero ancilla, two arbitrary Pauli measurements.
    # Keep each outcome, then select one of three final Clifford frames and
    # measure the discarded register. The test classifies the actual Kraus map.
    two_site_projectors = np.array([p for _, _, _, p in measurements(2)])
    encoding = np.eye(9)[:, ::3]
    first = two_site_projectors @ encoding
    two_steps = (two_site_projectors[:, None] @ first).reshape(-1, 9, 3)
    addition = np.zeros((9, 9))
    for a, b in product(range(3), repeat=2):
        addition[3*a + (a+b) % 3, 3*a+b] = 1
    f_ancilla = np.kron(np.eye(3), FOURIER)
    chirp = np.diag([1, 1, OMEGA])
    frames = [np.eye(9), addition @ f_ancilla,
              np.kron(FOURIER, chirp) @ addition.T @ f_ancilla @ addition]

    stabilizers = np.array([p for _, _, _, p in measurements(1)])
    counts = Counter()
    largest_error = 0.
    for frame in frames:
        for j in range(3):
            branches = (frame @ two_steps)[:, j::3, :]
            norms = np.linalg.norm(branches, axis=(1, 2))
            live = norms > 1e-9
            counts['zero'] += int(np.sum(~live))
            maps = branches[live] / norms[live, None, None]
            outputs = maps @ maps.conj().transpose(0, 2, 1)
            purity = (abs(outputs)**2).sum(axis=(1, 2))
            pure = purity > 0.9
            counts['rank-one stabilizer'] += int(np.sum(pure))
            errors = abs(outputs[pure, None] - stabilizers[None]).max(axis=(2, 3))
            largest_error = max(largest_error, errors.min(axis=1).max(initial=0))
            unitaries = maps[~pure] * sqrt(3)
            counts['scaled Clifford'] += len(unitaries)
            adjoints = unitaries.conj().transpose(0, 2, 1)
            largest_error = max(largest_error, abs(unitaries @ adjoints - np.eye(3)).max(initial=0))
            for generator in (X, Z):
                images = unitaries @ generator @ adjoints
                overlaps = abs(np.einsum('kxy,mxy->km', images, PAULIS.conj())) / 3
                largest_error = max(largest_error, abs(overlaps.max(axis=1)-1).max(initial=0))
    assert sum(counts.values()) == 129600 and largest_error < 1e-12
    print(f"129600 refined terminal branches: {dict(counts)}, error {largest_error:.2e}")


def check_collective_modes():
    words = list(product(range(3), repeat=6))
    lookup = {word: i for i, word in enumerate(words)}
    types = [tuple(word.count(j) for j in range(3)) for word in words]
    multiplicities = Counter(types)
    kind = {t: i for i, t in enumerate(sorted(multiplicities))}
    symmetric = np.zeros((729, 28), dtype=complex)
    for i, t in enumerate(types):
        symmetric[i, kind[t]] = 1 / sqrt(multiplicities[t])

    encoding = np.zeros((729, 81), dtype=complex)
    modes = np.zeros((81, 3), dtype=complex)
    for i, relative in enumerate(product(range(3), repeat=4)):
        word = (0, *relative, -sum(relative) % 3)
        counts = np.bincount(word, minlength=3)
        if 6 in counts:
            modes[i, 0] = 1
        if 3 in counts:
            modes[i, 1] = OMEGA**(-int(counts.argmin())) / sqrt(20)
        if 4 in counts:
            modes[i, 2] = OMEGA**(-int(counts.argmax())) / sqrt(30)
        for t in range(3):
            shifted = tuple((x+t) % 3 for x in word)
            encoding[lookup[shifted], i] = OMEGA**(-t) / sqrt(3)

    compressed = encoding.conj().T @ symmetric
    error = np.linalg.norm(compressed @ compressed.conj().T - modes @ modes.conj().T, 2)
    assert error < 1e-13
    print(f"Canonical collective-sector projector discrepancy: {error:.2e}")

    inverse_shift = [lookup[tuple((x-1) % 3 for x in word)] for word in words]
    phases = OMEGA**np.array([sum(word) % 3 for word in words])
    collective_x = symmetric.conj().T @ symmetric[inverse_shift]
    collective_z = symmetric.conj().T @ (phases[:, None] * symmetric)
    sectors = [p @ q for p in projectors(collective_x) for q in projectors(collective_z)]
    assert np.max(abs(sum(sectors) - np.eye(28))) < 1e-12
    ranks = [np.linalg.matrix_rank(p, tol=1e-10) for p in sectors]
    assert list(ranks) == [4] + [3]*8

    chirp = np.diag([1, OMEGA, OMEGA])
    stabilizer_sums = []
    for basis in [np.eye(3), FOURIER, chirp @ FOURIER, chirp @ chirp @ FOURIER]:
        physical = sum(tensor([s[:, None]]*6)[:, 0] for s in basis.T) / sqrt(3)
        stabilizer_sums.append(symmetric.conj().T @ physical)
    columns = np.column_stack(stabilizer_sums)
    error = np.linalg.norm(columns @ np.linalg.pinv(columns) - sectors[0], 2)
    assert error < 1e-13
    print(f"Trivial sector spanned by four stabilizer sums. Projector discrepancy: {error:.2e}")


if __name__ == "__main__":
    check_ancilla_elimination()
    check_final_readout()
    check_collective_modes()
