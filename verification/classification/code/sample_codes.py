"""Independent cross-check of enumerate_targets.cpp by random sampling of
rank-3 stabilizer codes on the four decoded qutrits of sector (1,0).

No tree/decode conventions are shared with the C++ program.  For a random
isotropic triple of Weyl labels g1,g2,g3 in F_3^8 and random eigenvalues, the
code projector Q is the product of the three spectral projectors.  A code is
*compatible* if Q u = 0 and Q v, Q w' are parallel and not both zero.  The
logical target state is identified by a Clifford-invariant: the sorted list of
|<W_h>| over the 8 nontrivial logical Pauli classes h in L^perp / L.

Usage: python3 sample_codes.py [samples] [seed]
"""
import itertools
import sys
from collections import Counter, defaultdict

import numpy as np

w = np.exp(2j * np.pi / 3)
X = np.roll(np.eye(3), 1, axis=0)  # X|x> = |x+1>
Z = np.diag([w ** x for x in range(3)])


def weyl1(p, q):
    return np.linalg.matrix_power(X, p) @ np.linalg.matrix_power(Z, q)


W1 = {(p, q): weyl1(p, q) for p in range(3) for q in range(3)}


def weyl(g):  # g = (p1..p4, q1..q4)
    M = np.array([[1.0 + 0j]])
    for i in range(4):
        M = np.kron(M, W1[(g[i], g[4 + i])])
    return M


def symp(g, h):
    return (sum(g[4 + i] * h[i] - g[i] * h[4 + i] for i in range(4))) % 3


def modes():
    u = np.zeros(81, complex); u[0] = 1
    v = np.zeros(81, complex); wv = np.zeros(81, complex)
    for idx, x in enumerate(itertools.product(range(3), repeat=4)):
        # little-endian digits as in the C++ code: x[0] is the lowest digit
        digits = list(reversed(x))
        word = [0] + digits + [(-sum(digits)) % 3]
        cnt = Counter(word)
        point = sum(d * 3 ** i for i, d in enumerate(digits))
        for l in range(3):
            if cnt[l] == 0 and cnt[(l + 1) % 3] == 3:
                v[point] = w ** (-l)
            if cnt[l] == 4:
                wv[point] = w ** (-l)
    assert abs(np.vdot(v, v) - 20) < 1e-9 and abs(np.vdot(wv, wv) - 30) < 1e-9
    return u, v, wv


def invariant(state, paulis):
    """Clifford invariant: for each Pauli direction (pairs W, W^2 counted once),
    the sorted outcome distribution of measuring it; then sort the list."""
    s = state / np.linalg.norm(state)
    dists, seen = [], []
    for P in paulis:
        def prop(A, B):
            return abs(abs(np.vdot(A, B)) - np.linalg.norm(A) * np.linalg.norm(B)) < 1e-6
        if any(prop(P @ P, Q) or prop(P, Q) for Q in seen):
            continue
        seen.append(P)
        probs = []
        for j in range(3):
            proj = sum(w ** (-m * j) * np.linalg.matrix_power(P, m) for m in range(3)) / 3
            probs.append(round(float(np.vdot(s, proj @ s).real), 6) + 0.0)
        dists.append(tuple(sorted(probs)))
    assert len(dists) == 4, len(dists)
    return tuple(sorted(dists))


def single_qutrit_invariant(t):
    t = np.array(t, complex)
    return invariant(t, [W1[k] for k in W1 if k != (0, 0)])


def main():
    samples = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    u, v, wv = modes()
    allg = [g for g in itertools.product(range(3), repeat=8) if any(g)]
    known = {
        "Norrell (0,1,1)": single_qutrit_invariant([0, 1, 1]),
        "Strange (0,1,-1)": single_qutrit_invariant([0, 1, -1]),
        "O72 (0,1,sqrt3*e^{i7pi/6})": single_qutrit_invariant([0, 1, np.sqrt(3) * np.exp(7j * np.pi / 6)]),
        "O108a (1,2w^2,w^2)": single_qutrit_invariant([1, 2 * w ** 2, w ** 2]),
        "O108b (1,-1,-1)": single_qutrit_invariant([1, -1, -1]),
        "T-type (1,z,z^-1)": single_qutrit_invariant([1, np.exp(2j * np.pi / 9), np.exp(-2j * np.pi / 9)]),
        "stabilizer": single_qutrit_invariant([1, 0, 0]),
    }
    names = {}
    for k, inv in known.items():
        names.setdefault(inv, []).append(k)
    found = Counter()
    ratios = defaultdict(Counter)
    compat = 0
    for _ in range(samples):
        gens = []
        while len(gens) < 3:
            g = allg[rng.integers(len(allg))]
            if any(symp(g, h) for h in gens):
                continue
            # independence: g not in span of gens
            spanset = set()
            for coeffs in itertools.product(range(3), repeat=len(gens)):
                spanset.add(tuple(int(sum(c * h[i] for c, h in zip(coeffs, gens)) % 3) for i in range(8)))
            if tuple(g) in spanset:
                continue
            gens.append(g)
        Q = np.eye(81, dtype=complex)
        for g in gens:
            Wg = weyl(g)
            j = rng.integers(3)
            P = sum(w ** (-m * j) * np.linalg.matrix_power(Wg, m) for m in range(3)) / 3
            Q = Q @ P
        if np.linalg.norm(Q @ u) > 1e-9:
            continue
        x, y = Q @ v, Q @ wv
        nx, ny = np.linalg.norm(x), np.linalg.norm(y)
        if nx < 1e-9 and ny < 1e-9:
            continue
        if nx > 1e-9 and ny > 1e-9 and abs(abs(np.vdot(x, y)) - nx * ny) > 1e-7:
            continue
        compat += 1
        t = x if nx > 1e-9 else y
        # logical Pauli classes: L^perp / L
        perp = [h for h in allg if all(symp(h, g) == 0 for g in gens)]
        Lset = set()
        for coeffs in itertools.product(range(3), repeat=3):
            Lset.add(tuple(int(sum(c * h[i] for c, h in zip(coeffs, gens)) % 3) for i in range(8)))
        reps, seen = [], set()
        for h in perp:
            if h in seen:
                continue
            coset = {tuple((np.array(h) + np.array(l)) % 3) for l in Lset}
            seen |= coset
            if h not in Lset:
                reps.append(h)
        assert len(reps) == 8
        inv = invariant(Q @ t, [Q @ weyl(h) @ Q for h in reps])
        found[inv] += 1
        if nx < 1e-9:
            r = "only w'"
        elif ny < 1e-9:
            r = "only v"
        else:
            i = int(np.argmax(np.abs(x)))
            c = y[i] / x[i]
            r = f"b/a={c.real:+.4f}{c.imag:+.4f}i"
        ratios[inv][r] += 1
    print(f"samples {samples}, compatible codes {compat}")
    for inv, c in found.most_common():
        print(f"{c:7d}  {names.get(inv, ['UNKNOWN'])}  invariant {inv}")
        for r, rc in sorted(ratios[inv].items()):
            print(f"           {r}: {rc}")
    print("\nknown invariants:")
    for k, inv in known.items():
        print(f"  {k}: {inv}")


if __name__ == "__main__":
    main()
