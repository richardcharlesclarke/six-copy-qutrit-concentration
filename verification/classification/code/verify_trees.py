"""Gate-level verification of a complete eight-sector six-copy protocol built
from an extracted tree (logs/tree_orbit<k>.txt, written by tree_extract.cpp).

Protocol: measure the collective syndrome (p,q) of X^{x6}, Z^{x6}; reject
(0,0); apply the Clifford G_{p,q}^{x6} mapping that sector to (1,0)
(G = C_{p,q} of the paper for k=1, parity*C_{p,q} for k=2); decode the
sector (M, 729 -> 81); run the tree (three Pauli eigenprojections with the
decode D built from the Weyl operator); on an accepted leaf apply the single
qutrit Clifford g that maps the leaf ray to the fixed target T.

Checks (all in the 729-dimensional input space):
  * G^{x6} Pi_eta G^{dag x6} = Pi_{1,0} for each sector;
  * tree consistency (one measurement per node) and D D^dag = I, W D^dag = w^j D^dag;
  * every accepted branch B = g K M G^{x6} satisfies B Sym^6 = C T exactly
    (rank 1 with range T, residual printed);
  * Haar yield sum_eta sum_leaf tr(B Pi_S B^dag)/28, compared with 8*score/45360;
  * success probability on named and random inputs (universality, numerically;
    the proof is the two-ratio-class argument of Section 5 of the paper).

Usage: python3 verify_trees.py logs/tree_orbit1.txt [target_index]
"""
import itertools
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from verify_constructions import decode, check_decode, sector_decode, digits, sym_tensor, compositions  # noqa: E402

w = np.exp(2j * np.pi / 3)
X1 = np.roll(np.eye(3), 1, axis=0)
Z1 = np.diag([w ** x for x in range(3)])
F = np.array([[w ** (x * y) for x in range(3)] for y in range(3)]) / np.sqrt(3)
Dq = np.diag([w ** (x * x) for x in range(3)])
Pa = np.zeros((3, 3)); Pa[[0, 2, 1], [0, 1, 2]] = 1  # |x> -> |-x>

TARGETS = {0: np.array([0, 1, 1]), 1: np.array([0, 1, -1]), 2: np.array([0, 2 + w, -3 - 3 * w]),
           3: np.array([0, 3 * w, 1 - w]), 4: np.array([-4 - 4 * w, 1, w]), 5: np.array([1, -1, -1])}


def kron6(g):
    out = np.array([[1.0 + 0j]])
    for _ in range(6):
        out = np.kron(out, g)
    return out


def clifford_group():
    def key(m):
        f = m.reshape(-1); p = next(i for i in range(9) if abs(f[i]) > 1e-9)
        f = f / f[p]
        return tuple(np.round(np.concatenate([f.real, f.imag]), 6) + 0.0)
    seen, fr = {key(np.eye(3)): np.eye(3, dtype=complex)}, [np.eye(3, dtype=complex)]
    while fr:
        nx = []
        for g in fr:
            for h in (F, Dq, X1):
                k = h @ g; kk = key(k)
                if kk not in seen:
                    seen[kk] = k; nx.append(k)
        fr = nx
    assert len(seen) == 216
    return list(seen.values())


CLIFF = clifford_group()


def sector_cliffords():
    out = {}
    for p in range(3):
        for q in range(3):
            if (p, q) == (0, 0):
                continue
            if q == 0:
                C, k = np.eye(3, dtype=complex), p
            else:
                e = (-p * pow(q, -1, 3)) % 3
                C, k = F @ np.linalg.matrix_power(Dq, e), (-q) % 3
            out[(p, q)] = C if k == 1 else Pa @ C
    return out


def collective_projector(p, q):
    X6, Z6 = kron6(X1), kron6(Z1)
    PX = sum(w ** (-m * p) * np.linalg.matrix_power(X6, m) for m in range(3)) / 3
    PZ = sum(w ** (-m * q) * np.linalg.matrix_power(Z6, m) for m in range(3)) / 3
    return PX @ PZ


def to_rs(shift, clock, n):
    return digits(shift, n), digits(clock, n)


def main():
    path = sys.argv[1]
    lines = open(path).read().splitlines()
    tgt_idx = int(sys.argv[2]) if len(sys.argv) > 2 else int([l for l in lines if l.startswith("target")] and {
        "Norrell": 0, "Strange": 1, "O72a": 2, "O72b": 3, "O108a": 4, "O108b": 5}[lines[0].split()[1]])
    score = int([l for l in lines if l.startswith("tree score")][0].split()[2])
    T = TARGETS[tgt_idx].astype(complex); T /= np.linalg.norm(T)
    leaves = []
    nodes = {}
    for l in lines:
        if not l.startswith("LEAF"):
            continue
        f = l.split()
        nums = list(map(int, f[1:10]))
        steps = [(nums[3 * i], nums[3 * i + 1], nums[3 * i + 2]) for i in range(3)]
        for lvl in range(3):  # tree consistency
            key = tuple(steps[i][2] for i in range(lvl)) + tuple((steps[i][0], steps[i][1]) for i in range(lvl))
            meas = (steps[lvl][0], steps[lvl][1])
            assert nodes.setdefault((lvl, tuple(steps[i][2] for i in range(lvl))), meas) == meas, "inconsistent tree"
        leaves.append((steps, f[f.index("class") + 1]))
    M = sector_decode(1)
    sym = [sym_tensor(c) for c in compositions()]
    sym = [s / np.linalg.norm(s) for s in sym]
    Gs = sector_cliffords()
    P10 = collective_projector(1, 0)
    total = 0.0
    worst = 0.0
    branches = []
    for eta, G in Gs.items():
        G6 = kron6(G)
        assert np.allclose(G6 @ collective_projector(*eta) @ G6.conj().T, P10), f"sector map {eta}"
        for steps, cls in leaves:
            K = np.eye(81, dtype=complex)
            for n, (sh, cl, o) in zip((4, 3, 2), steps):
                r, s = to_rs(sh, cl, n)
                Dm = decode(r, s, o, n); check_decode(Dm, r, s, o, n)
                K = Dm @ K
            B = K @ M @ G6
            outs = np.array([B @ s for s in sym])
            # leaf ray
            t = outs[np.argmax(np.linalg.norm(outs, axis=1))]
            t = t / np.linalg.norm(t)
            g = next((g for g in CLIFF if abs(abs(np.vdot(T, g @ t)) - 1) < 1e-9), None)
            assert g is not None, f"leaf ray not in target orbit: {steps}"
            Bg = g @ B
            resid = max(np.linalg.norm(o - np.vdot(T, o) * T) for o in Bg @ np.array(sym).T.T) if False else \
                max(np.linalg.norm(o - np.vdot(T, o) * T) for o in outs @ g.T)
            worst = max(worst, resid)
            total += sum(np.linalg.norm(o) ** 2 for o in outs) / 28
            branches.append(Bg)
    expect = 8 * score / 45360
    print(f"{path}: target index {tgt_idx}; {len(leaves)} accepted leaves per sector; {len(branches)} branches in total")
    print(f"  all accepted branches map Sym^6 onto C*T after their output Clifford; max off-target residual {worst:.1e}")
    print(f"  gate-level Haar yield {total:.12f}; recursion 8*{score}/45360 = {Fraction(8 * score, 45360)} = {expect:.12f}")
    assert abs(total - expect) < 1e-10

    def p(psi):
        psi = psi / np.linalg.norm(psi)
        P6 = psi
        for _ in range(5):
            P6 = np.kron(P6, psi)
        return sum(np.linalg.norm(B @ P6) ** 2 for B in branches)

    named = {"Strange": [0, 1, -1], "Norrell": [0, 1, 1], "T-type": [1, np.exp(2j * np.pi / 9), np.exp(-2j * np.pi / 9)],
             "O72": [0, np.sqrt(3), -1j], "O108a": [2, 1, 1], "O108b": [1, 1, -1], "(1,1,0)": [1, 1, 0],
             "H-like (1,0,1)+...": [1 + np.sqrt(3), 1, 1], "stabilizer |0>": [1, 0, 0], "stabilizer flat": [1, w, w]}
    for k, v in named.items():
        print(f"  p({k}) = {p(np.array(v, complex)):.6g}")
    rng = np.random.default_rng(5)
    ps = [p(rng.normal(size=3) + 1j * rng.normal(size=3)) for _ in range(300)]
    print(f"  random inputs: min p = {min(ps):.3e}, mean p = {np.mean(ps):.4f} (Haar yield {expect:.4f})")


if __name__ == "__main__":
    main()
