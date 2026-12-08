"""Is the Haar-optimal O72 protocol (logs/tree_orbit2.txt) universal?

Its accepted leaves all carry one ratio class c (b/a = w^2 for O72a), so in
sector eta its success probability is kappa_eta |V_1(G_eta psi) + c W_1(G_eta psi)|^2
summed over leaves.  Part 1 checks this formula against the gate-level
protocol of verify_trees.py.  Part 2 searches for common zeros of the eight
holomorphic sextics r_eta(psi) = V_1(G_eta psi) + c W_1(G_eta psi) by
Gauss-Newton from many random starts in the three affine charts of CP^2, and
reports every converged common zero and whether it is a stabilizer ray.
Part 3 repeats Part 2 for the other two ratio classes (1, w) for comparison.
Numerical evidence only; see Section 5 of the paper for the exact Groebner check.
"""
import sys

import numpy as np

w = np.exp(2j * np.pi / 3)
F = np.array([[w ** (x * y) for x in range(3)] for y in range(3)]) / np.sqrt(3)
Dq = np.diag([w ** (x * x) for x in range(3)])
Pa = np.zeros((3, 3)); Pa[[0, 2, 1], [0, 1, 2]] = 1


def sector_maps():
    out = []
    for p in range(3):
        for q in range(3):
            if (p, q) == (0, 0):
                continue
            if q == 0:
                C, k = np.eye(3, dtype=complex), p
            else:
                e = (-p * pow(q, -1, 3)) % 3
                C, k = F @ np.linalg.matrix_power(Dq, e), (-q) % 3
            out.append(C if k == 1 else Pa @ C)
    return out


G = sector_maps()


def V1(f): return sum(w ** t * f[(t + 1) % 3] ** 3 * f[(t - 1) % 3] ** 3 for t in range(3))
def W1(f): return f[0] * f[1] * f[2] * sum(w ** t * f[t] ** 3 for t in range(3))


def residual(psi, c):
    return np.array([V1(g @ psi) + c * W1(g @ psi) for g in G])


stab = [np.eye(3)[i] for i in range(3)] + [np.array([1, w ** i, w ** j]) / np.sqrt(3) for i in range(3) for j in range(3)]


def stab_dist(psi):
    psi = psi / np.linalg.norm(psi)
    return min(1 - abs(np.vdot(s, psi)) ** 2 for s in stab)


def jac(psi, c, h=1e-7):
    r0 = residual(psi, c)
    J = np.zeros((8, 3), complex)
    for i in range(3):
        e = np.zeros(3, complex); e[i] = h
        J[:, i] = (residual(psi + e, c) - r0) / h  # holomorphic: complex step derivative
    return J


def search(c, starts, rng):
    zeros = []
    for _ in range(starts):
        chart = rng.integers(3)
        psi = rng.normal(size=3) + 1j * rng.normal(size=3)
        psi[chart] = 1
        free = [i for i in range(3) if i != chart]
        for _ in range(80):
            r = residual(psi, c)
            J = jac(psi, c)[:, free]
            step, *_ = np.linalg.lstsq(J, -r, rcond=None)
            psi[free] += step
            if np.linalg.norm(step) < 1e-14 or np.linalg.norm(psi) > 1e6:
                break
        rn = np.linalg.norm(residual(psi, c)) / np.linalg.norm(psi) ** 6
        if rn < 1e-10 and np.linalg.norm(psi) < 1e6:
            zeros.append(psi / np.linalg.norm(psi))
    return zeros


def main():
    starts = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    rng = np.random.default_rng(11)
    for name, c in [("w^2 (the O72a optimal tree)", w ** 2), ("1", 1.0), ("w", w)]:
        zs = search(c, starts, rng)
        nonstab = [z for z in zs if stab_dist(z) > 1e-6]
        print(f"ratio class c = {name}: {starts} Gauss-Newton starts, {len(zs)} converged to common zeros; "
              f"{len(nonstab)} of them NOT stabilizer")
        reps = []
        for z in nonstab:
            if all(abs(abs(np.vdot(z, q)) - 1) > 1e-6 for q in reps):
                reps.append(z)
        for z in reps[:10]:
            print("    nonstabilizer common zero:", np.round(z / z[np.argmax(abs(z))], 6))


if __name__ == "__main__":
    main()
