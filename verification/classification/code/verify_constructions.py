"""Physical-level check of six-copy constructions for each achievable orbit.

For each target orbit (and each (a:b) ratio class) this script
  1. finds, by random search, a branch K: (C^3)^{x4} -> C^3 made of three
     logical Pauli eigenprojections on the decoded sector (eigenvectors built
     here from the Weyl operator directly, not from the paper's closed form);
  2. checks that the Choi vector of K is a stabilizer state (exactly 3^5 of the
     3^10 Weyl operators have |expectation| = 1), so K is realisable as one
     postselected branch of a stabilizer circuit (gate teleportation);
  3. builds the full six-copy branch K o M, with M the decode of the canonical
     collective sector (729 -> 81), and checks on random inputs and on the 28
     symmetrised basis tensors that every output is parallel to one ray t;
  4. reports t's Clifford invariant (orbit identification) and the success
     probability on a few named inputs.

Usage: python3 verify_constructions.py [max_paths] [seed] [diag_bias]
"""
import itertools
import sys
from collections import Counter

import numpy as np

w = np.exp(2j * np.pi / 3)
X1 = np.roll(np.eye(3), 1, axis=0)
Z1 = np.diag([w ** x for x in range(3)])
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 7)


def digits(i, n):
    return [(i // 3 ** k) % 3 for k in range(n)]


def index(d):
    return sum(x * 3 ** k for k, x in enumerate(d))


def weyl_n(r, s, n):
    """X^r Z^s on n qutrits, X^r Z^s |x> = w^{s.x} |x+r>."""
    M = np.zeros((3 ** n, 3 ** n), complex)
    for i in range(3 ** n):
        x = digits(i, n)
        y = [(a + b) % 3 for a, b in zip(x, r)]
        M[index(y), i] = w ** (sum(a * b for a, b in zip(s, x)) % 3)
    return M


def decode(r, s, j, n):
    """Coisometry D (3^{n-1} x 3^n) onto the w^j eigenspace of X^r Z^s, with
    D^dag D the eigenprojector.  Rows are conjugated eigenvectors with first
    coefficient 1 on each orbit (built by the eigenvalue recursion)."""
    D = np.zeros((3 ** (n - 1), 3 ** n), complex)
    if not any(r):
        piv = next(k for k in range(n) if s[k])
        rows = [i for i in range(3 ** n) if sum(a * b for a, b in zip(s, digits(i, n))) % 3 == j]
        for i in rows:
            x = digits(i, n)
            D[index(x[:piv] + x[piv + 1:]), i] = 1
        return D
    piv = next(k for k in range(n) if r[k])
    for c in range(3 ** (n - 1)):
        cd = digits(c, n - 1)
        b = cd[:piv] + [0] + cd[piv:]
        alpha, pts = [1 + 0j], [b]
        for t in range(2):
            x = pts[-1]
            alpha.append(alpha[-1] * w ** (-j) * w ** (sum(a * bb for a, bb in zip(s, x)) % 3))
            pts.append([(a + bb) % 3 for a, bb in zip(x, r)])
        for a, x in zip(alpha, pts):
            D[c, index(x)] = np.conj(a) / np.sqrt(3)
    return D


def check_decode(D, r, s, j, n):
    Wm = weyl_n(r, s, n)
    P = D.conj().T @ D
    assert np.allclose(D @ D.conj().T, np.eye(3 ** (n - 1)))
    assert np.allclose(Wm @ D.conj().T, w ** j * D.conj().T), "not an eigenspace"


def directions(n):
    out = []
    for v in itertools.product(range(3), repeat=2 * n):
        if not any(v):
            continue
        lead = next(x for x in v if x)
        if lead == 1:
            out.append((list(v[:n]), list(v[n:])))
    assert len(out) == (9 ** n - 1) // 2
    return out


DIRS = {n: directions(n) for n in (2, 3, 4)}
DIAG = {n: [d for d in DIRS[n] if not any(d[0])] for n in DIRS}
DIAG_BIAS = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0


def modes():
    u = np.zeros(81, complex); u[0] = 1
    v = np.zeros(81, complex); wv = np.zeros(81, complex)
    for i in range(81):
        d = digits(i, 4)
        word = [0] + d + [(-sum(d)) % 3]
        cnt = Counter(word)
        for l in range(3):
            if cnt[l] == 0 and cnt[(l + 1) % 3] == 3:
                v[i] = w ** (-l)
            if cnt[l] == 4:
                wv[i] = w ** (-l)
    return u, v, wv


def sector_decode(k=1):
    """M: 729 -> 81, x (sum 0) -> w^{k x_1}/sqrt3 |x_2-x_1,...,x_5-x_1>."""
    M = np.zeros((81, 729), complex)
    for i in range(729):
        x = digits(i, 6)
        if sum(x) % 3:
            continue
        rep = [(xx - x[0]) % 3 for xx in x[1:5]]
        M[index(rep), i] += w ** (k * x[0] % 3) / np.sqrt(3)
    return M


def choi_is_stabilizer(K):
    """K: 3 x 81.  Choi vector on 5 qutrits; stabilizer iff exactly 3^5 Weyl
    operators have |<W>| = 1 (and then the state is their joint eigenvector)."""
    psi = K.reshape(-1)  # index = out*81 + in  -> 5 qutrits
    psi = psi / np.linalg.norm(psi)
    n = 5
    # Use characteristic function via FFT-free direct sum over Z-part:
    count = 0
    N = 3 ** n
    xs = np.array([digits(i, n) for i in range(N)])
    for r in itertools.product(range(3), repeat=n):
        shifted = np.array([index([(a + b) % 3 for a, b in zip(x, r)]) for x in xs])
        # <psi| X^r Z^s |psi> = sum_x conj(psi[x+r]) w^{s.x} psi[x]
        prod = np.conj(psi[shifted]) * psi
        for s in itertools.product(range(3), repeat=n):
            ph = w ** ((xs @ np.array(s)) % 3)
            if abs(abs(np.sum(prod * ph)) - 1) < 1e-9:
                count += 1
    return count


def invariant(t):
    t = t / np.linalg.norm(t)
    out = []
    for (p, q) in [(0, 1), (1, 0), (1, 1), (1, 2)]:
        Wd = np.linalg.matrix_power(X1, p) @ np.linalg.matrix_power(Z1, q)
        ev, vecs = np.linalg.eig(Wd)
        probs = sorted(round(float(abs(np.vdot(vecs[:, i] / np.linalg.norm(vecs[:, i]), t)) ** 2), 6) + 0.0 for i in range(3))
        out.append(tuple(probs))
    return tuple(sorted(out))


KNOWN = {
    "Norrell": invariant(np.array([0, 1, 1])),
    "Strange": invariant(np.array([0, 1, -1])),
    "O72": invariant(np.array([0, 1, np.sqrt(3) * np.exp(7j * np.pi / 6)])),
    "O108a": invariant(np.array([1, 2 * w ** 2, w ** 2])),
    "O108b": invariant(np.array([1, -1, -1])),
    "stabilizer": invariant(np.array([1, 0, 0])),
}
NAME = {v: k for k, v in KNOWN.items()}


def main():
    max_paths = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    u, v, wv = modes()
    M = sector_decode(1)
    found = {}
    decode_cache = {}

    def D(r, s, j, n):
        key = (tuple(r), tuple(s), j, n)
        if key not in decode_cache:
            Dm = decode(r, s, j, n)
            check_decode(Dm, r, s, j, n)
            decode_cache[key] = Dm
        return decode_cache[key]

    for it in range(max_paths):
        K = np.eye(81, dtype=complex)
        path = []
        for n in (4, 3, 2):
            if rng.random() < DIAG_BIAS:  # bias towards diagonal (r=0) tests
                r, s = DIAG[n][rng.integers(len(DIAG[n]))]
            else:
                r, s = DIRS[n][rng.integers(len(DIRS[n]))]
            j = int(rng.integers(3))
            K = D(r, s, j, n) @ K
            path.append((tuple(r), tuple(s), j))
        if np.linalg.norm(K @ u) > 1e-9:
            continue
        x, y = K @ v, K @ wv
        nx, ny = np.linalg.norm(x), np.linalg.norm(y)
        if max(nx, ny) < 1e-9:
            continue
        if nx > 1e-9 and ny > 1e-9 and abs(abs(np.vdot(x, y)) - nx * ny) > 1e-9:
            continue
        t = x if nx > 1e-9 else y
        name = NAME.get(invariant(t), "UNKNOWN")
        if nx < 1e-9:
            ratio = "(0:1) w' only"
        elif ny < 1e-9:
            ratio = "(1:0) v only"
        else:
            i = int(np.argmax(abs(x)))
            c = y[i] / x[i]
            ratio = f"(1:{c.real:+.3f}{c.imag:+.3f}i)"
        if (name, ratio) not in found:
            found[(name, ratio)] = (K, t, path)
    print(f"random paths tried: {max_paths}; distinct (orbit, ratio) classes found: {len(found)}\n")
    inputs = {
        "Strange (0,1,-1)": np.array([0, 1, -1]) / np.sqrt(2),
        "Norrell (0,1,1)": np.array([0, 1, 1]) / np.sqrt(2),
        "T-type": np.array([1, np.exp(2j * np.pi / 9), np.exp(-2j * np.pi / 9)]) / np.sqrt(3),
        "random": None,
    }
    for (name, ratio), (K, t, path) in sorted(found.items()):
        KM = K @ M
        that = t / np.linalg.norm(t)
        worst = 0.0
        for _ in range(20):
            psi = rng.normal(size=3) + 1j * rng.normal(size=3)
            psi /= np.linalg.norm(psi)
            P6 = psi
            for _ in range(5):
                P6 = np.kron(P6, psi)
            out = KM @ P6
            worst = max(worst, np.linalg.norm(out - np.vdot(that, out) * that))
        # symmetric basis: symmetrised monomial tensors
        sym_rank = np.linalg.matrix_rank(np.array([KM @ sym_tensor(c) for c in compositions()]), tol=1e-9)
        stab = choi_is_stabilizer(K)
        print(f"{name:10s} ratio {ratio:22s} Choi |<W>|=1 count {stab} (stabilizer iff 243); "
              f"rank on Sym^6 = {sym_rank}; max off-ray residual {worst:.1e}")
        print(f"           ray t = {np.round(t, 4)}  path {path}")
    return found


def compositions():
    return [(a, b, 6 - a - b) for a in range(7) for b in range(7 - a)]


_symcache = {}


def sym_tensor(c):
    if c in _symcache:
        return _symcache[c]
    vec = np.zeros(729, complex)
    for i in range(729):
        d = digits(i, 6)
        if (d.count(0), d.count(1), d.count(2)) == c:
            vec[i] = 1
    _symcache[c] = vec
    return vec


if __name__ == "__main__":
    main()
