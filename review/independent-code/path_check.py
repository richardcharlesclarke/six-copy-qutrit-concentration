"""Validate the column calculus against physical-space Kraus operators.
For random 3-measurement paths (diagonal and nondiagonal logical Paulis), build
  K_phys = A3 A2 A1 Venc^dag   (3 x 729),   with true 1/sqrt3 factors,
where Venc encodes my relative-coordinate logical basis of sector (1,0). Compare:
  (a) leaf test on columns  vs  physical exactness on random psi^{x6} (fixed ray in orbit N);
  (b) leaf score/(27*28*20*30) vs Haar contribution Tr(K Pi_sym K^dag)/28;
  (c) decode rows (scaled) are orthonormal and A^dag A equals the true eigenprojector of Z^s X^r
      on H_n (built from Kronecker products), for every direction at n=2,3 and sampled n=4."""
import numpy as np, itertools, sys
src = open('bellman.py').read().split("t0 = time.time()")[0]
ns = {}; exec(src, ns)
decode_maps, apply_map, leaf_scores = ns['decode_maps'], ns['apply_map'], ns['leaf_scores']
U, Vc, Wc, rays = ns['U'], ns['Vc'], ns['Wc'], ns['rays']
w = np.exp(2j*np.pi/3)
D4, D3, D2 = decode_maps(4), decode_maps(3), decode_maps(2)
def cplx(A):   # (3e, m, N) -> complex matrix sum_e w^e A_e
    return A[0] + w*A[1] + w**2*A[2]

# (c) eigenprojector check
X1 = np.roll(np.eye(3), 1, axis=0); Z1 = np.diag([1, w, w**2])
def pauli(r, s):
    M = np.array([[1.0+0j]])
    for ri, si in zip(r, s):
        M = np.kron(M, np.linalg.matrix_power(Z1, si) @ np.linalg.matrix_power(X1, ri))
    return M
rng = np.random.default_rng(3)
maxerr = 0
for n, DD in ((2, D2), (3, D3), (4, [D4[i] for i in rng.choice(len(D4), 60, replace=False)])):
    for rs, diag, maps in DD:
        r, s = np.array(rs[:n]), np.array(rs[n:])
        Pm = pauli(r, s)
        for j in range(3):
            A = cplx(maps[j]) / (1 if diag else np.sqrt(3))
            maxerr = max(maxerr, np.abs(A @ A.conj().T - np.eye(3**(n-1))).max())
            proj = sum((w**(-j*t)) * np.linalg.matrix_power(Pm, t) for t in range(3))/3
            maxerr = max(maxerr, np.abs(A.conj().T @ A - proj).max())
print("(c) max error of decode isometries vs Pauli eigenprojectors:", maxerr)

# physical encoding of sector (1,0) with my relative coordinates (pivot = last site)
k = 1
digits = np.array(list(itertools.product(range(3), repeat=6)))
pw = 3**np.arange(5, -1, -1)
zs = list(itertools.product(range(3), repeat=4))
Venc = np.zeros((729, 81), complex)
for zi, z in enumerate(zs):
    word = list(z) + [(-sum(z)) % 3, 0]
    for t in range(3):
        Venc[int(np.dot([(x+t) % 3 for x in word], pw)), zi] += w**(-k*t)/np.sqrt(3)
types = [(a, b, 6-a-b) for a in range(7) for b in range(7-a)]
cnt = np.stack([(digits == j).sum(1) for j in range(3)], 1)
Dk = np.zeros((28, 729))
for i, t in enumerate(types):
    m = (cnt == np.array(t)).all(1); Dk[i, m] = 1/np.sqrt(m.sum())
Psym = Dk.T @ Dk
# columns reproduce the decoded symmetric sector: span{u,v,w} == Venc^dag Pi_sym Venc range
Bc = (U[:, 0] + w*U[:, 1]), (Vc[:, 0] + w*Vc[:, 1]), (Wc[:, 0] + w*Wc[:, 1])
Hs = Venc.conj().T @ Psym @ Venc
Hc = np.outer(Bc[0], Bc[0].conj()) + np.outer(Bc[1], Bc[1].conj())/20 + np.outer(Bc[2], Bc[2].conj())/30
print("(b0) decoded Haar operator equals (uu^+ + vv^+/20 + ww^+/30):", np.abs(Hs - Hc).max())

orb = [r[:, 0] + w*r[:, 1] for r in rays]
def phys_exact(K):
    outs = []
    for _ in range(6):
        psi = rng.normal(size=3) + 1j*rng.normal(size=3); psi /= np.linalg.norm(psi)
        v = psi
        for _ in range(5): v = np.kron(v, psi)
        o = K @ v
        if np.linalg.norm(o) > 1e-10: outs.append(o/np.linalg.norm(o))
    if not outs: return False
    for y in orb:
        y = y/np.linalg.norm(y)
        if all(abs(abs(np.vdot(y, o)) - 1) < 1e-8 for o in outs): return True
    return False

B4a = np.stack([U[:, 0], Vc[:, 0], Wc[:, 0]], 1); B4b = np.stack([U[:, 1], Vc[:, 1], Wc[:, 1]], 1)
agree = disagree = npass = 0; maxdiff = 0
# paths: mix of random paths and the diagonal ones (where exact leaves are common)
paths = []
diag4 = [i for i, d in enumerate(D4) if d[1]]; diag3 = [i for i, d in enumerate(D3) if d[1]]; diag2 = [i for i, d in enumerate(D2) if d[1]]
for _ in range(int(sys.argv[1]) if len(sys.argv) > 1 else 400):
    if rng.random() < 0.6:
        paths.append((rng.choice(diag4), rng.integers(3), rng.choice(diag3), rng.integers(3), rng.choice(diag2), rng.integers(3)))
    else:
        paths.append((rng.integers(len(D4)), rng.integers(3), rng.integers(len(D3)), rng.integers(3), rng.integers(len(D2)), rng.integers(3)))
for (d1, j1, d2, j2, d3, j3) in paths:
    A = np.eye(81)
    fac = 1
    Ba, Bb = B4a, B4b
    for (DD, d, j) in ((D4, d1, j1), (D3, d2, j2), (D2, d3, j3)):
        _, diag, maps = DD[d]
        A = cplx(maps[j]) @ A
        Ba, Bb = apply_map(maps[j], Ba, Bb)
        fac *= (3 if diag else 1)
    nd = sum(0 if DD[d][1] else 1 for DD, d in ((D4, d1), (D3, d2), (D2, d3)))
    K = (A / np.sqrt(3)**nd) @ Venc.conj().T
    sc = leaf_scores(Ba, Bb)
    test = sc > 0
    phys = phys_exact(K)
    agree += (test == phys); disagree += (test != phys); npass += test
    if test:
        haar = np.trace(K @ Psym @ K.conj().T).real/28
        pred = sc*fac/(27*28*20*30)
        maxdiff = max(maxdiff, abs(haar - pred))
print(f"(a) paths {len(paths)}: leaf-test vs physical exactness agree {agree}, disagree {disagree}, exact leaves {npass}")
print("(b) max |Haar(K) - score*levelfactor/(27*28*20*30)| over exact leaves:", maxdiff)
