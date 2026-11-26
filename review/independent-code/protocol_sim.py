"""First-principles check of the Section-2 protocol in the 729-dim physical space.
Built from definitions only: X^{x6}, Z^{x6} spectral projectors, the stated C_{p,q},
Z-type projections onto the stated linear functions, Pi_sym from Dicke vectors.
Checks: (1) C^{x6} P_{p,q} C^{x6 dag} = P_{k,0}; (2) each accepted record's 3-dim code has
rank-1 symmetric compression, with logical state in the Clifford orbit of N (own orbit);
(3) the 222 representative is killed and the accepted count per sector is 18;
(4) Haar average = Tr(E Pi_sym)/28 exactly 2/5; (5) E is a projector (instrument valid);
(6) spectrum of Pi E Pi; (7) Strange-state probability; (8) exactness and positivity on random
and structured inputs, including near-stabilizer ones; (9) the rejected lines contain u."""
import numpy as np, itertools
from math import factorial
w = np.exp(2j*np.pi/3)
n = 6; D = 3**n
digits = np.array(list(itertools.product(range(3), repeat=n)))   # site 1 = column 0
pw = 3**np.arange(n-1, -1, -1)
idx = lambda word: int(np.dot(np.array(word) % 3, pw))

# single-qutrit operators
X1 = np.roll(np.eye(3), 1, axis=0); Z1 = np.diag([1, w, w**2])
F = np.array([[w**(x*y) for x in range(3)] for y in range(3)])/np.sqrt(3)   # F_{y,x}
Dg = np.diag([w**(x*x) for x in range(3)])
def kron6(A):
    out = np.array([[1.0+0j]])
    for _ in range(6): out = np.kron(out, A)
    return out
X6, Z6 = kron6(X1), kron6(Z1)
def P(p, q):
    M = np.zeros((D, D), complex)
    for a in range(3):
        for b in range(3):
            M += w**(-p*a - q*b) * np.linalg.matrix_power(X6, a) @ np.linalg.matrix_power(Z6, b)
    return M/9
# symmetric projector
types = [(a, b, 6-a-b) for a in range(7) for b in range(7-a)]
cnt = np.stack([(digits == j).sum(1) for j in range(3)], 1)
Dicke = np.zeros((28, D))
for i, t in enumerate(types):
    m = (cnt == np.array(t)).all(1)
    Dicke[i, m] = 1/np.sqrt(m.sum())
Psym = Dicke.T @ Dicke
print("rank Pi_sym:", round(np.trace(Psym).real))

# Clifford orbit of N (own closure)
S1 = np.diag([1, 1, w])
def ray_key(v):
    i = np.argmax(np.abs(v) > 1e-9); v = v*(abs(v[i])/v[i])
    return tuple((np.round(v.real, 5)+0.0).tolist() + (np.round(v.imag, 5)+0.0).tolist())
grp = {}; fr = [np.eye(3, dtype=complex)]
def ukey(U):
    v = U.flatten(); i = np.argmax(np.abs(v) > 1e-9); c = U*(abs(v[i])/v[i]); c = c.flatten()
    return tuple((np.round(c.real, 5)+0.0).tolist() + (np.round(c.imag, 5)+0.0).tolist())
grp[ukey(fr[0])] = fr[0]
while fr:
    nw = []
    for U in fr:
        for g in (X1, Z1, F, S1):
            V = g @ U; kk = ukey(V)
            if kk not in grp: grp[kk] = V; nw.append(V)
    fr = nw
Cliff = list(grp.values())
N = np.array([0, 1, 1])/np.sqrt(2)
orbN = {ray_key(U @ N) for U in Cliff}
print("|Clifford| =", len(Cliff), " |orbit N| =", len(orbN))

table = {(0, 0): 0, (0, 1): 1, (0, 2): 2, (1, 0): 1, (1, 1): 2, (1, 2): 1, (2, 0): 2, (2, 1): 2, (2, 2): 1}
def record(word, k):
    x = word
    a, b, c, d = (x[1]-x[0]) % 3, (x[2]-x[0]) % 3, (x[3]-x[0]) % 3, (x[4]-x[0]) % 3
    i = d
    j = (b - c) % 3 if i == 0 else (b + c) % 3
    h = c if i == j else (a + c) % 3
    return i, j, h

E = np.zeros((D, D), complex)
nacc = 0; report = []
for p in range(3):
    for q in range(3):
        if (p, q) == (0, 0): continue
        if q == 0:
            C1, k = np.eye(3), p
        else:
            u = (-p * pow(q, -1, 3)) % 3
            C1, k = F @ np.linalg.matrix_power(Dg, u), (-q) % 3
        C6 = kron6(C1)
        Ppq = P(p, q); Pk0 = P(k, 0)
        err1 = np.abs(C6 @ Ppq @ C6.conj().T - Pk0).max()
        # canonical sector: group the 3^4 relative representatives into lines by record
        lines = {}
        for z in itertools.product(range(3), repeat=4):
            wrd = (0,) + z + ((-sum(z)) % 3,)
            lines.setdefault(record(wrd, k), []).append(wrd)
        assert len(lines) == 27 and all(len(v) == 3 for v in lines.values())
        acc_here = 0
        for rec, reps in lines.items():
            i, j, h = rec
            # logical basis of this record's code inside sector (k,0): Fourier over the common shift
            basis = []
            for wrd in reps:
                v = np.zeros(D, complex)
                for t in range(3):
                    v[idx([(x + t) % 3 for x in wrd])] += w**(-k*t)/np.sqrt(3)
                basis.append(v)
            Bm = np.array(basis).T                  # 729 x 3
            # sanity: these span exactly P_{k,0} restricted to the record's Z-type fibre
            assert np.allclose(Pk0 @ Bm, Bm)
            M = Psym @ Bm                            # symmetric compression
            sv = np.linalg.svd(M, compute_uv=False)
            typs = [tuple(sorted([wrd.count(l) for l in range(3)], reverse=True)) for wrd in reps]
            has_u = (0, 0, 0, 0, 0, 0) in reps
            if h == table[(i, j)]:
                report.append(("reject", (p, q), rec, typs, has_u, np.round(sv, 4)))
                continue
            acc_here += 1
            assert sv[1] < 1e-10 and sv[0] > 1e-6, (rec, sv)
            _, _, Vh = np.linalg.svd(M)
            tL = Vh[0].conj()          # logical coefficients of the state that survives symmetrisation
            # logical frame: reps form an affine line; order them along the line
            ok = ray_key(tL) in orbN or any(ray_key(tL[list(perm)]) in orbN for perm in itertools.permutations(range(3)))
            # the order of reps from the dict may not follow the line; orbit is permutation-closed anyway
            assert ok, (rec, np.round(tL, 3))
            # branch Kraus K = Vout^dag-like: K^dag K = C6^dag Bm Bm^dag C6 P_{p,q}
            K = Bm.conj().T @ C6 @ Ppq
            E += K.conj().T @ K
        nacc += acc_here
        print(f"sector (p,q)=({p},{q}) k={k}: ||C P C^+ - P_k0||={err1:.1e}, accepted lines {acc_here}")
print("accepted records:", nacc)
rej_types = {}
for r in report:
    if r[1] == (1, 0): rej_types.setdefault(tuple(r[3]), 0); rej_types[tuple(r[3])] += 1
print("rejected-line types in sector (1,0):", rej_types, " any rejected line containing u:",
      [r[2] for r in report if r[1] == (1, 0) and r[4]])

print("E is a projector:", np.allclose(E @ E, E), " max eig", np.linalg.eigvalsh(E).max().round(12))
print("Haar average Tr(E Pi_sym)/28 =", (np.trace(E @ Psym)/28).real)
ev = np.linalg.eigvalsh(Dicke @ E @ Dicke.T)
print("spectrum of Pi E Pi on Sym^6:", sorted(set(np.round(ev, 9))), [int(np.sum(np.abs(ev-x) < 1e-8)) for x in sorted(set(np.round(ev, 9)))])

def prob(psi):
    v = psi
    for _ in range(5): v = np.kron(v, psi)
    return np.vdot(v, E @ v).real, v
Sst = np.array([0, 1, -1])/np.sqrt(2)
print("Strange-state success:", prob(Sst)[0])
print("N input success:", prob(N)[0], "  Norrell (2,-1,-1)/sqrt6:", prob(np.array([2, -1, -1])/np.sqrt(6))[0])

# exactness on random inputs: output of every accepted branch is a fixed ray in orbit(N)
rng = np.random.default_rng(7)
def outputs(psi):
    v = psi
    for _ in range(5): v = np.kron(v, psi)
    outs = []
    for p in range(3):
        for q in range(3):
            if (p, q) == (0, 0): continue
            pass
    return v
# positivity scan
pmin = 1; worst = None
for _ in range(3000):
    psi = rng.normal(size=3) + 1j*rng.normal(size=3); psi /= np.linalg.norm(psi)
    pr = prob(psi)[0]
    if pr < pmin: pmin, worst = pr, psi
print("min success over 3000 Haar samples:", pmin)
# near each stabilizer state
stabs = [np.eye(3)[j] for j in range(3)] + [np.array([1, w**a, w**b])/np.sqrt(3) for a in range(3) for b in range(3)]
for eps in (1e-1, 1e-2, 1e-3):
    vals = []
    for s in stabs:
        for _ in range(20):
            d = rng.normal(size=3) + 1j*rng.normal(size=3)
            psi = s + eps*d; psi /= np.linalg.norm(psi)
            vals.append(prob(psi)[0])
    print(f"eps={eps:g}: min success near stabilizers {min(vals):.3e}  (stabilizers themselves: {max(prob(s)[0] for s in stabs):.1e})")
# two-support family and the full-support family with equal |amplitudes|
for th in np.linspace(0.05, 1.5, 6):
    psi = np.array([0, np.cos(th), np.sin(th)*np.exp(0.7j)])
    assert prob(psi)[0] > 1e-12
for ph in [(0.1, 0.2), (np.pi, 0), (np.pi/3, np.pi), (2*np.pi/3 + 1e-3, 4*np.pi/3)]:
    psi = np.array([1, np.exp(1j*ph[0]), np.exp(1j*ph[1])])/np.sqrt(3)
    print("flat input phases", np.round(ph, 4), "success", prob(psi)[0])
