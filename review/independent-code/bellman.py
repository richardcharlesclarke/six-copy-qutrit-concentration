"""Fresh exact re-implementation of the sector-(1,0) adaptive Pauli-tree bound.
Written independently of the packet code. Conventions deliberately differ:
  * relative coordinates pivot on the LAST physical site (y_i = x_i - x_6),
  * logical Paulis are Z^s X^r (not X^r Z^s), eigenvectors derived from scratch,
  * pivots are the LAST nonzero coordinate, projective reps have first nonzero of (r,s) = 1,
  * symmetric-sector columns are generated from all 28 monomials of psi^{x6}, not from a type formula,
  * the target orbit comes from closing {X,Z,F,S} (basics.py), converted to exact Z[w] rays.
Arithmetic: Z[w] numbers as pairs (a,b) = a + b w, stored in float64 (all values are small
integers, so BLAS products are exact)."""
import numpy as np, itertools, sys, time
from math import factorial
from fractions import Fraction
k = 1  # canonical sector X^{x6} = w^k, Z^{x6} = 1

# ---------- Z[w] helpers ----------
def zmul(a, b, c, d):          # (a+bw)(c+dw), w^2 = -1-w
    return a*c - b*d, a*d + b*c - b*d
def znorm(a, b):
    return a*a - a*b + b*b
def wpow(e):                   # w^e as (a,b)
    return [(1, 0), (0, 1), (-1, -1)][e % 3]

# ---------- columns of the symmetric sector, from first principles ----------
def words_and_columns():
    zs = list(itertools.product(range(3), repeat=4))
    cols = {}
    for mu in [(a, b, 6-a-b) for a in range(7) for b in range(7-a)]:
        col = np.zeros((81, 2))
        for zi, z in enumerate(zs):
            y5 = (-sum(z)) % 3
            w = list(z) + [y5, 0]
            for t in range(3):
                word = [(x + t) % 3 for x in w]
                typ = tuple(word.count(j) for j in range(3))
                if typ == mu:
                    # <z_L| psi^{x6}> = 3^{-1/2} sum_t conj(w^{-kt}) prod psi_{word}: coefficient w^{kt}
                    a, b = wpow(k*t)
                    col[zi] += (a, b)
        if np.any(col):
            cols[mu] = col
    return zs, cols
zs, cols = words_and_columns()
# group monomial columns into proportionality classes
def as_complex(col):
    w = np.exp(2j*np.pi/3); return col[:, 0] + w*col[:, 1]
mats = {mu: as_complex(c) for mu, c in cols.items()}
M = np.array(list(mats.values())).T
print("nonzero monomial columns:", len(mats), " rank of their span:", np.linalg.matrix_rank(M, tol=1e-9))
classes = {}
for mu, c in mats.items():
    typ = tuple(sorted(mu, reverse=True))
    classes.setdefault(typ, []).append(c)
for typ, cs in classes.items():
    r = np.linalg.matrix_rank(np.array(cs).T, tol=1e-9)
    print(" type", typ, "#monomials", len(cs), "rank", r, "norm^2", round(np.linalg.norm(cs[0])**2, 6))
U = cols[(6, 0, 0)]; Vc = cols[(3, 3, 0)]; Wc = cols[(4, 1, 1)]
nv, nw = int(round((znorm(Vc[:, 0], Vc[:, 1])).sum())), int(round((znorm(Wc[:, 0], Wc[:, 1])).sum()))
print("u support:", np.nonzero(np.any(U, 1))[0], " |v|^2 =", nv, " |w|^2 =", nw)
# Haar weight per squared coefficient: (1/28)*(1/nv) and (1/28)*(1/nw)

# ---------- logical Pauli decode maps ----------
def decode_maps(n):
    """For each projective direction (r,s) on n qutrits: list of 3 maps (A0,A1,A2) with
    child = sum_e A_e * w^e @ parent, shape 3^{n-1} x 3^n; plus diag flag."""
    pts = list(itertools.product(range(3), repeat=n)); idx = {p: i for i, p in enumerate(pts)}
    out = []
    for rs in itertools.product(range(3), repeat=2*n):
        rs = np.array(rs)
        nz = np.nonzero(rs)[0]
        if len(nz) == 0 or rs[nz[0]] != 1: continue
        r, s = rs[:n], rs[n:]
        diag = not r.any()
        maps = []
        for j in range(3):
            A = np.zeros((3, 3**(n-1), 3**n))
            if diag:
                piv = np.nonzero(s)[0][-1]
                for p in pts:
                    if (np.dot(s, p) - j) % 3 == 0:
                        child = tuple(p[:piv]) + tuple(p[piv+1:])
                        A[0, idx_child(child, n), idx[p]] = 1
            else:
                piv = np.nonzero(r)[0][-1]
                sr = int(np.dot(s, r)) % 3
                for b in pts:
                    if b[piv] != 0: continue
                    sb = int(np.dot(s, b)) % 3
                    child = tuple(b[:piv]) + tuple(b[piv+1:])
                    for t in range(3):
                        x = tuple((np.array(b) + t*r) % 3)
                        # eigvec of Z^s X^r, eigenvalue w^j: c_t = w^{t(sb-j) + sr*t(t+1)/2}; bra = conj
                        e = (-(t*(sb - j) + sr*(t*(t+1)//2))) % 3
                        A[e, idx_child(child, n), idx[x]] += 1
            maps.append(A)
        out.append((tuple(rs), diag, maps))
    assert len(out) == (3**(2*n) - 1)//2
    return out
def idx_child(child, n):
    i = 0
    for c in child: i = 3*i + c
    return i

def apply_map(A, Ba, Bb):
    # A: (3, m, N); B: (..., N, c) -> (..., m, c)
    A0, A1, A2 = A
    ra = A0 @ Ba - A1 @ Bb + A2 @ (Bb - Ba)
    rb = A0 @ Bb + A1 @ (Ba - Bb) - A2 @ Ba
    return ra, rb

# ---------- target orbit as exact Z[w] rays ----------
ns_b = {}
exec(open('basics.py').read().split("# stabilizer states")[0].replace('print(', '(lambda *a, **kw: None)('), ns_b)
C = ns_b['C']; T = ns_b['T']; ray_key = ns_b['ray_key']
rays = []
for key_, _ in [(ray_key(U_@T), None) for U_ in C]:
    pass
orbit_vecs = {}
for U_ in C:
    v = U_ @ T
    orbit_vecs[ray_key(v)] = v
def to_zw(z):
    a = z.real + z.imag/np.sqrt(3); b = 2*z.imag/np.sqrt(3)
    return round(a), round(b), abs(a-round(a)) + abs(b-round(b))
for v in orbit_vecs.values():
    nzv = v[np.abs(v) > 1e-9]
    v = v / nzv[np.argmin(np.abs(nzv))]
    ent = [to_zw(z) for z in v]
    assert max(e[2] for e in ent) < 1e-6
    rays.append([(e[0], e[1]) for e in ent])
rays = np.array(rays, float)       # (36, 3, 2)
print("orbit rays:", len(rays), " entry magnitudes:", sorted({round(abs(complex(a, b*np.sqrt(3)/2*2/np.sqrt(3))), 3) for r in rays for a, b in r}))

def leaf_scores(La, Lb):
    """La, Lb: (..., 3 rows, 3 cols [u, v, w]). Returns integer score 3|v|^2*... scaled:
    score = nw*|v|^2 + nv*|w|^2  (proportional to Haar weight |v|^2/nv + |w|^2/nw) if exact, else 0."""
    ua, ub = La[..., 0], Lb[..., 0]
    uzero = np.all((ua == 0) & (ub == 0), axis=-1)
    va, vb, wa, wb = La[..., 1], Lb[..., 1], La[..., 2], Lb[..., 2]
    # rank <= 1 of [v w]
    ok = uzero.copy()
    for i, j in ((0, 1), (0, 2), (1, 2)):
        m1 = zmul(va[..., i], vb[..., i], wa[..., j], wb[..., j])
        m2 = zmul(va[..., j], vb[..., j], wa[..., i], wb[..., i])
        ok &= (m1[0] == m2[0]) & (m1[1] == m2[1])
    vnz = np.any((va != 0) | (vb != 0), axis=-1)
    xa = np.where(vnz[..., None], va, wa); xb = np.where(vnz[..., None], vb, wb)
    inorb = np.zeros(ok.shape, bool)
    for y in rays:
        good = np.ones(ok.shape, bool)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            m1 = zmul(xa[..., i], xb[..., i], y[j, 0], y[j, 1])
            m2 = zmul(xa[..., j], xb[..., j], y[i, 0], y[i, 1])
            good &= (m1[0] == m2[0]) & (m1[1] == m2[1])
        inorb |= good
    xnz = np.any((xa != 0) | (xb != 0), axis=-1)
    ok &= inorb & xnz
    sc = nw*znorm(va, vb).sum(-1) + nv*znorm(wa, wb).sum(-1)
    return np.where(ok, sc, 0)

t0 = time.time()
D4, D3, D2 = decode_maps(4), decode_maps(3), decode_maps(2)
print("directions:", len(D4), len(D3), len(D2), " build %.1fs" % (time.time()-t0))
# stack level-2 and level-3 maps
A2 = np.stack([np.stack(m) for (_, _, m) in D2])     # (40, 3 outcomes, 3 e, 3, 9)
f2 = np.array([3 if d else 1 for (_, d, _) in D2])
A3 = np.stack([np.stack(m) for (_, _, m) in D3])     # (364, 3, 3, 9, 27)
f3 = np.array([3 if d else 1 for (_, d, _) in D3])
f4 = np.array([3 if d else 1 for (_, d, _) in D4])

B4a = np.stack([U[:, 0], Vc[:, 0], Wc[:, 0]], 1); B4b = np.stack([U[:, 1], Vc[:, 1], Wc[:, 1]], 1)

def T2_batch(B2a, B2b):
    # B2: (N, 9, 3) -> best level-2 score per node, (N,)
    # leaves: for each d (40), j (3): (N, 3, 3)
    A = A2.transpose(0, 1, 2, 3, 4)  # (40,3,3e,3,9)
    tot = np.zeros((B2a.shape[0], 40))
    for d in range(40):
        s = 0
        for j in range(3):
            La, Lb = apply_map(A[d, j], B2a, B2b)
            s = s + leaf_scores(La, Lb)
        tot[:, d] = f2[d]*s
    return tot.max(1)

def T3(B3a, B3b):
    # B3: (27,3). children for all 364 directions x 3 outcomes
    ca, cb = apply_map(A3.reshape(364*3, 3, 9, 27).transpose(1, 0, 2, 3), B3a, B3b)  # (1092, 9, 3)
    sc = T2_batch(ca, cb).reshape(364, 3).sum(1) * f3
    return sc.max()

start = int(sys.argv[1]) if len(sys.argv) > 1 else 0
stop = int(sys.argv[2]) if len(sys.argv) > 2 else len(D4)
res = []
for di in range(start, stop):
    rs, diag, maps = D4[di]
    s = 0
    for j in range(3):
        B3a, B3b = apply_map(maps[j], B4a, B4b)
        s += T3(B3a, B3b)
    res.append((di, rs, diag, int(f4[di]*s)))
    if di % 50 == 0:
        print(di, rs, diag, f4[di]*s, "%.0fs" % (time.time()-t0), flush=True)
np.save(f"bellman_{start}_{stop}.npy", np.array([(r[0], r[2], r[3]) for r in res]))
from collections import Counter
h = Counter((r[3], r[2]) for r in res)
print("histogram (score, diagonal): count")
for key_ in sorted(h): print(key_, h[key_])
best = max(r[3] for r in res)
print("best integer score", best, " nv,nw =", nv, nw)
# true sector contribution = best / (27 * 28 * nv * nw)
print("sector contribution =", Fraction(best, 27*28*nv*nw), " x8 =", 8*Fraction(best, 27*28*nv*nw))
