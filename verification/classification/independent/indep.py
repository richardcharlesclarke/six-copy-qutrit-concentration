"""Independent referee checks (pure Python, exact Q(w) arithmetic where it matters).

1. Single-qutrit Clifford group mod phase: size, orbit sizes and stabilizer orders
   of the paper's six representatives; disjointness; mapping to the code's reps.
2. Root columns u, v, w' recomputed from Eq. (2.2) via the 28 symmetric monomials.
3. Leaf spot checks: for logged example paths and all tree leaves, recompute the
   decode by Eq. (3.4), check D D^dag = 3^nu I, compute the images of all 28
   Sym^6 monomial vectors (exactness on the whole symmetric sector), ratio class,
   Clifford orbit of the ray, and T_1.
"""
import itertools
import re
import sys
from fractions import Fraction as Fr

LOGS = sys.argv[1]

# ---------------- Q(w) arithmetic: (a, b) = a + b w, w^2 = -1 - w ----------------
def add(x, y): return (x[0] + y[0], x[1] + y[1])
def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def mul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1])
def conj(x): return (x[0] - x[1], -x[1])
def norm(x): return x[0] * x[0] - x[0] * x[1] + x[1] * x[1]
def inv(x):
    n = norm(x); c = conj(x); return (Fr(c[0], n), Fr(c[1], n))
def isz(x): return x[0] == 0 and x[1] == 0
ZERO, ONE = (0, 0), (1, 0)
W = [(1, 0), (0, 1), (-1, -1)]
def wp(e): return W[e % 3]

def normalize(t):
    """projective normal form: divide by first nonzero entry (exact Fractions)."""
    for x in t:
        if not isz(x):
            iv = inv(x)
            return tuple((Fr(mul(y, iv)[0]), Fr(mul(y, iv)[1])) for y in t)
    raise ValueError("zero")

# ---------------- 1. Clifford group ----------------
def matmul(A, B):
    return tuple(tuple(
        (lambda s: s)(sum_(mul(A[i][k], B[k][j]) for k in range(3))) for j in range(3)) for i in range(3))
def sum_(it):
    s = (0, 0)
    for x in it: s = add(s, x)
    return s
def mnorm(A):
    flat = [x for r in A for x in r]
    for x in flat:
        if not isz(x):
            iv = inv(x)
            return tuple(tuple(tuple(Fr(c) for c in mul(y, iv)) for y in r) for r in A)
Fm = tuple(tuple(wp(x * y) for x in range(3)) for y in range(3))
Sm = tuple(tuple(wp((x * (x - 1) // 2) % 3) if x == y else ZERO for x in range(3)) for y in range(3))  # diag(1,1,w)
Xm = tuple(tuple(ONE if y == (x + 1) % 3 else ZERO for x in range(3)) for y in range(3))
gens = [mnorm(Fm), mnorm(Sm), mnorm(Xm)]
I3 = mnorm(tuple(tuple(ONE if i == j else ZERO for j in range(3)) for i in range(3)))
group = {I3}
frontier = [I3]
while frontier:
    nxt = []
    for g in frontier:
        for h in gens:
            p = mnorm(matmul(h, g))
            if p not in group:
                group.add(p); nxt.append(p)
    frontier = nxt
group = list(group)
print("Clifford group mod phase:", len(group))
assert len(group) == 216

def apply(M, t):
    return tuple(sum_(mul(M[i][k], t[k]) for k in range(3)) for i in range(3))
def orbit(t):
    return {normalize(apply(g, t)) for g in group}
def stab_order(t):
    n0 = normalize(t); return sum(1 for g in group if normalize(apply(g, t)) == n0)

s3i = (1, 2)  # 1 + 2w = i sqrt3
reps = {
    "Norrell": (ZERO, ONE, ONE),
    "Strange": (ZERO, ONE, (-1, 0)),
    "O108a": ((2, 0), ONE, ONE),
    "O108b": (ONE, ONE, (-1, 0)),
    "O72-": (ZERO, s3i, ONE),            # i*(sqrt3, -i) = (i sqrt3, 1)
    "O72+": (ZERO, (-1, -2), ONE),       # conj: (-i sqrt3, 1)
    "stab": (ONE, ZERO, ZERO),
}
orbits = {k: orbit(t) for k, t in reps.items()}
for k, o in orbits.items():
    print(f"orbit {k}: size {len(o)}, stabilizer order {stab_order(reps[k])}")
names = list(orbits)
for a, b in itertools.combinations(names, 2):
    assert not (orbits[a] & orbits[b]), (a, b)
print("orbits pairwise disjoint; nonstabilizer total", sum(len(orbits[k]) for k in names if k != "stab"))
code_reps = {"O72a": (ZERO, (2, 1), (-3, -3)), "O72b": (ZERO, (0, 3), (1, -1)), "O108a(4w2,1,w)": ((-4, -4), ONE, (0, 1))}
for k, t in code_reps.items():
    print("code rep", k, "lies in", [n for n in names if normalize(t) in orbits[n]])
ray2orb = {}
for n, o in orbits.items():
    for r in o: ray2orb[r] = n
# all stabilizer states: 12
assert len(orbits["stab"]) == 12

# ---------------- 2. root columns ----------------
def digits(v, n): return [v // 3 ** i % 3 for i in range(n)]
def undigits(d): return sum(x * 3 ** i for i, x in enumerate(d))
comps = [(a, b, 6 - a - b) for a in range(7) for b in range(7 - a)]
assert len(comps) == 28
# Dec(f^{(x)6})(w) = sum_t w^{t} prod_m f_{t + w_m}, w=(0,a,b,c,d,-a-b-c-d); coefficient of monomial f^m
symvecs = []
for m in comps:
    vec = []
    for pt in range(81):
        a, b, c, d = digits(pt, 4)
        word = [0, a, b, c, d, (-a - b - c - d) % 3]
        s = ZERO
        for t in range(3):
            cnt = [0, 0, 0]
            for x in word: cnt[(x + t) % 3] += 1
            if tuple(cnt) == m: s = add(s, wp(t))
        vec.append(s)
    symvecs.append(vec)
# modes from the paper's definition
u = [ONE if pt == 0 else ZERO for pt in range(81)]
v = []; wv = []
for pt in range(81):
    a, b, c, d = digits(pt, 4)
    word = [0, a, b, c, d, (-a - b - c - d) % 3]
    cnt = [word.count(l) for l in range(3)]
    vv = ZERO; ww = ZERO
    if sorted(cnt) == [0, 3, 3]:
        mlab = cnt.index(0); vv = wp(-mlab)
    if sorted(cnt) == [1, 1, 4]:
        mlab = cnt.index(4); ww = wp(-mlab)
    v.append(vv); wv.append(ww)

def rank(rows):
    rows = [[(Fr(x[0]), Fr(x[1])) for x in r] for r in rows]
    rk = 0; ncol = len(rows[0]) if rows else 0
    for col in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if not isz(rows[i][col])), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        iv = inv(rows[rk][col])
        rows[rk] = [mul(x, iv) for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and not isz(rows[i][col]):
                f = rows[i][col]
                rows[i] = [sub(x, mul(f, y)) for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk
print("rank of decoded Sym^6 images:", rank(symvecs), "; with u,v,w' added:", rank(symvecs + [u, v, wv]),
      "; norms of v,w':", sum(norm(x) for x in v), sum(norm(x) for x in wv))

# ---------------- 3. leaf decode ----------------
def first_nonzero(dg):
    for i, x in enumerate(dg):
        if x: return i
def decode_step(cols, n, shift, clock, o):
    """cols: list over 3^n points of list of K entries. returns child cols over 3^(n-1)."""
    r = digits(shift, n); s = digits(clock, n)
    lead = r if shift else s
    p = first_nonzero(lead); assert lead[p] == 1
    sdot = lambda x: sum(a * b for a, b in zip(s, x)) % 3
    child = []
    for ch in range(3 ** (n - 1)):
        cd = digits(ch, n - 1)
        base = cd[:p] + [0] + cd[p:]
        if shift == 0:
            # rows with s.x = o; child = x with pivot erased; the pivot coordinate is determined
            # find the unique value at pivot
            for val in range(3):
                x = cd[:p] + [val] + cd[p:]
                if sdot(x) == o: break
            child.append(cols[undigits(x)])
        else:
            zb = sdot(base); zs = sdot(r)
            acc = [ZERO] * len(cols[0])
            for t in range(3):
                x = [(base[i] + t * r[i]) % 3 for i in range(n)]
                ph = t * (o - zb) - (t * (t - 1) // 2) * zs
                acc = [add(a_, mul(wp(ph), y)) for a_, y in zip(acc, cols[undigits(x)])]
            child.append(acc)
    return child

def leaf(path):
    """returns leaf columns for u,v,w' and all 28 sym vectors, and nu."""
    cols = [[u[pt], v[pt], wv[pt]] + [sv[pt] for sv in symvecs] for pt in range(81)]
    # also track D itself: columns = identity basis (81 extra) for D D^dag check
    cols = [c + [ONE if q == pt else ZERO for q in range(81)] for pt, c in enumerate(cols)]
    nu = 0
    for lvl, n in enumerate((4, 3, 2)):
        sh, cl, o = path[3 * lvl: 3 * lvl + 3]
        if sh: nu += 1
        cols = decode_step(cols, n, sh, cl, o)
    return cols, nu

def ratio_class(vl, wl):
    vz = all(isz(x) for x in vl); wz = all(isz(x) for x in wl)
    if vz and wz: return None
    if wz: return "(1:0)"
    if vz: return "(0:1)"
    i = next(i for i, x in enumerate(vl) if not isz(x))
    r = mul(wl[i], inv(vl[i]))
    r = (Fr(r[0]), Fr(r[1]))
    tbl = {(1, 0): "1", (0, 1): "w", (-1, -1): "w^2", (-2, 0): "-2", (0, -2): "-2w", (2, 2): "-2w^2",
           (Fr(-1, 2), 0): "-1/2", (0, Fr(-1, 2)): "-w/2", (Fr(1, 2), Fr(1, 2)): "-w^2/2"}
    return tbl.get(r, str(r))

def check_leaf(path, verbose=False):
    cols, nu = leaf(path)
    ul = [c[0] for c in cols]; vl = [c[1] for c in cols]; wl = [c[2] for c in cols]
    syms = [[c[3 + k] for c in cols] for k in range(28)]
    D = [[c[31 + q] for q in range(81)] for c in cols]  # 3 x 81, rows = child points
    # D D^dag = 3^nu I
    for i in range(3):
        for j in range(3):
            s = sum_(mul(D[i][q], conj(D[j][q])) for q in range(81))
            assert s == ((3 ** nu if i == j else 0), 0), ("DDdag", path)
    compat = all(isz(x) for x in ul) and not all(isz(x) for x in vl + wl)
    if compat:
        for i in range(3):
            for j in range(i + 1, 3):
                if not isz(sub(mul(vl[i], wl[j]), mul(vl[j], wl[i]))): compat = False
    # exactness on full symmetric sector: rank of the 28 images
    rk = rank([s for s in syms if not all(isz(x) for x in s)]) if any(not all(isz(x) for x in s) for s in syms) else 0
    t = None; orb = None
    if compat:
        t = vl if not all(isz(x) for x in vl) else wl
        orb = ray2orb.get(normalize(tuple(t)), "UNKNOWN")
        # each sym image must be parallel to t
        for s in syms:
            for i in range(3):
                for j in range(i + 1, 3):
                    assert isz(sub(mul(s[i], t[j]), mul(s[j], t[i]))), "sym image not on ray"
    T1 = 3 * sum(norm(x) for x in vl) + 2 * sum(norm(x) for x in wl)
    return dict(compat=compat, rank=rk, orbit=orb, ratio=ratio_class(vl, wl) if compat else None, nu=nu, T1=T1)

# logged example paths
print("\n== example paths from exact_targets_enumerate.log")
nm = {"Norrell": "Norrell", "Strange": "Strange", "O72a": "O72-", "O72b": "O72+", "O108a": "O108a", "O108b": "O108b", "stabilizer": "stab"}
rmap = {"(0:1) w' only": "(0:1)", "(1:0) v only": "(1:0)", "b/a=1": "1", "b/a=w": "w", "b/a=w^2": "w^2", "b/a=-2": "-2",
        "b/a=-2w": "-2w", "b/a=-2w^2": "-2w^2", "b/a=-1/2": "-1/2", "b/a=-w/2": "-w/2", "b/a=-w^2/2": "-w^2/2"}
bad = 0; n = 0
for line in open(LOGS + "/exact_targets_enumerate.log"):
    if not line.startswith("CLASS"): continue
    orbit_s, ratio_s, cnt, path_s = [x.strip() for x in line.split("|")]
    on = orbit_s.split()[1]
    path = list(map(int, path_s.split()[1:]))
    r = check_leaf(path)
    ok = r["compat"] and r["orbit"] == nm[on] and r["ratio"] == rmap[ratio_s] and r["rank"] == 1
    n += 1; bad += not ok
    print(("OK " if ok else "BAD"), on, ratio_s, "->", r)
print(f"{n} example paths, {bad} bad")

print("\n== optimal trees")
for k in range(6):
    txt = open(f"{LOGS}/tree_orbit{k}.txt").read()
    tot = 0; classes = set(); orbs = set(); cnt = 0
    for line in txt.splitlines():
        if not line.startswith("LEAF"): continue
        path = list(map(int, line.split()[1:10]))
        r = check_leaf(path)
        assert r["compat"] and r["rank"] == 1, (k, path, r)
        tot += 3 ** (3 - r["nu"]) * r["T1"]
        classes.add(r["ratio"]); orbs.add(r["orbit"]); cnt += 1
    print(f"tree {k}: {cnt} leaves, orbits {orbs}, classes {sorted(classes)}, root score {tot}, Haar 8*{tot}/45360 = {Fr(8 * tot, 45360)}")
