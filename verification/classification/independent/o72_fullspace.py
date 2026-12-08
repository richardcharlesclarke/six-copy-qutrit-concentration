"""Pure-Python full-space (729-dim) check of the O72- optimal protocol amplitude formula
r_eta = V1(G_eta psi) + w^2 W1(G_eta psi), for all eight sectors and the three tree
leaves, and of the sector rotations. Also evaluates the eight-sector success
probability on a few inputs."""
import cmath, random, sys
w = cmath.exp(2j * cmath.pi / 3)
s3 = 3 ** 0.5
def digits(v, n): return [v // 3 ** i % 3 for i in range(n)]
def undig(d): return sum(x * 3 ** i for i, x in enumerate(d))
F = [[w ** (x * y) / s3 for x in range(3)] for y in range(3)]
D = [[(w ** (x * x) if x == y else 0) for x in range(3)] for y in range(3)]
J = [[1 if y == (-x) % 3 else 0 for x in range(3)] for y in range(3)]
def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def mpow(A, e):
    R = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
    for _ in range(e): R = mm(R, A)
    return R
def mv(A, x): return [sum(A[i][k] * x[k] for k in range(3)) for i in range(3)]
def sectors():
    out = []
    for p in range(3):
        for q in range(3):
            if (p, q) == (0, 0): continue
            if q == 0: C, k = mpow(D, 0), p
            else:
                e = (-p * pow(q, -1, 3)) % 3
                C, k = mm(F, mpow(D, e)), (-q) % 3
            out.append(((p, q), C if k == 1 else mm(J, C)))
    return out
def power6(f):
    return [f[x[0]] * f[x[1]] * f[x[2]] * f[x[3]] * f[x[4]] * f[x[5]] for x in (digits(i, 6) for i in range(729))]
def apply_local(G, Phi):
    Phi = Phi[:]
    for site in range(6):
        new = [0j] * 729
        for i in range(729):
            if Phi[i] == 0: continue
            d = digits(i, 6)
            for y in range(3):
                g = G[y][d[site]]
                if g != 0:
                    d2 = d[:]; d2[site] = y; new[undig(d2)] += g * Phi[i]
        Phi = new
    return Phi
def proj(Phi, p, q):
    out = [0j] * 729
    for i in range(729):
        d = digits(i, 6)
        if sum(d) % 3 != q: continue
        acc = 0
        for t in range(3):
            acc += w ** (-p * t) * Phi[undig([(x - t) % 3 for x in d])]
        out[i] = acc / 3
    return out
def dec1(Phi):
    out = []
    for pt in range(81):
        a, b, c, dd = digits(pt, 4)
        wd = [0, a, b, c, dd, (-a - b - c - dd) % 3]
        out.append(sum(w ** t * Phi[undig([(x + t) % 3 for x in wd])] for t in range(3)) / s3)
    return out
def decode_step(col, n, shift, clock, o):
    r = digits(shift, n); s = digits(clock, n)
    lead = r if shift else s
    p = next(i for i, x in enumerate(lead) if x)
    sdot = lambda x: sum(a * b for a, b in zip(s, x)) % 3
    child = []
    for ch in range(3 ** (n - 1)):
        cd = digits(ch, n - 1)
        if shift == 0:
            x = next(cd[:p] + [val] + cd[p:] for val in range(3) if sdot(cd[:p] + [val] + cd[p:]) == o)
            child.append(col[undig(x)])
        else:
            base = cd[:p] + [0] + cd[p:]
            zb = sdot(base); zs = sdot(r); acc = 0
            for t in range(3):
                x = [(base[i] + t * r[i]) % 3 for i in range(n)]
                acc += w ** (t * (o - zb) - (t * (t - 1) // 2) * zs) * col[undig(x)]
            child.append(acc / s3)
    return child
def leafmap(col, path):
    for lvl, n in enumerate((4, 3, 2)):
        col = decode_step(col, n, *path[3 * lvl:3 * lvl + 3])
    return col
def V1(f): return sum(w ** t * f[(t + 1) % 3] ** 3 * f[(t - 1) % 3] ** 3 for t in range(3))
def W1(f): return f[0] * f[1] * f[2] * sum(w ** t * f[t] ** 3 for t in range(3))
leaves = [list(map(int, l.split()[1:10])) for l in open(sys.argv[1]) if l.startswith("LEAF")]
random.seed(5)
psis = [[complex(random.gauss(0, 1), random.gauss(0, 1)) for _ in range(3)] for _ in range(3)]
psis = [[x / sum(abs(y) ** 2 for y in f) ** 0.5 for x in f] for f in psis]
worst_rot = 0; worst_ratio = 0; ptot = [0.0] * len(psis)
for (pq, G) in sectors():
    consts = {}
    for ip, f in enumerate(psis):
        Phi = power6(f)
        A = dec1(apply_local(G, proj(Phi, *pq)))
        B = dec1(apply_local(G, Phi))
        worst_rot = max(worst_rot, max(abs(a - b) for a, b in zip(A, B)))
        # norm check: ||P_eta psi^6|| == ||decoded||
        n1 = sum(abs(x) ** 2 for x in proj(Phi, *pq)); n2 = sum(abs(x) ** 2 for x in A)
        worst_rot = max(worst_rot, abs(n1 - n2))
        r = V1(mv(G, f)) + w ** 2 * W1(mv(G, f))
        for li, path in enumerate(leaves):
            out = leafmap(A, path)
            ptot[ip] += sum(abs(x) ** 2 for x in out)
            c = [x / r for x in out]
            if li in consts:
                worst_ratio = max(worst_ratio, max(abs(a - b) for a, b in zip(c, consts[li])))
            else:
                consts[li] = c
print(f"sector rotation / norm check max deviation {worst_rot:.2e}")
print(f"max variation of leaf amplitude / r_eta across inputs {worst_ratio:.2e}")
print("success probabilities on 3 random inputs:", [round(p, 6) for p in ptot])
