"""Exact attempt: common zeros of the eight O72-optimal sector sextics.

r_eta(psi) = V_1(G_eta psi) + c W_1(G_eta psi), c = w^2 (tree logs/tree_orbit2.txt),
over Q(w) = Q(sqrt(-3)).  We compute a Groebner basis of I = <r_eta> and
test radical membership of quartics h vanishing on the 12 stabilizer rays:
if h^m in I for the quartics h_1..h_k and V(h_1..h_k) is exactly the 12
stabilizer points, then every common zero is a stabilizer, i.e. the Haar
optimal O72 protocol is universal.  Scalars (1/sqrt3) are dropped since each
r_eta is only needed up to a nonzero constant.
"""
import itertools
import sys
import time

import sympy as sp

s3 = sp.sqrt(-3)
w = (-1 + s3) / 2
x0, x1, x2 = sp.symbols("x0 x1 x2")
X = sp.Matrix([x0, x1, x2])
K = sp.QQ.algebraic_field(s3)


def mat(rows):
    return sp.Matrix(rows)


Fm = mat([[w ** (a * b) for a in range(3)] for b in range(3)])  # sqrt3 * F
Dm = sp.diag(*[w ** (a * a) for a in range(3)])
Pa = mat([[1, 0, 0], [0, 0, 1], [0, 1, 0]])


def G_list():
    out = []
    for p in range(3):
        for q in range(3):
            if (p, q) == (0, 0):
                continue
            if q == 0:
                C, k = sp.eye(3), p
            else:
                e = (-p * pow(q, -1, 3)) % 3
                C, k = Fm * Dm ** e, (-q) % 3
            out.append(C if k == 1 else Pa * C)
    return out


def V1(f): return sum(w ** t * f[(t + 1) % 3] ** 3 * f[(t - 1) % 3] ** 3 for t in range(3))
def W1(f): return f[0] * f[1] * f[2] * sum(w ** t * f[t] ** 3 for t in range(3))


def main():
    c = w ** 2 if len(sys.argv) < 2 else {"1": 1, "w": w, "w2": w ** 2}[sys.argv[1]]
    gens = []
    for G in G_list():
        f = list(G * X)
        gens.append(sp.Poly(sp.expand(V1(f) + c * W1(f)), x0, x1, x2, domain=K))
    t = time.time()
    GB = sp.groebner([g.as_expr() for g in gens], x0, x1, x2, order="grevlex", domain=K)
    print(f"Groebner basis: {len(GB.exprs)} elements, {time.time() - t:.1f}s", flush=True)
    # quartics through the 12 stabilizer points
    pts = [(1, 0, 0), (0, 1, 0), (0, 0, 1)] + [(1, w ** i, w ** j) for i in range(3) for j in range(3)]
    mons = [x0 ** a * x1 ** b * x2 ** (4 - a - b) for a in range(5) for b in range(5 - a)]
    A = sp.Matrix([[sp.simplify(m.subs({x0: p[0], x1: p[1], x2: p[2]})) for m in mons] for p in pts])
    ns = A.nullspace()
    quartics = [sp.expand(sum(cf * m for cf, m in zip(v, mons))) for v in ns]
    print(f"quartics through the 12 stabilizer points: {len(quartics)}", flush=True)
    for h in quartics:
        for m in range(1, 7):
            if GB.contains(sp.expand(h ** m)):
                print(f"  h^{m} in I for h = {h}", flush=True)
                break
        else:
            print(f"  h^m not in I for m <= 6: h = {h}", flush=True)


if __name__ == "__main__":
    main()
