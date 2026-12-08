"""Hand-checkable certificate for Strange-target leaves of the optimal tree
(logs/tree_orbit1.txt).  For a leaf path, each output amplitude is written as
an explicit sum over relative words w=(0,a,b,c,d,-a-b-c-d) of
(cube-root coefficient from the three eigen-decodes) x (mode entry), where
the mode entry is U, w^{-m}V (type 330, missing label m), w^{-m}W (type 411,
repeated label m) or 0 (type 222).  Exponents are printed mod 3; the 1/sqrt3
factors of nondiagonal decodes are common to all entries and dropped.
"""
import sys
from collections import Counter

def digits(i, n): return [(i // 3 ** k) % 3 for k in range(n)]
def index(d): return sum(x * 3 ** k for k, x in enumerate(d))

def decode_rows(r, s, j, n):
    """rows[c] = list of (point, exponent e) with bra coefficient w^e."""
    rows = {}
    if not any(r):
        piv = next(k for k in range(n) if s[k])
        for i in range(3 ** n):
            x = digits(i, n)
            if sum(a * b for a, b in zip(s, x)) % 3 == j:
                rows[index(x[:piv] + x[piv + 1:])] = [(i, 0)]
        return rows
    piv = next(k for k in range(n) if r[k])
    sr = sum(a * b for a, b in zip(s, r)) % 3
    for c in range(3 ** (n - 1)):
        cd = digits(c, n - 1); b = cd[:piv] + [0] + cd[piv:]
        sb = sum(a * bb for a, bb in zip(s, b)) % 3
        rows[c] = []
        for t in range(3):
            x = [(bb + t * rr) % 3 for bb, rr in zip(b, r)]
            rows[c].append((index(x), (t * (j - sb) - (t * (t - 1) // 2) * sr) % 3))
    return rows

def word_type(p):
    d = digits(p, 4); word = [0] + d + [(-sum(d)) % 3]; cnt = Counter(word)
    for l in range(3):
        if cnt[l] == 0 and cnt[(l + 1) % 3] == 3: return f"V*w^{(-l) % 3}", word, ("V", (-l) % 3)
        if cnt[l] == 4: return f"W*w^{(-l) % 3}", word, ("W", (-l) % 3)
        if cnt[l] == 6: return "U", word, ("U", 0)
    return "0", word, ("0", 0)

def certificate(steps):
    expr = {p: [(p, 0)] for p in range(81)}  # child index -> list of (root point, exponent)
    for n, (sh, cl, o) in zip((4, 3, 2), steps):
        rows = decode_rows(digits(sh, n), digits(cl, n), o, n)
        expr = {c: [(rp, (e + e2) % 3) for (pt, e) in terms for (rp, e2) in expr[pt]] for c, terms in rows.items()}
    out = []
    for c in range(3):
        tot = Counter()
        lines = []
        for rp, e in expr[c]:
            lab, word, (m, ph) = word_type(rp)
            lines.append(f"      w^{e} * [{lab}]  word {''.join(map(str, word))}")
            if m in "VW": tot[(m, (e + ph) % 3)] += 1
            if m == "U": tot[("U", e)] += 1
        out.append((lines, tot))
    return out

if __name__ == "__main__":
    for spec in sys.argv[1:]:
        nums = list(map(int, spec.split(",")))
        steps = [tuple(nums[3 * i:3 * i + 3]) for i in range(3)]
        print(f"LEAF {steps}  (shift, clock, outcome) per level, digits little-endian")
        for c, (lines, tot) in enumerate(certificate(steps)):
            print(f"  output amplitude {c}:")
            print("\n".join(lines))
            summ = " + ".join(f"{k}*{m}*w^{e}" for (m, e), k in sorted(tot.items())) or "0"
            print(f"    total = {summ}")
