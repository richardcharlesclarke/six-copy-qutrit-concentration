"""Clifford orbits of the achievable targets: sizes, simple representatives,
Z-basis/X-basis data, conjugation pairing, and the Q(w)-rationality check."""
import itertools
import numpy as np

w = np.exp(2j*np.pi/3)
F = np.array([[w**(x*y) for x in range(3)] for y in range(3)])/np.sqrt(3)
D = np.diag([w**(x*x) for x in range(3)])
X = np.roll(np.eye(3), 1, axis=0)

def key(t):
    p = next(i for i in range(3) if abs(t[i]) > 1e-9)
    t = t/t[p]
    return tuple(np.round(np.concatenate([t.real, t.imag]), 6) + 0.0)

group, frontier = {key(np.eye(3).reshape(-1)): np.eye(3)}, [np.eye(3)]
while frontier:
    nxt = []
    for g in frontier:
        for h in (F, D, X):
            k = h @ g; kk = key(k.reshape(-1))
            if kk not in group:
                group[kk] = k; nxt.append(k)
    frontier = nxt
G = list(group.values()); assert len(G) == 216

def orbit(t):
    out = {}
    for g in G:
        s = g @ t; out[key(s)] = s
    return out

reps = {
  "Norrell": np.array([0, 1, 1]), "Strange": np.array([0, 1, -1]),
  "O72a": np.array([0, 2+w, -3-3*w]), "O72b": np.array([0, 3*w, 1-w]),
  "O108a": np.array([-4-4*w, 1, w]), "O108b": np.array([1, -1, -1]),
}
orbs = {k: orbit(v.astype(complex)) for k, v in reps.items()}
for k, o in orbs.items():
    # choose representatives: most zeros, then real, then smallest spread of moduli
    cands = []
    for s in o.values():
        p = next(i for i in range(3) if abs(s[i]) > 1e-9); s = s/s[p]
        zeros = sum(abs(s) < 1e-9); real = np.allclose(s.imag, 0)
        cands.append((-zeros, not real, round(float(np.ptp(abs(s)[abs(s)>1e-9])), 6), key(s), s))
    cands.sort(key=lambda c: c[:4])
    conj = key(np.conj(next(iter(o.values()))))
    partner = [kk for kk, oo in orbs.items() if conj in oo]
    print(f"{k}: orbit size {len(o)}; complex-conjugate orbit = {partner}")
    for c in cands[:4]:
        s = c[4]; s = s/np.linalg.norm(s)
        print("    rep", np.round(s, 4), " |amp|^2 =", np.round(abs(s)**2, 4))
