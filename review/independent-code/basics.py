"""Independent basics (written before opening phase-two).
Qutrit Clifford group mod phases, orbit/stabilizer of T, span of stabilizer 6th powers in Sym^6."""
import numpy as np, itertools
w = np.exp(2j*np.pi/3)
X = np.roll(np.eye(3), 1, axis=0)          # X|j> = |j+1>
Z = np.diag([1, w, w**2])
F = np.array([[w**(j*k) for k in range(3)] for j in range(3)])/np.sqrt(3)
S = np.diag([1, 1, w])                      # SXS^dag = XZ

def canon(U):
    # normalise global phase: first nonzero entry real positive
    v = U.flatten()
    i = np.argmax(np.abs(v) > 1e-9)
    return U * (abs(v[i]) / v[i])

def key(U):
    c=canon(U).flatten(); return tuple((np.round(c.real,5)+0.0).tolist()+(np.round(c.imag,5)+0.0).tolist())

gens = [X, Z, F, S]
group = {key(np.eye(3)): np.eye(3)}
frontier = [np.eye(3)]
while frontier:
    new = []
    for U in frontier:
        for g in gens:
            V = g @ U
            k = key(V)
            if k not in group:
                group[k] = canon(V); new.append(V)
    frontier = new
C = list(group.values())
print("Clifford group mod phase order:", len(C))

T = np.array([0, 1, 1])/np.sqrt(2)
Sstr = np.array([0, 1, -1])/np.sqrt(2)
def ray_key(v):
    i = np.argmax(np.abs(v) > 1e-9)
    v = v * (abs(v[i])/v[i])
    return tuple((np.round(v.real,5)+0.0).tolist()+(np.round(v.imag,5)+0.0).tolist())
orbT = {ray_key(U@T) for U in C}
orbS = {ray_key(U@Sstr) for U in C}
print("|orbit(T)| =", len(orbT), " |orbit(strange)| =", len(orbS),
      " T~strange?", ray_key(Sstr) in orbT)
stabT = [U for U in C if abs(abs(np.vdot(T, U@T)) - 1) < 1e-9]
print("|Stab(T)| mod phase =", len(stabT))
print([np.round(np.vdot(T,U@T),3) for U in stabT])

# stabilizer states
stab = {}
for U in C:
    v = U[:, 0]
    stab[ray_key(v)] = v
stab = list(stab.values())
print("#stabilizer states:", len(stab))

# Sym^6: orthonormal Dicke basis indexed by types (a,b,c), a+b+c=6
types = [(a, b, 6-a-b) for a in range(7) for b in range(7-a)]
from math import factorial
def dicke_coords(psi):
    # coordinates of psi^{\otimes 6} in Dicke basis: sqrt(multinom) * prod psi_j^{n_j}
    out = []
    for (a, b, c) in types:
        m = factorial(6)/(factorial(a)*factorial(b)*factorial(c))
        out.append(np.sqrt(m) * psi[0]**a * psi[1]**b * psi[2]**c)
    return np.array(out)
M = np.array([dicke_coords(s) for s in stab])
print("dim Sym^6 =", len(types), " rank span{s^(x)6} =", np.linalg.matrix_rank(M, tol=1e-8))
# Haar check: E[psi^{x6}] in Dicke basis should be I/28
rng = np.random.default_rng(1)
acc = np.zeros((28, 28), complex); N = 20000
for _ in range(N):
    v = rng.normal(size=3) + 1j*rng.normal(size=3); v /= np.linalg.norm(v)
    d = dicke_coords(v); acc += np.outer(d, d.conj())
acc /= N
print("Monte-Carlo ||E - I/28||_max =", np.abs(acc - np.eye(28)/28).max())
