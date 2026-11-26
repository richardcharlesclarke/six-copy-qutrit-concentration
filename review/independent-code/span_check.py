import numpy as np, itertools
from math import factorial
w = np.exp(2j*np.pi/3)
for deg in (5, 6):
    types = [(a, b, deg-a-b) for a in range(deg+1) for b in range(deg+1-a)]
    def dc(psi):
        return np.array([np.sqrt(factorial(deg)/(factorial(a)*factorial(b)*factorial(c)))*psi[0]**a*psi[1]**b*psi[2]**c for a, b, c in types])
    stabs = [np.eye(3)[j] for j in range(3)] + [np.array([1, w**a, w**b])/np.sqrt(3) for a in range(3) for b in range(3)]
    M = np.array([dc(s) for s in stabs])
    print(f"degree {deg}: dim Sym = {len(types)}, rank of 12 stabilizer powers = {np.linalg.matrix_rank(M, tol=1e-9)}")
# degree 6: sector decomposition of span{s^6}: project onto X6/Z6 sectors (in Dicke coords, X6 and Z6 act on Sym)
deg = 6
types = [(a, b, deg-a-b) for a in range(7) for b in range(7-a)]
def dc(psi):
    return np.array([np.sqrt(factorial(6)/(factorial(a)*factorial(b)*factorial(c)))*psi[0]**a*psi[1]**b*psi[2]**c for a, b, c in types])
stabs = [np.eye(3)[j] for j in range(3)] + [np.array([1, w**a, w**b])/np.sqrt(3) for a in range(3) for b in range(3)]
S = np.array([dc(s) for s in stabs]).T
# action of X^{x6}, Z^{x6} on Sym^6 via psi -> X psi on psi^{x6}: fit matrices from 60 random psi
rng = np.random.default_rng(0)
Ps = [rng.normal(size=3)+1j*rng.normal(size=3) for _ in range(80)]
A = np.array([dc(p) for p in Ps]).T
X1 = np.roll(np.eye(3), 1, axis=0); Z1 = np.diag([1, w, w**2])
MX = np.array([dc(X1@p) for p in Ps]).T @ np.linalg.pinv(A)
MZ = np.array([dc(Z1@p) for p in Ps]).T @ np.linalg.pinv(A)
tot = 0
for p in range(3):
    for q in range(3):
        Pr = sum(w**(-p*a-q*b)*np.linalg.matrix_power(MX, a)@np.linalg.matrix_power(MZ, b) for a in range(3) for b in range(3))/9
        dsec = np.linalg.matrix_rank(Pr, tol=1e-8); dst = np.linalg.matrix_rank(Pr@S, tol=1e-8)
        tot += dsec
        print(f"sector ({p},{q}): dim P S = {dsec}, dim P span(stab^6) = {dst}")
print("total", tot)
