"""Check that the gate-level O72a optimal protocol (verify_trees.py conventions)
has, in sector eta, every accepted-leaf amplitude proportional to
r_eta(psi) = V_1(G_eta psi) + w^2 W_1(G_eta psi) with a psi-independent constant."""
import sys
import numpy as np
sys.path.insert(0, "code")
import verify_trees as vt
from verify_constructions import decode, sector_decode, digits
from universality_o72 import V1, W1, G as GU

w = np.exp(2j*np.pi/3)
lines = [l for l in open("logs/tree_orbit2.txt") if l.startswith("LEAF")]
M = sector_decode(1)
Gs = vt.sector_cliffords()
assert all(np.allclose(a, b) for a, b in zip(Gs.values(), GU)), "sector map lists differ"
rng = np.random.default_rng(1)
psis = [rng.normal(size=3) + 1j*rng.normal(size=3) for _ in range(6)]
worst = 0
for G in Gs.values():
    G6 = vt.kron6(G)
    for l in lines:
        n = list(map(int, l.split()[1:10]))
        K = np.eye(81, dtype=complex)
        for lvl, nn in zip(range(3), (4, 3, 2)):
            K = decode(digits(n[3*lvl], nn), digits(n[3*lvl+1], nn), n[3*lvl+2], nn) @ K
        B = K @ M @ G6
        ratios = []
        for psi in psis:
            P6 = psi
            for _ in range(5): P6 = np.kron(P6, psi)
            out = B @ P6
            r = V1(G @ psi) + w**2 * W1(G @ psi)
            ratios.append(out / r)
        ratios = np.array(ratios)
        worst = max(worst, np.max(np.abs(ratios - ratios[0])))
print(f"max variation of (leaf amplitude)/r_eta over inputs: {worst:.2e}  (0 => formula exact)")
