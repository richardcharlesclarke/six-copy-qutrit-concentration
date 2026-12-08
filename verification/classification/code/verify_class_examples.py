"""Gate-level check of one leaf for EVERY (orbit, exact ratio class) found by
exact_targets.cpp (CLASS lines in logs/exact_targets_enumerate.log).

For each example path: Choi vector of the 3x81 branch is a stabilizer state
(243 Weyl operators with |<W>|=1); the six-copy branch K o M has rank 1 on
Sym^6; the output ray lies in the claimed orbit (a Clifford maps it onto the
orbit representative); and the measured ratio b/a matches the claimed class.
"""
import re
import sys
import numpy as np
sys.path.insert(0, "code")
from verify_constructions import decode, check_decode, sector_decode, digits, modes, choi_is_stabilizer, sym_tensor, compositions
from verify_trees import CLIFF

w = np.exp(2j * np.pi / 3)
REPS = {"Norrell": [0, 1, 1], "Strange": [0, 1, -1], "O72a": [0, 2 + w, -3 - 3 * w], "O72b": [0, 3 * w, 1 - w],
        "O108a": [2, 1, 1], "O108b": [1, 1, -1], "stabilizer": [1, 0, 0]}
CLASSES = {"(1:0) v only": None, "(0:1) w' only": "inf", "b/a=1": 1, "b/a=w": w, "b/a=w^2": w ** 2, "b/a=-2": -2,
           "b/a=-2w": -2 * w, "b/a=-2w^2": -2 * w ** 2, "b/a=-1/2": -0.5, "b/a=-w/2": -w / 2, "b/a=-w^2/2": -w ** 2 / 2}
u, v, wv = modes()
M = sector_decode(1)
sym = [sym_tensor(c) for c in compositions()]
ok = True
for line in open(sys.argv[1] if len(sys.argv) > 1 else "logs/exact_targets_enumerate.log"):
    if not line.startswith("CLASS"):
        continue
    orbit, ratio, cnt, path = [x.strip() for x in line.split("|")]
    oname = orbit.split()[1]  # "CLASS <name> (...)"
    nums = list(map(int, path.split()[1:]))
    K = np.eye(81, dtype=complex)
    for lvl, n in enumerate((4, 3, 2)):
        r, s_, o = digits(nums[3 * lvl], n), digits(nums[3 * lvl + 1], n), nums[3 * lvl + 2]
        D = decode(r, s_, o, n); check_decode(D, r, s_, o, n); K = D @ K
    x, y = K @ v, K @ wv
    assert np.linalg.norm(K @ u) < 1e-12
    t = x if np.linalg.norm(x) > 1e-9 else y
    t = t / np.linalg.norm(t)
    T = np.array(REPS[oname], complex); T /= np.linalg.norm(T)
    in_orbit = any(abs(abs(np.vdot(T, g @ t)) - 1) < 1e-9 for g in CLIFF)
    if np.linalg.norm(x) < 1e-9: meas = "inf"
    elif np.linalg.norm(y) < 1e-9: meas = None
    else:
        i = int(np.argmax(abs(x))); meas = y[i] / x[i]
    want = CLASSES.get(ratio, "?")
    ratio_ok = (meas is None and want is None) or (meas == "inf" and want == "inf") or \
        (not isinstance(meas, str) and meas is not None and want not in (None, "inf", "?") and abs(meas - want) < 1e-9)
    stab = choi_is_stabilizer(K)
    KM = K @ M
    rank = np.linalg.matrix_rank(np.array([KM @ s for s in sym]), tol=1e-9)
    good = in_orbit and ratio_ok and stab == 243 and rank == 1
    ok &= good
    print(f"{'OK ' if good else 'BAD'} {oname:10s} {ratio:14s} in_orbit={in_orbit} ratio_ok={ratio_ok} choi={stab} rank={rank}", flush=True)
print("ALL OK" if ok else "FAILURES")
