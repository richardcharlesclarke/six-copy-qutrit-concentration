"""Independent upper bound via Pauli projector matrices over a splitting field.

Requires Python 3 and NumPy. S6 is used only at the root. Central phases in
the Weyl convention change an outcome label and leave the recursion invariant.
"""
from collections import Counter, deque
from itertools import product
import numpy as np

P = 8191  # prime, 1 mod 3; greater than the largest leaf coefficient norm (729)
W = next(x for x in range(2, P) if pow(x, 3, P) == 1)
UNIT = np.array([1, W, W * W % P], dtype=np.int64)
INV = np.array([0] + [pow(x, -1, P) for x in range(1, P)], dtype=np.int64)


def points(n):
    return np.array(list(product(range(3), repeat=n)), dtype=np.int64)


def directions(n):
    return [tuple(map(int, v)) for v in points(2*n) if any(v) and v[np.flatnonzero(v)[0]] == 1]


def encode_rows(rows, base):
    return rows @ (base ** np.arange(rows.shape[-1] - 1, -1, -1))


def canonical_ray(v):
    v = np.asarray(v) % 3
    return tuple(map(int, v * v[np.flatnonzero(v)[0]] % 3))


def first_orbits():
    # A swap of two consecutive physical inputs acts on the representative
    # word by swapping the labels and subtracting the new leading label.
    generators = []
    for i in range(5):
        word = np.vstack([np.zeros(4, dtype=int), np.eye(4, dtype=int), -np.ones(4, dtype=int)])
        word[[i,i+1]] = word[[i+1,i]]
        matrix = (word[1:5] - word[0]) % 3
        assert np.array_equal(matrix @ matrix % 3, np.eye(4, dtype=int))
        generators.append(matrix)
    todo = set(directions(4))
    while todo:
        root = min(todo)
        todo.remove(root)
        queue = deque([root])
        size = 0
        while queue:
            v = queue.popleft()
            size += 1
            for a in generators:
                child = canonical_ray(np.r_[a @ v[:4], a.T @ v[4:]])
                if child in todo:
                    todo.remove(child)
                    queue.append(child)
        yield root, size


def projector_matrix(n, ray):
    # Apply sum_t omega^(-jt) D^t to an input column, retain the pivot-zero
    # representative per translate orbit. Its omitted normalization is sqrt(3).
    # Purely diagonal projections keep the matching coordinates exactly.
    r, s = np.split(np.array(ray), 2)
    moving = bool(any(r))
    pivot = np.flatnonzero(r if moving else s)[0]
    x = points(n)
    reduced = encode_rows(np.delete(x, pivot, axis=1), 3)
    idx = np.arange(len(x))
    mat = np.zeros((3, 3**(n-1), 3**n), dtype=np.int64)
    if not moving:
        mat[x @ s % 3, reduced, idx] = 1
    else:
        reps = x[:,pivot] == 0
        for t in range(3):
            src = encode_rows((x[reps] - t*r) % 3, 3)
            for j in range(3):
                phase = t * (x[reps] @ s - j) - (t*(t+1)//2) * (r @ s)
                mat[j, reduced[reps], src] = UNIT[phase % 3]
    return mat, 1 if moving else 3


def orbit_of_target():
    # Generate the actual projective Clifford orbit, independently of shape
    # descriptions. Dividing the Fourier matrix by sqrt(3) is projectively moot.
    fourier = UNIT[(np.arange(3)[:,None] * np.arange(3)) % 3]
    generators = [fourier, np.roll(np.eye(3, dtype=int), 1, axis=0),
                  np.diag(UNIT), np.diag([1, 1, W])]
    orbit = {(0,1,1)}
    queue = deque(orbit)
    while queue:
        u = queue.popleft()
        for g in generators:
            v = g @ u % P
            ray = tuple(v * INV[v[np.flatnonzero(v)[0]]] % P)
            if ray not in orbit:
                orbit.add(ray)
                queue.append(ray)
    assert len(orbit) == 36
    return encode_rows(np.array(sorted(orbit)), P)


def modes():
    word = points(4)
    six = np.column_stack([np.zeros(len(word), dtype=int), word, -word.sum(axis=1) % 3])
    hist = np.stack([(six == m).sum(axis=1) for m in range(3)], axis=1)
    col = np.zeros((81,3), dtype=np.int64)
    for i, counts in enumerate(hist):
        if counts.max() == 6:
            col[i,0] = 1
        if counts.max() == 3 and counts.min() == 0:
            col[i,1] = UNIT[-np.argmin(counts) % 3]
        if counts.max() == 4:
            col[i,2] = UNIT[-np.argmax(counts) % 3]
    assert list(np.count_nonzero(col, axis=0)) == [1,20,30]
    # Last three columns carry the conjugate embedding. Conjugating a cube
    # root in this field inverts it, i.e., squares it.
    return np.column_stack([col, col*col % P])


def matrix_bank(n, rays):
    pairs = [projector_matrix(n, ray) for ray in rays]
    a = np.vstack([mat.reshape(-1, 3**n) for mat,_ in pairs])
    return (a, a*a % P, np.array([factor for _,factor in pairs]))


def project(bank, parent, n):
    a, conjugate, _ = bank
    # Each parent is a stack of modes and their conjugates, side by side.
    plus = (a @ parent[...,:3]) % P
    minus = (conjugate @ parent[...,3:]) % P
    return np.concatenate([plus,minus], axis=-1).reshape(-1,3**(n-1),6)


def terminal(m, orbit):
    score = np.zeros(len(m), dtype=np.int64)
    # The U column must vanish. Every exact acceptance passes this necessary
    # modular test. A modular false positive could only increase the bound.
    indices = np.flatnonzero(np.all(m[:,:,0] == 0, axis=1) & np.any(m[:,:,1:3] != 0, axis=(1,2)))
    if not len(indices):
        return score
    b = m[indices]
    v, w = b[:,:,1], b[:,:,2]
    ray = np.where(np.any(v != 0, axis=1)[:,None], v, w)
    pivot = np.argmax(ray != 0, axis=1)
    row = np.arange(len(ray))
    normalized = ray * INV[ray[row,pivot],None] % P
    collinear = np.all((v*w[row,pivot,None] - w*v[row,pivot,None]) % P == 0, axis=1)
    good = collinear & np.isin(encode_rows(normalized, P), orbit)
    norms = b[:,:,1:3] * b[:,:,4:6] % P
    assert norms.max() <= 729
    mass = norms.sum(axis=1) @ np.array([3,2])
    score[indices[good]] = mass[good]
    return score


def main():
    orbit = orbit_of_target()
    bank2 = matrix_bank(2, directions(2))
    bank3 = matrix_bank(3, directions(3))
    start = modes()
    counts = Counter()
    classes = list(first_orbits())
    assert len(classes) == 38 and sum(n for _,n in classes) == 3280
    for ray, size in classes:
        root = matrix_bank(4, [ray])
        value = 0
        for branch in project(root, start, 4):
            children = project(bank3, branch, 3)
            leaves = project(bank2, children, 2)
            weights = terminal(leaves, orbit).reshape(len(children),40,3)
            best2 = (weights.sum(axis=-1) * bank2[2]).max(axis=1)
            best3 = (best2.reshape(364,3).sum(axis=-1) * bank3[2]).max()
            value += int(best3)
        counts[value * int(root[2][0])] += size
    print("Integer score -> multiplicity across all root directions")
    print(sorted(counts.items()))
    assert max(counts) == 2268 and counts[2268] == 15


if __name__ == '__main__':
    main()
