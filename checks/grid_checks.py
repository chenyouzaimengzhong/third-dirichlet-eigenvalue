"""Floating-point cross-checks for the grid certificates (section 9 of the paper).

1. For the 126 four-square shapes of the toy experiment, compare the smallest
   (k = 1) and third (k = 3) eigenvalue of the four-neighbour matrix K_S with the
   relaxation threshold alpha = 9T/(9n^2 - T).  A positive margin is what the
   exact certificates in ../code prove.
2. The interpolation constants 1/3 and 1/4 of the reconstruction step, by
   sampling the piecewise-affine interpolant on a small grid.
Run:  python3 grid_checks.py      (needs numpy, scipy)
"""
import itertools, sys
import numpy as np, scipy.linalg as sl
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import eigsh

def spectrum(cells, s, k):
    idx = {}
    for cx, cy in cells:
        for y in range(cy*s, (cy+1)*s):
            for x in range(cx*s, (cx+1)*s):
                idx[(x, y)] = len(idx)
    K = lil_matrix((len(idx), len(idx)))
    for (x, y), i in idx.items():
        K[i, i] = 4
        for d in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            j = idx.get((x+d[0], y+d[1]))
            if j is not None:
                K[i, j] = -1
    return np.sort(eigsh(K.tocsc(), k=k, sigma=0, which='LM')[0])

ok = True
for s, T, k, expect in [(12, 18.169, 1, False), (13, 18.169, 1, True),
                        (16, 18.5, 1, True), (18, 18.5, 1, True), (18, 46.125, 3, True)]:
    n = 2*s; alpha = 9*T/(9*n*n - T)
    worst = min(spectrum([(i % 3, i//3) for i in c], s, max(k, 1)+1)[k-1]
                for c in itertools.combinations(range(9), 4))
    margin = worst - alpha
    print(f"h=1/{n:<3d} T={T:<7} k={k}: min eigenvalue*n^2 = {worst*n*n:9.5f}, "
          f"alpha*n^2 = {alpha*n*n:9.5f}, margin>0: {margin > 0}")
    ok &= (margin > 0) == expect

# Interpolation constants (h = 1)
n = 7; N = n + 4; m = 12
idx = lambda i, j: (i-2)*n + (j-2) if 2 <= i < n+2 and 2 <= j < n+2 else None
off = (np.arange(m) + 0.5)/m - 0.5
V, A = [], []
for I in range(1, N-1):
    for J in range(1, N-1):
        for dx in off:
            for dy in off:
                x, y = I+dx, J+dy
                i0, j0 = int(np.floor(x)), int(np.floor(y)); fx, fy = x-i0, y-j0
                w = ({(i0, j0): 1-fx, (i0+1, j0): fx-fy, (i0+1, j0+1): fy} if fx >= fy
                     else {(i0, j0): 1-fy, (i0, j0+1): fy-fx, (i0+1, j0+1): fx})
                rv = np.zeros(n*n); ra = np.zeros(n*n)
                for (p, q), ww in w.items():
                    kk = idx(p, q)
                    if kk is not None: rv[kk] += ww
                kk = idx(I, J)
                if kk is not None: ra[kk] = 1
                V.append(rv); A.append(ra)
V = np.array(V); A = np.array(A); dA = 1/m**2
D = np.zeros((n*n, n*n))
for i in range(1, N):
    for j in range(1, N):
        for di, dj in ((1, 0), (0, 1)):
            e = np.zeros(n*n); k1 = idx(i, j); k2 = idx(i+di, j+dj)
            if k1 is not None: e[k1] -= 1
            if k2 is not None: e[k2] += 1
            D += np.outer(e, e)
r1 = sl.eigh((V-A).T @ (V-A)*dA, D, eigvals_only=True).max()
r2 = sl.eigh((A.T@A - V.T@V)*dA, D, eigvals_only=True).max()
print(f"max ||v-a||^2 / D        = {r1:.4f}  (paper uses 1/3)")
print(f"max (||a||^2-||v||^2)/D  = {r2:.4f}  (paper uses 1/4)")
ok &= r1 <= 1/3 and r2 <= 1/4
print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
