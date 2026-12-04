"""Second variation of the third Dirichlet eigenvalue of the disk.

For the area-normalised perturbations r = 1 + t cos(k theta), k >= 3, the double
eigenvalue j11^2 of the unit disk does not split (dihedral symmetry), and
    (lambda_3 * Area - pi j11^2) / t^2  ->  C_k .
The method of particular solutions (Betcke-Trefethen) with Fourier-Bessel
functions cos(m theta) J_m(sqrt(lambda) r), m = 1 mod k or -1 mod k, is used.
Expected: C_k > 0 and growing roughly linearly in k (H^{1/2} coercivity).
Run:  python3 second_variation.py
"""
import sys
import numpy as np
from scipy.special import jv, jn_zeros
from scipy.optimize import minimize_scalar

lam0 = jn_zeros(1, 1)[0]**2

def sigma(lam, k, t, N=14, M=400):
    ms = [1] + sum([[j*k - 1, j*k + 1] for j in range(1, N)], [])
    th = np.linspace(0, np.pi, M)
    r = 1 + t*np.cos(k*th)
    rng = np.random.default_rng(0)
    thi = rng.uniform(0, np.pi, M)
    ri = np.random.default_rng(1).uniform(0.1, 0.8, M)*(1 + t*np.cos(k*thi))
    s = np.sqrt(lam)
    A = np.array([jv(m, s*r)*np.cos(m*th) for m in ms]).T
    B = np.array([jv(m, s*ri)*np.cos(m*thi) for m in ms]).T
    C = np.vstack([A, B]); C /= np.linalg.norm(C, axis=0)
    Q, _ = np.linalg.qr(C)
    return np.linalg.svd(Q[:M], compute_uv=False)[-1]

def eig(k, t):
    res = minimize_scalar(lambda l: sigma(l, k, t), bracket=(lam0*0.97, lam0, lam0*1.03), tol=1e-14)
    return res.x, res.fun

ok = True
prev = 0
print(" k   C_k (t=0.01)   C_k (t=0.02)   residual")
for k in range(3, 10):
    vals = []
    for t in (0.01, 0.02):
        lam, f = eig(k, t)
        vals.append(((lam*np.pi*(1 + t*t/2) - np.pi*lam0)/t**2, f))
    print(f"{k:2d}   {vals[0][0]:12.4f}   {vals[1][0]:12.4f}   {vals[0][1]:.1e}")
    if not (vals[0][0] > prev > -1):
        ok = False
    prev = vals[0][0]
print("positive and increasing:", ok)
sys.exit(0 if ok else 1)
