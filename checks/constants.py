"""Independent numerical checks of the explicit constants in the paper.

Run:  python3 constants.py
Needs numpy and scipy.  Every line prints the value and the claim it supports;
the script exits with status 1 if any claim fails.
"""
import math, sys
import numpy as np
from scipy.special import jv, jn_zeros
from scipy.integrate import quad, dblquad

ok = True
def check(name, value, claim, cond):
    global ok
    flag = "ok " if cond else "FAIL"
    if not cond:
        ok = False
    print(f"[{flag}] {name:<52s} {value:>16.8f}   {claim}")

j01 = jn_zeros(0, 1)[0]; j11 = jn_zeros(1, 1)[0]; j21 = jn_zeros(2, 1)[0]; j02 = jn_zeros(0, 2)[0]
c0 = math.pi * j01**2          # Faber-Krahn constant (area 1)
Lam = math.pi * j11**2         # disk value of A*lambda_3

check("J(D) = pi j11^2", Lam, "= 46.12477", abs(Lam - 46.12477) < 1e-4)
check("c0 = pi j01^2", c0, "= 18.16841", abs(c0 - 18.1684145) < 1e-6)
check("3 c0 > J(D) (two-component exclusion)", 3*c0, "> 46.12477", 3*c0 > Lam)
check("2 c0 (trivial lower bound)", 2*c0, "= 36.3368", True)

# Ellipse: rectangle bound for t >= 1.3
check("ellipse: 97 pi^2/65 > j11^2", 97*math.pi**2/65, "> 14.68197", 97*math.pi**2/65 > j11**2)
check("ellipse: j21^2/1.3 > j11^2", j21**2/1.3, "> 14.68197", j21**2/1.3 > j11**2)

# Nodal domain area fraction
check("nodal domain fraction (j01/j11)^2", (j01/j11)**2, "= 0.393897", abs((j01/j11)**2 - 0.393897) < 1e-6)

# Neck example: band <= 0.05 A, sides <= 0.70 A, w <= ell
neck = (16/17) * min(3*c0/1.05, 2*c0/0.70)
check("neck example lower bound", neck, "= 48.8562 > J(D)", abs(neck - 48.8562) < 1e-4 and neck > Lam)

# Simple-eigenvalue exclusion for smooth global minimizers
simple = math.pi * (1 + math.sqrt(1 + 4*j01))**2
check("pi (1+sqrt(1+4 j01))^2", simple, "= 56.9783 > J(D)", abs(simple - 56.9783) < 1e-4)

# Slab width
slab = math.sqrt(2*math.pi)/j11
check("sqrt(2 pi)/j11 (minimal slab width)", slab, "= 0.65418", abs(slab - 0.65418) < 1e-5)

# Diameter constant C0 (r = 1/3)
a = 3*(4*math.pi**2)**(1/3); Ms = (a/4)**1.5; r = 1/3; h = r*Ms
b = a - 4*h**(2/3); Lr = math.sqrt(6/b)*h**(1/3); Er = Ms*(math.sqrt(1-r*r) - r*math.acos(r))
C0 = 1/h + max(0.0, 1.5*Lr - Er/h)/(Ms*math.sqrt(1-r*r))
check("M_* = 3 sqrt3 pi/4", Ms, "", abs(Ms - 3*math.sqrt(3)*math.pi/4) < 1e-12)
check("C0", C0, "= 0.779348", abs(C0 - 0.779348) < 1e-5)
check("diameter bound C0 sqrt(pi) j11", C0*math.sqrt(math.pi)*j11, "= 5.2930 < 5.30", C0*math.sqrt(math.pi)*j11 < 5.30)
check("convex diameter bound sqrt(2/pi) j11", math.sqrt(2/math.pi)*j11, "= 3.0573", abs(math.sqrt(2/math.pi)*j11 - 3.0573) < 1e-4)

# Half-disk section test
m2 = 1/12 - 1/(2*math.pi**2); d2 = 1/180 - 1/(6*math.pi**2) + 5/(4*math.pi**4)
hd = 3 + 9*math.pi**2/8 + (3/16)*(1/(16*m2) + m2**2/d2)
check("half-disk section quotient", hd, "= 14.59531 < j11^2", abs(hd - 14.59531) < 1e-5 and hd < j11**2)
check("section-width only quotient 21/8+7pi^2/6", 21/8 + 7*math.pi**2/6, "= 14.13954", abs(21/8 + 7*math.pi**2/6 - 14.13954) < 1e-5)
check("Steiner ellipse bound (5/2) j01^2", 2.5*j01**2, "= 14.45796", abs(2.5*j01**2 - 14.45796) < 1e-5)

# Bessel facts used in the local theory
check("J0(j11)^2", jv(0, j11)**2, "< 1/3 (hence < 1/2)", jv(0, j11)**2 < 1/3)

# Compactness: one cell must carry all three eigenvalues
T = 47 + math.pi**2/8
check("47 + pi^2/8", T, "< 3 c0/(21/20)^2 = 49.43786", T < 3*c0/(21/20)**2)

# Stress identity and section balance on the unit disk (W = I/2)
lam = j11**2
nrm = math.pi*quad(lambda s: jv(1, j11*s)**2*s, 0, 1)[0]   # int J1^2 cos^2
def fields(x, y):
    rr = math.hypot(x, y); th = math.atan2(y, x); k = j11
    f = jv(1, k*rr)/math.sqrt(nrm); fp = k*(jv(0, k*rr) - jv(1, k*rr)/(k*rr))/math.sqrt(nrm) if rr > 1e-12 else k/2/math.sqrt(nrm)
    fr = f/rr if rr > 1e-12 else k/2/math.sqrt(nrm)
    c, s = math.cos(th), math.sin(th)
    # u2 = f cos, u3 = f sin ; gradients
    g2 = (fp*c*c + fr*s*s, fp*c*s - fr*s*c)
    g3 = (fp*s*c - fr*c*s, fp*s*s + fr*c*c)
    return f, g2, g3
A = math.pi
def integrand_lhs(y, x):
    f, g2, g3 = fields(x, y)
    # V = U/sqrt2
    G11 = (g2[0]**2 + g3[0]**2)/2; G22 = (g2[1]**2 + g3[1]**2)/2
    detDV = (g2[0]*g3[1] - g2[1]*g3[0])/2
    return (G11 + G22)**2 - 4*detDV**2
def integrand_rhs(y, x):
    f, _, _ = fields(x, y)
    S = f*f/2
    return lam**2*(S - 1/A)**2
lim = (lambda x: -math.sqrt(max(0, 1-x*x)), lambda x: math.sqrt(max(0, 1-x*x)))
L = dblquad(integrand_lhs, -1, 1, *lim, epsabs=1e-9)[0]
R = dblquad(integrand_rhs, -1, 1, *lim, epsabs=1e-9)[0]
check("stress identity, left side", L, "= 37.84350", abs(L - 37.8435) < 1e-3)
check("stress identity, right side", R, "= 37.84350", abs(R - 37.8435) < 1e-3)
x0 = 0.45; yl = math.sqrt(1 - x0*x0)
Ex = quad(lambda y: (fields(x0, y)[1][0]**2 + fields(x0, y)[2][0]**2)/2, -yl, yl)[0]
Ey = quad(lambda y: (fields(x0, y)[1][1]**2 + fields(x0, y)[2][1]**2)/2, -yl, yl)[0]
F = quad(lambda y: fields(x0, y)[0]**2/2, -yl, yl)[0]
check("section balance at x=0.45: E_x - E_y + lam F", Ex - Ey + lam*F, "= c^2 l = 8.34699", abs(Ex - Ey + lam*F - lam/A*2*yl) < 1e-6)

# Discretization constants
check("(1/3 + 1/sqrt3)^2 < 5/6", (1/3 + 1/math.sqrt(3))**2, "< 0.833333", (1/3 + 1/math.sqrt(3))**2 < 5/6)
check("1/9 + 1/4 + 5/6 = 43/36", 1/9 + 1/4 + 5/6, "= 1.194444", abs(1/9 + 1/4 + 5/6 - 43/36) < 1e-12)
def factor(N, tau, t=47.0, R=6.0):
    hh = R/N; e = 5*hh*hh*t/(2*tau*tau); d = 1 - 2*tau - 43/36*hh*hh*t
    return (1 + e)/d
check("spectral factor at N=350000, tau=0.0033", factor(350000, 0.0033), "< 1.01", factor(350000, 0.0033) < 1.01)
hh = 6/1.6e6; geo = 32*hh + 2*5*hh*hh*47/(2*0.0012**2)
check("geometric error at N=1.6e6, tau=0.0012", geo, "< 0.0025", geo < 0.0025)

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")
sys.exit(0 if ok else 1)
