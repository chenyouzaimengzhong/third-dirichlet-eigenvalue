import numpy as np, sympy as sp, scipy.linalg as la
from scipy.special import jv, jn_zeros
rng=np.random.default_rng(3); j11=jn_zeros(1,1)[0]; J=j11**2
# (a) 圓周不等式 ∫|w'|² ≥ (1-4/k²)∫h'² + ∫h²（模態 m≠0）
N=4096; th=np.linspace(0,2*np.pi,N,endpoint=False); d=th[1]
def D(f): return (np.roll(f,-1)-np.roll(f,1))/(2*d)
for k in [3,4,5,7]:
    worst=np.inf
    for _ in range(1500):
        m=rng.integers(1,k)
        js=np.arange(-3,4); c=rng.normal(size=7)+1j*rng.normal(size=7)
        w=sum(cj*np.exp(1j*(m+j*k)*th)/(1+abs(m+j*k)) for cj,j in zip(c,js))
        if rng.random()<0.4:  # 弧段型：每週期一個 bump
            T=2*np.pi/k; s=th%T; a=rng.uniform(0.3,1.0)
            w=np.where(s<a*T,np.sin(np.pi*s/(a*T))*np.exp(1j*(m*(th-s)+rng.normal()*np.sin(np.pi*s/(a*T)))),0)
        h=np.abs(w)
        lhs=np.sum(np.abs(D(w))**2)*d; rhs=(1-4/k**2)*np.sum(D(h)**2)*d+np.sum(h**2)*d
        worst=min(worst,(lhs-rhs)/(np.sum(h**2)*d))
    T=2*np.pi/k; s=th%T; w=np.exp(1j*(th-s))*np.sin(np.pi*s/T); h=np.abs(w)
    eq=np.sum(np.abs(D(w))**2)*d-((1-4/k**2)*np.sum(D(h)**2)*d+np.sum(h**2)*d)
    print(f"(a) k={k}: 隨機最小差 {worst:.4f}；GPT 等號例差 {eq/np.sum(h*h*d):.1e}")
# (b) 圓環段的 Hardy 比較：(a,b) 上 1 階 Bessel 商 ≥ J/(b²-a²)
from scipy.integrate import quad
def ann_eig(a,b,n=1500):
    r=np.linspace(a,b,n+1); hr=r[1]-r[0]; rm=(r[1:]+r[:-1])/2
    K=np.zeros((n+1,n+1)); M=np.zeros((n+1,n+1))
    for i in range(n):
        K[i:i+2,i:i+2]+=rm[i]/hr*np.array([[1,-1],[-1,1]])+hr/rm[i]*np.array([[1/3,1/6],[1/6,1/3]])
        M[i:i+2,i:i+2]+=rm[i]*hr*np.array([[1/3,1/6],[1/6,1/3]])
    return la.eigh(K[1:-1,1:-1],M[1:-1,1:-1],eigvals_only=True,subset_by_index=[0,0])[0]
for a,b in [(0.01,1),(0.3,1),(0.7,1),(0.95,1),(2,2.5)]:
    print(f"(b) 圓環 ({a},{b}): 1階商·(b²-a²)/J = {ann_eig(a,b)*(b*b-a*a)/J:.4f}")
# (c) 有理證書
x=sp.symbols('x'); p0=3*x-sp.Rational(3,4)*x**2; y=(1-x)*(1-sp.Rational(113,500)*x)
res=sp.expand(-sp.diff(p0*sp.diff(y,x),x)-sp.Rational(147,40)*y)
print("(c) 殘差 =",res," 判別式 =",sp.discriminant(res,x))
q=sp.Rational(7,40); line=sp.Rational(7,10)+sp.Rational(311,200)*x
print("    端點：",sp.N((sp.sqrt(q)+sp.sqrt(q))**2),sp.N((sp.sqrt(1+q)+sp.sqrt(q))**2)," >451/200=",451/200)
dd=sp.expand(line-p0); print("    直線-p0 最小值 =",sp.nsimplify(sp.minimum(dd,x)) if False else sp.N(dd.subs(x,sp.solve(sp.diff(dd,x),x)[0])), "= 479/120000?",sp.N(sp.Rational(479,120000)))
print("    147/10 =",14.7," j11² =",J)
# (d) 一維最低商（真 p，q=7/40，k=3）與 p0
def lam1d(pf,n=4000):
    s=np.linspace(0,1,n+1); hs=1/n; sm=(s[1:]+s[:-1])/2; pp=pf(sm)
    K=np.zeros((n+1,n+1)); M=np.zeros((n+1,n+1))
    for i in range(n):
        K[i:i+2,i:i+2]+=pp[i]/hs*np.array([[1,-1],[-1,1]]); M[i:i+2,i:i+2]+=hs/6*np.array([[2,1],[1,2]])
    return la.eigh(K[:-1,:-1],M[:-1,:-1],eigvals_only=True,subset_by_index=[0,0])[0]
qq=7/40
print("(d) p0 最低商 =",round(lam1d(lambda s:3*s-0.75*s*s),4)," 需 ≥147/40 =",147/40)
print("    真 p (k=3) 最低商 =",round(lam1d(lambda s:np.minimum(3*s,(np.sqrt(s+qq)+np.sqrt(qq))**2)),4),
      "→ Aλ1 ≥",round(4*np.pi*lam1d(lambda s:np.minimum(3*s,(np.sqrt(s+qq)+np.sqrt(qq))**2)),3)," vs πj11² =",round(np.pi*J,3))
