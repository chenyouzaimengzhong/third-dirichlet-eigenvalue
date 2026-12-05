# 定理 7.1 的數值檢查
import numpy as np
rng=np.random.default_rng(7); j11=3.8317059702075125; TARGET=np.pi*j11**2
# (1) 極座標等周不等式：(∫√(g²+g'²))² ≥ 2π∫g²，g≥0、2π 週期
N=8192; ph=np.linspace(0,2*np.pi,N,endpoint=False); d=ph[1]
def der(f): n=np.fft.fftfreq(N,1/N); return np.real(np.fft.ifft(1j*n*np.fft.fft(f)))
worst=np.inf
for _ in range(3000):
    J=rng.integers(1,8); g=np.ones(N)*rng.uniform(0,2)
    for n in range(1,J+1): g+=rng.normal()*np.cos(n*ph)/n+rng.normal()*np.sin(n*ph)/n
    g=np.abs(g) if rng.random()<0.5 else np.maximum(g,0)
    gp=(np.roll(g,-1)-np.roll(g,1))/(2*d)
    L=np.sum(np.sqrt(g**2+gp**2))*d; worst=min(worst,L**2/(2*np.pi*np.sum(g**2)*d))
print("min (∫√(g²+g'²))²/(2π∫g²) over 3000 random g:",round(worst,5))
# (2) 一維不等式 (*) 直接檢查：∫(j²g²+c g_θ²)/R² · ∫R² ≥ 2π j² ∫g²
for k in [5,6,8]:
    c=1-2/k; th=ph; worst=np.inf
    for _ in range(2000):
        R2=np.exp(sum(rng.normal()*0.6/(m)*np.cos(m*k*th+rng.uniform(0,6.3)) for m in range(1,4)))
        g=np.exp(sum(rng.normal()*0.8/(m)*np.cos(m*k*th+rng.uniform(0,6.3)) for m in range(1,4)))
        gt=der(g)
        lhs=np.sum((j11**2*g**2+c*gt**2)/R2)*d*np.sum(R2)*d
        worst=min(worst,lhs/(2*np.pi*j11**2*np.sum(g**2)*d))
    print(f"k={k}: min LHS/RHS of (*) = {worst:.4f}")
# 門檻：c k² ≥ j11²
for k in range(3,9): print(k, "k²-2k =",k*k-2*k, " (3/4)k² =",0.75*k*k, " j11² =",round(j11**2,3))
