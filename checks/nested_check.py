# 檢查定理 6.1 的一維部分：
# Ψ(s)=min(√(4πks), √(4π(s+α))+√(4πα))；在 (0,M) 上 Λ(Ψ,M)=inf∫Ψ²f'²/∫f², f(M)=0
import numpy as np, scipy.linalg as la
c0=np.pi*2.404825557695773**2
def Lam(Psi2,M,n=3000):
    s=np.linspace(0,M,n+1); hs=M/n; sm=0.5*(s[1:]+s[:-1]); p=Psi2(sm)
    # P1 有限元，f(M)=0，s=0 自然邊界
    K=np.zeros((n+1,n+1)); Mm=np.zeros((n+1,n+1))
    for i in range(n):
        K[i:i+2,i:i+2]+=p[i]/hs*np.array([[1,-1],[-1,1]])
        Mm[i:i+2,i:i+2]+=hs/6*np.array([[2,1],[1,2]])
    return la.eigh(K[:-1,:-1],Mm[:-1,:-1],eigvals_only=True,subset_by_index=[0,0])[0]
for k in [2,3,4,6,12]:
    a=c0  # λ=1 正規化時 α ≥ c0
    sstar=4*k*a/(k-1)**2
    Psi2=lambda s:np.minimum(4*np.pi*k*s,(np.sqrt(4*np.pi*(s+a))+np.sqrt(4*np.pi*a))**2)
    # 找最小的 M 使 Λ ≤ 1
    lo,hi=1.0,400.0
    for _ in range(50):
        mid=(lo+hi)/2
        if Lam(Psi2,mid,1500)<=1: hi=mid
        else: lo=mid
    T=a+hi
    print(f"k={k:2d}: s*={sstar/c0:6.3f}c0, 最小 |N_out|={hi/c0:6.3f}c0, λ(|N_in|+|N_out|) ≥ {T:7.3f} = {T/c0:5.3f}c0  (目標 46.125)")
print("檢查 Λ(√(4πks),M)=kc0/M:",[round(Lam(lambda s:4*np.pi*k*s,10.0)*10/c0,4) for k in [1,2,3]])
