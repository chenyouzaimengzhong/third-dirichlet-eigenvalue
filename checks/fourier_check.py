# 隨機檢查引理：k 重對稱、模態 1 的圓周不等式
#   ∫|w_θ|² ≥ (1-2/k)∫|∂_θ|w||² + ∫|w|²
# 完整圓周：Fourier 模態 n ∈ 1+kZ；弧段：每段長度 ≤ 2π/k、端點為零。
import numpy as np
rng=np.random.default_rng(1)
N=4096; th=np.linspace(0,2*np.pi,N,endpoint=False); dth=th[1]
def ddth(f): # 頻譜微分
    n=np.fft.fftfreq(N,1/N); return np.fft.ifft(1j*n*np.fft.fft(f))
worst={}
for k in [3,4,5,6,8,12]:
    w_min=np.inf
    for trial in range(400):
        J=rng.integers(1,5)
        js=np.arange(-J,J+1)
        c=(rng.normal(size=js.size)+1j*rng.normal(size=js.size))*np.exp(-0.3*np.abs(js)*rng.random())
        w=sum(cj*np.exp(1j*(1+j*k)*th) for cj,j in zip(c,js))
        h=np.abs(w)
        lhs=np.sum(np.abs(ddth(w))**2)*dth
        # |w| 的導數用有限差分（|w| 可能有尖點，用中心差分的 L2）
        hp=(np.roll(h,-1)-np.roll(h,1))/(2*dth)
        rhs=(1-2/k)*np.sum(hp**2)*dth+np.sum(h**2)*dth
        w_min=min(w_min,(lhs-rhs)/np.sum(h**2*dth))
    # 弧段情形：k 段等距、每段長 ℓ=2πa/k，段上 w = bump * 相位
    for trial in range(200):
        a=rng.uniform(0.05,0.999); ell=2*np.pi*a/k
        phase=rng.uniform(0,2*np.pi)
        w=np.zeros(N,complex)
        for j in range(k):
            s=(th-2*np.pi*j/k)%(2*np.pi)
            inside=s<ell
            x=s[inside]/ell
            prof=np.sin(np.pi*x)*(1+0.5*rng.normal()*np.sin(2*np.pi*x))
            ph=np.exp(1j*(phase+2*np.pi*j/k+rng.normal()*np.sin(np.pi*x)))
            w[inside]=prof*ph
        h=np.abs(w)
        wp=(np.roll(w,-1)-np.roll(w,1))/(2*dth)
        hp=(np.roll(h,-1)-np.roll(h,1))/(2*dth)
        lhs=np.sum(np.abs(wp)**2)*dth
        rhs=(1-2/k)*np.sum(hp**2)*dth+np.sum(h**2)*dth
        w_min=min(w_min,(lhs-rhs)/np.sum(h**2*dth))
    worst[k]=w_min
print("min over trials of (LHS-RHS)/∫|w|² :",{k:round(v,4) for k,v in worst.items()})
# 等號：w = e^{iθ}（圓盤特徵函數在每個圓周上的形狀）
w=np.exp(1j*th); h=np.abs(w)
print("equality case e^{iθ}:",np.sum(np.abs(ddth(w))**2)*dth-((1-2/3)*0+np.sum(h**2)*dth))
# 係數最佳性：w = e^{iθ}+t e^{i(1-k)θ} 使 j=-1 項取等號
for k in [3,4,6]:
    for t in [0.2,0.5]:
        w=np.exp(1j*th)+t*np.exp(1j*(1-k)*th)
        H=w*np.exp(-1j*th)
        lhs=np.sum(np.abs(ddth(w))**2)*dth
        rhsH=(1-2/k)*np.sum(np.abs(ddth(H))**2)*dth+np.sum(np.abs(H)**2)*dth
        print(f"k={k} t={t}: ∫|w_θ|² - [(1-2/k)∫|H_θ|²+∫|H|²] = {lhs-rhsH:.2e}")
