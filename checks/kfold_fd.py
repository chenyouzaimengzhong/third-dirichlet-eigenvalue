# k 重對稱區域上 λ1..λ5 × 面積（五點差分＋Richardson 外推），並判斷 λ3 的模態
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
TARGET=np.pi*3.8317059702075125**2; c0=np.pi*2.404825557695773**2
def eigs(mask,h,m=6):
    idx=-np.ones(mask.shape,int); P=np.argwhere(mask); idx[mask]=np.arange(len(P))
    rows=[];cols=[];vals=[]
    for d in [(1,0),(-1,0),(0,1),(0,-1)]:
        Q=P+np.array(d); ok=mask[Q[:,0],Q[:,1]]
        rows+=list(np.arange(len(P))[ok]); cols+=list(idx[Q[ok,0],Q[ok,1]]); vals+=[-1.0]*ok.sum()
    rows+=list(range(len(P))); cols+=list(range(len(P))); vals+=[4.0]*len(P)
    A=sp.csr_matrix((vals,(rows,cols)),shape=(len(P),len(P)))/h**2
    w,v=sla.eigsh(A,k=m,sigma=0,which='LM'); o=np.argsort(w); return w[o],v[:,o],P
def run(name,inside,k,L=2.2,ns=(240,340,480)):
    res=[]
    for n in ns:
        h=2*L/n; x=-L+h*np.arange(n+1); X,Y=np.meshgrid(x,x,indexing='ij')
        mask=inside(X,Y); mask[0,:]=mask[-1,:]=mask[:,0]=mask[:,-1]=False
        w,v,P=eigs(mask,h)
        # 面積用細網格估計
        hf=2*L/3000; xf=-L+hf*(np.arange(3000)+0.5); XF,YF=np.meshgrid(xf,xf,indexing='ij')
        area=inside(XF,YF).sum()*hf*hf
        res.append((h,w*area))
    # 一階 Richardson（階梯邊界誤差 ~ O(h)）
    (h1,a1),(h2,a2),(h3,a3)=res
    ext=a3+(a3-a2)*h3/(h2-h3)
    return ext,res[-1][1]
shapes=[]
for k,eps in [(3,0.15),(3,0.35),(3,0.6),(4,0.15),(4,0.35),(4,0.6),(6,0.3),(6,0.6)]:
    shapes.append((f"花瓣 r<1+{eps}cos{k}θ (k={k})",k,(lambda k,eps:(lambda X,Y: np.hypot(X,Y)<1+eps*np.cos(k*np.arctan2(Y,X))))(k,eps)))
def petals(k,R,rp,rc):
    def f(X,Y):
        m=np.hypot(X,Y)<rc
        for j in range(k):
            a=2*np.pi*j/k; m|=np.hypot(X-R*np.cos(a),Y-R*np.sin(a))<rp
        return m
    return f
shapes.append(("中心圓＋三個圓 (k=3)",3,petals(3,0.95,0.6,0.5)))
shapes.append(("中心小圓＋三個圓 (k=3)",3,petals(3,1.05,0.65,0.35)))
shapes.append(("中心圓＋四個圓 (k=4)",4,petals(4,1.0,0.55,0.55)))
print(f"目標 πj11² = {TARGET:.3f}, 3c0 = {3*c0:.2f}")
for name,k,f in shapes:
    ext,fine=run(name,f,k)
    print(f"{name:28s} λ1..λ5·|Ω| ≈ {np.round(ext[:5],2)}   λ3·|Ω|/πj11² = {ext[2]/TARGET:.3f}")
