import numpy as np
from scipy.special import jv, jn_zeros
from scipy.integrate import quad
J=jn_zeros(1,2)[0]**2; Jp=jn_zeros(1,2)[1]**2; j=np.sqrt(J)
# (1) ∫ t² e² t dt = 1/3
n=quad(lambda t: jv(1,j*t)**2*t,0,1)[0]; m=quad(lambda t: t**2*jv(1,j*t)**2*t,0,1)[0]
print("(1) 二階矩 =",m/n,"  12/J =",12/J,"≥0.81?", 12/J>=0.81, "  (J'-J)/J =",(Jp-J)/J,"≥2.25?",(Jp-J)/J>=2.25)
# (2) a²/A_β + (100β/81) b(a)² ≤ 1
def b(a): return np.minimum(0.9*np.sqrt(1-a*a/2),4/3*np.sqrt(np.maximum(1-a*a,0)))
A=np.linspace(0,1,2001)[:,None]; B=np.linspace(1e-6,1,4001)[None,:]
Ab=1+2.25*(B-1/3)**2
lhs=A**2/Ab+(100*B/81)*b(A)**2
print("(2) max LHS =",lhs.max())
# (3) ∫_0^1 b > 11/14 > π/4
I=quad(lambda u: b(u),0,1,limit=200)[0]
print("(3) ∫b =",I," 11/14 =",11/14," π/4 =",np.pi/4)
# 整數證書
import math
N=48; s=0
for i in range(N+1):
    c1=math.isqrt(10**8*81*(2*N*N-i*i)//(200*N*N)); c2=math.isqrt(10**8*16*(N*N-i*i)//(9*N*N))
    # 確保最大整數滿足不等式
    while 200*N*N*(c1+1)**2<=10**8*81*(2*N*N-i*i): c1+=1
    while 200*N*N*c1**2>10**8*81*(2*N*N-i*i): c1-=1
    while 9*N*N*(c2+1)**2<=10**8*16*(N*N-i*i): c2+=1
    while 9*N*N*c2**2>10**8*16*(N*N-i*i): c2-=1
    c=min(c1,c2); s+= c if i in (0,N) else 2*c
print("    梯形和整數 =",s," 754644?",s==754644," 754644/960000 =",754644/960000)
# (4) 交點因式分解
import sympy as sp
be=sp.symbols('beta'); C=sp.Rational(1742,2471); Bc=1-C/2
expr=sp.expand(4*((1-Bc*be)*(1+sp.Rational(9,4)*(be-sp.Rational(1,3))**2)-C))
fac=sp.factor(expr); print("(4) 因式分解：",fac, "  判別式 =",sp.discriminant(9*Bc*be**2+(3*Bc-9)*be+5-4*C,be))
# 交點 C 是否為兩分支交點：0.81(1-x/2)=16/9(1-x)
x=sp.symbols('x'); print("    交點 a² =",sp.solve(sp.Rational(81,100)*(1-x/2)-sp.Rational(16,9)*(1-x),x))
