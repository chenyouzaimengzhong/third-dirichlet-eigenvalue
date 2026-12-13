// Numerical cross-check only. Fourier-Bessel boundary collocation in each parity.
import assert from 'node:assert/strict';
const {cos,sin,PI,abs,hypot}=Math;
const j=3.8317059702075125;
function J(n,x){
 let t=1; for(let i=1;i<=n;i++)t*=x/(2*i);
 let y=t;
 for(let i=1;i<34;i++){t*=-x*x/(4*i*(n+i));y+=t;if(abs(t)<abs(y)*1e-18)break;}
 return y;
}
const radius=(e,b,x)=>1+e*(cos(3*x)+cos(5*x))+b*cos(2*x);
const outer=(n,x,odd)=>odd?sin(n*x):cos(n*x);
function solve(A){
 const n=A.length;
 for(let i=0;i<n;i++){
   let p=i;
   for(let k=i+1;k<n;k++)if(abs(A[k][i])>abs(A[p][i]))p=k;
   [A[i],A[p]]=[A[p],A[i]];
   const d=A[i][i];assert(abs(d)>1e-10);
   for(let k=i;k<=n;k++)A[i][k]/=d;
   for(let r=0;r<n;r++)if(i!==r){
     const a=A[r][i];for(let k=i;k<=n;k++)A[r][k]-=a*A[i][k];
   }
 }
 return A.map(row=>row[n]);
}
function mode(e,b,k,N,odd){
 // Project the boundary residual onto Fourier modes <=N; leave mode 1 free.
 const modes=Array.from({length:N+1},(_,i)=>i).filter(i=>i!==1&&(!odd||i!==0));
 const ns=modes.concat(1), m=ns.length, count=8*N;
 const A=Array.from({length:m},()=>Array(m).fill(0));
 for(let l=0;l<count;l++){
   const t=2*PI*l/count,R=radius(e,b,t),basis=ns.map(n=>outer(n,t,odd));
   for(let i=0;i<m;i++){
     const n=ns[i],z=(n===1?-1:1)*basis[i]*J(n,k*R)/(n===1?1:J(n,k));
     for(let r=0;r<m;r++)A[r][i]+=z*basis[r]/count;
   }
 }
 const c=solve(A.slice(0,-1)), co=Array(N+1).fill(0);co[1]=1;
 modes.forEach((n,i)=>co[n]=c[i]/J(n,k));
 const residual=A[m-1].reduce((v,z,i)=>v+(i===m-1?-1:c[i])*z,0);
 return {co,residual};
}
function eigenpair(e,N){
 let b=0,k=j;
 const residual=(x,y)=>[false,true].map(odd=>mode(e,x,y,N,odd).residual);
 for(let l=0;l<6;l++){
   const [r,s]=residual(b,k),h=1e-6;
   if(hypot(r,s)<2e-15)break;
   const [X,Y]=residual(b+h,k),[U,V]=residual(b,k+h);
   const a=(X-r)/h,c=(Y-s)/h,d=(U-r)/h,f=(V-s)/h,det=a*f-c*d;
   b+=(d*s-f*r)/det;k+=(c*r-a*s)/det;
 }
 const modes=[false,true].map(odd=>mode(e,b,k,N,odd).co);
 const value=(i,r,t)=>modes[i].reduce((v,z,n)=>v+z*J(n,k*r)*outer(n,t,i),0);
 let boundary=0,M=[0,0],nt=16*N,nr=160;
 for(let l=0;l<nt;l++){
   const t=(l+.37)*2*PI/nt,R=radius(e,b,t);
   for(let i=0;i<2;i++){
     boundary=Math.max(boundary,abs(value(i,R,t)));
     for(let h=1;h<=nr;h++){
       const r=R*h/nr;
       M[i]+=2*PI/nt*R/(3*nr)*(h===nr?1:h%2?4:2)*r*value(i,r,t)**2;
     }
   }
 }
 let x=0;
 for(let i=0;i<6;i++)x-=value(0,x,0)/(k/2);
 const dx=1e-7;
 const u=(value(0,x+dx,0)-value(0,x-dx,0))/(2*dx*Math.sqrt(M[0]));
 const v=value(1,hypot(x,dx),Math.atan2(dx,x))/(dx*Math.sqrt(M[1]));
 const K=(M[0]-M[1])/(PI*J(0,j)**2/2*e*e);
 const deficit=5/9*(u-v)**2/(u*u+v*v)/e**4;
 return {N,e,b,k,x,K,deficit,boundary};
}
const y=24/(j*j)-1,K=j*j-4*(8*y-4)/(y*y);
console.log({K,limit:5*K*K/72,tip:5/(2*PI*PI)});
for(const N of [22,36])for(const e of [.02,.01,.005])console.log(eigenpair(e,N));
