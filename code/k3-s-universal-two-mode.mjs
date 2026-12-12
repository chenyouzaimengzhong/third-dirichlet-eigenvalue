// Universal two-mode test. All mathematical enclosures use BigInt.
// --refine increases precision and changes the subdivision.
import assert from "node:assert/strict";
const fine=process.argv.includes("--refine");
const S=1n<<(fine?128n:96n);
const floor=(x,y)=>x/y-(x<0n&&x%y!==0n?1n:0n);
const ceil=(x,y)=>-floor(-x,y);
function root(x){
 assert(x>=0n);
 if(x===0n)return 0n;
 let y=1n<<BigInt(Math.ceil(x.toString(2).length/2));
 while(true){
   const z=(y+x/y)/2n;
   if(z>=y){assert(y*y<=x&&(y+1n)**2n>x);return y;}
   y=z;
 }
}
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
function num(x){assert(Number.isSafeInteger(x*8));return BigInt(x*8)*(S/8n);}
const I=x=>[num(x),num(x)],one=I(1),zero=I(0);
const plus=(x,y)=>[x[0]+y[0],x[1]+y[1]];
const neg=x=>[-x[1],-x[0]];
const sub=(x,y)=>plus(x,neg(y));
function mul(x,y){
 const a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];
 return [floor(min(min(a,b),min(c,d)),S),ceil(max(max(a,b),max(c,d)),S)];
}
function sq(x){
 const a=x[0]**2n,b=x[1]**2n;
 return [x[0]<=0n&&x[1]>=0n?0n:min(a,b)/S,ceil(max(a,b),S)];
}
function div(x,y){
 assert(y[0]>0n);
 return mul(x,[S*S/y[1],ceil(S*S,y[0])]);
}
function sqrt(x){
 assert(x[0]>0n);
 return [root(x[0]*S),root(x[1]*S)+1n];
}
const c=(a,x)=>mul(I(a),x);
const rat=(a,b)=>div(I(a),I(b));
const nu=sqrt(I(6));
const aj=rat(141,10), jmax=rat(7341,500);
const gam=rat(7,50);
// Normalized Bessel series at squared argument z. 23/24 partial sums.
const cache=[new Map(),new Map()];
function series(m,z){
 const a=m?nu:one;
 let u=one,S=one,T=plus(a,I(.5));
 for(let i=1;i<=24;i++){
  u=div(mul(u,[z,z]),c(4*i,plus(I(i),a)));
  const v=mul(u,plus(I(2*i+.5),a));
  if(i===24){S=[S[0],(S[1]+u[1])];T=[T[0],(T[1]+v[1])];}
  else if(i%2){S=sub(S,u);T=sub(T,v);}
  else {S=plus(S,u);T=plus(T,v);}
 }
 return [S,T];
}
function value(m,z){
 if(!cache[m].has(z)){
  let [S,T]=series(m,z); cache[m].set(z,div(T,S));
 }
 return cache[m].get(z);
}
function bessel(m,z){return [value(m,z[1])[0],value(m,z[0])[1]];}
assert(series(0,jmax[0])[0][1]<0 && series(0,aj[1])[0][0]>0);
assert(series(1,24n*S)[0][0]>0);
assert(value(0,aj[0])[1]<-48n*S);
assert(value(1,24n*S)[1]<-5n*S);

// Certify a nonnegative polynomial on [0,infinity) via y=h/(1+h).
// For degree four Bernstein coefficients are a_i / binom(4,i).
function pos(A,depth=0){
 if(A[0]<0||A[A.length-1]<0)return false;
 if(A.every(x=>x>=0))return true;
 if(depth===14)return false;
 let B=A.slice(),n=B.length-1,left=[B[0]],right=[B[n]];
 for(let i=n;i>0;i--){
  for(let j=0;j<i;j++)B[j]=floor(B[j]+B[j+1],2n);
  left.push(B[0]);right.push(B[i-1]);
 }
 return left[n]>0n&&pos(left,depth+1)&&pos(right.reverse(),depth+1);
}
function cubic(A,B,C,D){
 return pos([A[0],floor(B[0],3n),floor(C[0],3n),num(D)]);
}
function quartic(A,B,C,D){
 return pos([A[0],floor(B[0],4n),floor(C[0],6n),floor(D[0],4n),num(2.25)]);
}
function high(j,d){
 const C=plus(rat(43,20),mul(rat(19,10),d));
 const L=c(3,sqrt(c(3,C))),u=div(j,L);
 const M=div(L,sub(I(2),u));
 const P=mul(sqrt(M),sub(one,u));
 const D=neg(div(c(2,mul(M,sqrt(M))),L));
 const Pd=neg(div(mul(rat(19,10),D),c(4,C)));
 return {P,D,Pd};
}
// z=J t^2, d=t/r. For the terminal strip s=1/sqrt(-A), h=y/s.
let detail;
function test(j,d,s=null,late=false){
 const d2=sq(d),d3=mul(d,d2),a=high(j,d);
 let disk=null,base=true;
 if(j[0]<=24n*d2[1]){
   const y=[j[0]*S/d2[1],d2[0]===0n?24n*S:min(24n*S,ceil(j[1]*S,d2[0]))];
   assert(y[0]<=y[1]);
   const P=mul(d,bessel(1,y));
   if(P[1]>=a.P[0])disk=P;
   if(P[0]>a.P[1] && j[1]<24n*d2[0])base=false;
   if(j[1]>=24n*d2[0] && a.P[0]<=-5n*d[0])return "cut";
 }
 let A,F0,scale=one,scale2=one,scale4=one;
 if(!s&&!late){
   A=bessel(0,j);
   // Full mean residual nonnegative by concavity of the disk DtN.
   F0=mul(sub(one,d),sub(plus(j,sq(A)),c(.75,plus(one,plus(d,d2)))));
   F0[0]=max(0n,F0[0]);
 }else{
   if(!s){const X=neg(bessel(0,j));s=sqrt(div(one,X));}
   scale=s;scale2=sq(s);scale4=sq(scale2);
   const F=plus(one,mul(gam,sub(one,d2)));
   // full mean residual / X^2, X=-A=s^-2. Factor out (1-d).
   const v=mul(gam,plus(one,d));
   const R=plus(mul(F,sub(one,mul(d,v))),
     sub(mul(scale4,sub(mul(plus(one,v),j),c(.75,plus(plus(one,v),plus(d,d2))))),
         c(2,mul(mul(v,d2),scale2))));
   if(R[0]<0)return "full";
   F0=mul(sub(one,d),R);F0[0]=max(F0[0],0n);
   A=neg(F); // scaled B
 }
 function branch(P,diskFlag){
   let high0,high1;
   if(diskFlag){
     high0=zero;high1=c(12,d2);
   }else{
     // H^6(d+h) = high0 + high1*h + 18d*h^2 + 6h^3
     const E=plus(j,sq(P));
     high0=sub(sub(mul(d,sub(c(5.75,d2),E)),a.D),mul(mul(a.Pd,d),sub(one,d2)));
     high1=plus(sub(c(17.75,d2),E),mul(a.Pd,d2));
     if(!cubic(high0,high1,c(18,d),6))return "high";
   }
   const H0=sub(high0,c(3.75,d3)),H1=sub(high1,c(11.25,d2));
   // B1 times s^2 on the terminal strip
   let B1=sub(mul(plus(sub(c(6.5,d2),j),sq(P)),scale2),c(2,mul(P,A)));
   if(s)B1=plus(B1,c(2,mul(gam,d3)));
   if(s && d[1]*25n<=2n*S && cubic(H0,H1,c(6.75,d),2.25)){
     // E_B * s^4 at h=y/s has linear coefficient s*B1 and cubic coefficient 2.25*s.
     // Check it instead after division by s, bounding its constant term below by F0/max(s).
     if(cubic(div(F0,[s[1],s[1]]),B1,mul(c(6.75,d),s),2.25))return "";
   }
   const unscaled=s&&s[0]*1000n>S;
   let R0=F0,m1=scale,m2=scale2,m4=scale4;
   if(unscaled){
    R0=div(F0,scale4);B1=div(B1,scale2);
    m1=m2=m4=one;
   }
   for(const n of [.75,1]){
     const C0=mul(d,plus(c(n,R0),mul(plus(c(1-n,high0),c(5*n-3.75,d3)),m4)));
     const C1=mul(plus(mul(plus(H0,c(1-n,mul(d,H1))),m2),c(n,mul(d,B1))),m1);
     const C2=mul(plus(H1,c(6.75,d2)),m2);
     const C3=c(9,mul(d,m1));
     if(!quartic(C0,C1,C2,C3)){
       detail={P,A,n,C0,C1,C2,C3,high0,high1,B1};
       return (diskFlag?"disk":"base")+n;
     }
   }
   return "";
 }
 return (base&&branch(a.P,false))||(disk&&branch(disk,true))||"";
}
function certify(tail,late=false){
 let leaves=0,calls=0,depth=0;
 const count={};
 function rec(j,d,s,l){
  const err=test(j,d,s,late);calls++;
  if(!err){leaves++;depth=Math.max(depth,l);return;}
  count[err]=(count[err]??0)+1;
  if(l>90||calls>2e6){
   console.log({err,j,d,s,l,calls,count,detail});throw Error("not certified");
  }
  const widths=[(j[1]-j[0])/14n,(d[1]-d[0])*(fine?6n:5n)/5n,s?(d[1]*10n<3n*S?3n:50n)*(s[1]-s[0])/50n:0n];
  const idx=widths.indexOf(widths.reduce(max));
  const args=[j,d,s];const [a,b]=args[idx],m=(a+b)/2n;
  assert(a<m&&m<b);
  args[idx]=[a,m];rec(...args,l+1);args[idx]=[m,b];rec(...args,l+1);
 }
 const br=rat(146,10);
 assert(value(0,br[0])[1]<-300n*S);
 rec(tail?[br[0],jmax[1]]:late?[aj[0],br[1]]:[0n,aj[1]],[0n,S],tail?[0n,S/16n]:null,0);
 console.log({tail,late,leaves,calls,depth,count});
}

certify(false);certify(false,true);certify(true);
