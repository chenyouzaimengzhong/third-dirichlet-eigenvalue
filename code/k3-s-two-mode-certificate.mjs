// Proof for a window of partial arcs followed by an arbitrary measurable tail.
// Floating point proposes slopes. Directed BigInt arithmetic checks each segment.
import assert from 'node:assert/strict';
const S=10n**15n;
const floor=(n,d)=>n/d-(n<0n && n%d!==0n ? 1n : 0n);
const ceil=(n,d)=>-floor(-n,d);
const max=(x,y)=>x>=y?x:y;
const real=x=>Number(x)/Number(S);
const nu=2449489n*S/1000000n;
assert(nu*nu<6n*S*S);
function series(a,order,J) { // a in hundredths, J scaled
  let lo=S,hi=S,sl=S,sh=S,dl=order;
  for(let i=1n;i<=19n;i++){
    const n=J*BigInt(a)**2n, d=40000n*i*(i*S+order);
    lo=floor(lo*n,d);hi=ceil(hi*n,d);
    const L=i%2n ? -hi : lo, U=i%2n ? -lo : hi;
    sl+=L;
    if(i<19n)sh+=U;
    dl+=floor((order+2n*i*S)*L,S);
  }
  return {sl,sh,dl};
}
function initial(a,order,J){
  const {sl,sh,dl}=series(a,order,J);
  assert(sl>0n && a>0 && a<100);
  const mu=floor(dl*S,dl<0n?sl:sh);
  return floor(100n*(mu+S/2n),BigInt(a));
}
assert(series(100,S,14682n*S/1000n).sh<0n);
assert(series(100,S,1468n*S/100n).sl>0n);

// Largest right side of the slope tests for a proposed interval.
function speed(t,J,a,b,H,c){
  const D=J+Math.max(a*a,b*b),C=c/(t*t);
  const u=Math.min(1,Math.sqrt(D/(3*C)));
  const K=2.25/(t*t);
  function large(e){
    const g=Math.max(0,H-e)**2,F=J+e*e+0.25/(t*t)-g;
    const v=Math.max(1,Math.sqrt(Math.max(0,F)/(3*K)));
    return g+v*(F-K*v*v);
  }
  return Math.max(u*(D-C*u*u),large(a),large(b));
}
function propose(N,j,J,h,b,partial){
  const t=j/N;let H=h,B=b;
  for(let i=0;i<10;i++){
    const ph=speed(t,J,h,H,H,2),pb=speed(t,J,b,B,H,partial?2:.75);
    H=h-(ph+1e-7*(1+ph))/N; B=b-(pb+1e-7*(1+pb))/N;
  }
  return [BigInt(Math.round(H*1e14))*10n,BigInt(Math.round(B*1e14))*10n];
}
// For k <= 1 check R >= D k - C k^3.
// For k >= 1 check R >= G + F k - K k^3.
function check(j,N,J,a,b,H,c4){
  const R=(a-b)*BigInt(N), top=S*BigInt(N)**2n,bot=4n*BigInt(j)**2n;
  const D=J+ceil(max(a*a,b*b),S), C=c4*top/bot;
  const K=9n*top/bot;
  assert(R>=0n);
  if(D>=3n*C) assert(R>=D-C);
  else assert(27n*C*R**2n>=4n*D**3n);
  for(const e of [a,b]){
    const G=max(0n,H-e)**2n/S;
    const F=J+ceil(e*e,S)+ceil(top,bot)-G;
    if(F<=3n*K) assert(R>=G+F-K);
    else assert(R>=G && 27n*K*(R-G)**2n>=4n*F**3n);
  }
}
const refine=process.argv.includes('--refine') ? 4 : 2;
// slack = [max downward shift at z in thousandths, bound on -b in tenths,
//          allowed t-length of full circles in the window in thousandths].
function verify(a,l,z,J1000,slack=null){
  const J=BigInt(J1000)*S/1000n;
  let h=initial(a,nu,J), b=initial(a,S,J);
  assert(h>=b && a<=l && l<z && z<=95);
  let cells=0,window;
  for(const [N0,start,end] of [[10000,a*100,9500],[100000,95000,99500],[1000000,995000,999500],[10000000,9995000,10000000]]){
    const N=N0*refine;
    for(let j=start*refine+1;j<=end*refine;j++){
      const partial=100*j>l*N && 100*j<=z*N;
      const [H,B]=propose(N,j,real(J),real(h),real(b),partial);
      assert(H>=B);
      check(j,N,J,h,H,H,8n);
      check(j,N,J,b,B,H,partial?8n:3n);
      h=H;b=B;cells++;
      if(100*j===z*N){
        window=[real(h),real(b)];
        if(slack){
          const [drop,M,length]=slack.map(BigInt);
          assert(h>=0n && 10n*b>=-M*S && drop>0n);
          // exp(C*(z-l)) <= (1-C*(z-l)/16)^(-16).
          const den=1600000n, x=(200n*M+drop)*BigInt(z-l);
          assert(x<den && length*12500n*den**16n<=drop*BigInt(l)**2n*(den-x)**16n);
          b-=drop*S/1000n;
        }
      }
    }
  }
  assert(window && b>-100000n*S);
  console.log({a,l,z,J1000,slack,cells,window,terminal:[real(h),real(b)]});
}
verify(40,40,65,14750);
verify(38,40,65,14682);
verify(40,45,70,14682);
verify(50,55,75,14682);
verify(70,70,80,14690);
verify(70,72,85,14682);
verify(80,80,90,14682);
verify(40,40,65,14682,[100,2,10]);
verify(50,50,75,14682,[200,20,12]);
verify(70,70,85,14682,[100,55,6]);

// Scalar angular-norm relaxation on the harder example.
// Mesh in y=r^2, t = .70, .80, .85, 1; q = 1, .90, 1, .50.
// Piecewise linear trial, V/y <= V/y_left, exact at y=0 with left trace zero.
// Upper pivots by monotone elimination, for a negative direction only.
function scalarTest(m=8n){
  const n=1200n*m, last=1553n*m;
  let pivot=0n,diag=0n,cross=0n;
  for(let i=0n;i<last;i++){
    const V=i<588n*m ? 9n : i<788n*m ? 25n : i<887n*m ? 9n : 81n; // 9 times V
    const stiff=2n*(2n*i+1n)*S;
    const mass=ceil(-1468n*S,300n*n);
    const pot=i===0n ? 0n : ceil(V*S,27n*i);
    const d=stiff+mass+pot;
    if(i>0n){
      let u=diag+d;
      if(i>1n){
        assert(pivot>0n && cross<0n);
        u-=cross*cross/(4n*pivot);
      }
      if(u<0n){
        console.log({scalarNegativeNode:Number(i),yDen:Number(n),pivotUpper:real(u)});
        return;
      }
      pivot=u;
    }
    diag=d+(i===0n ? S/2n : 0n);
    cross=-2n*stiff+mass+pot; // twice off-diagonal
  }
  assert.fail("No negative scalar direction found");
}
scalarTest();
