// Floating point illustration only. Does not enter the integer certificate.
function example(N) {
  const a=0.85;
  function mu(nu) {
    let s=1,d=nu,c=1;
    for(let i=1;i<=24;i++){
      c*=-((3.8317059702075125*a)**2)/(4*i*(nu+i));
      s+=c; d+=(nu+2*i)*c;
    }
    return d/s;
  }
  const m=mu(Math.sqrt(6));
  let y=[1,m,0,0], t=a, r=a;
  const add=(u,v,h)=>u.map((z,i)=>z+h*v[i]);
  for(const [b,q] of [[.87,.6],[.98,.99],[1,.6]]){
    const R=Math.sqrt(r*r+(b*b-t*t)/q), h=Math.log(R/r)/N;
    const rhs=(x,[w,z])=>[z,(2.25/q**2-(3.8317059702075125*r*Math.exp(x))**2)*w,q/w**2,.6/w**2];
    for(let i=0;i<N;i++){
      const x=i*h,f=rhs(x,y),g=rhs(x+h/2,add(y,f,h/2)),u=rhs(x+h/2,add(y,g,h/2)),v=rhs(x+h,add(y,u,h));
      y=y.map((z,j)=>z+h*(f[j]+2*g[j]+2*u[j]+v[j])/6);
    }
    t=b;r=R;
  }
  console.log({N,B0:(m-mu(1))*y[2],Bstar:(m-mu(1))*y[3]});
}
example(1024);
example(4096);
