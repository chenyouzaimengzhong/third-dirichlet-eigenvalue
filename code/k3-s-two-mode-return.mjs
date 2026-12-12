// Floating point illustration only. The uniform argument is checked separately.
const J=14.681970642123895;
function mu(r,nu){
  let s=1,d=nu,c=1;
  for(let i=1;i<=28;i++){
    c*=-J*r*r/(4*i*(nu+i));
    s+=c; d+=(nu+2*i)*c;
  }
  return d/s;
}
// State is (reference W, W_x, active Y, Y_x, high V, V_x).
// The variables are for h in x=log r, not sqrt(r)h.
function run(t,layers,n){
  let H=mu(t,Math.sqrt(6)),B=mu(t,1),y=t*t;
  const result=[];
  for(const [end,q] of layers){
    const next=y+(end*end-t*t)/q;
    const L=Math.log(next/y)/2,dt=L/n;
    const low=q===1 ? 1 : 2.25/q**2, high=q===1 ? 6 : low;
    let u=[1,H,1,H-q*(H-B),1,H];
    function rhs(x,[w,v,m,l,a,b]){
      const V=J*y*Math.exp(2*x);
      return [v,(low-V)*w,l,(low-V)*m,b,(high-V)*a];
    }
    const add=(u,f,h)=>u.map((v,i)=>v+h*f[i]);
    for(let j=0;j<n;j++){
      const x=j*dt,f=rhs(x,u),g=rhs(x+dt/2,add(u,f,dt/2));
      const k=rhs(x+dt/2,add(u,g,dt/2)),z=rhs(x+dt,add(u,k,dt));
      u=u.map((v,i)=>v+dt*(f[i]+2*g[i]+2*k[i]+z[i])/6);
      if(!(u[0]>0 && u[2]>0 && u[4]>0))throw Error("sampled zero");
    }
    const [w,,m,l,a,b]=u;
    H=b/a;
    B=H-(H-l/m)/q;
    result.push({end,q,H,B,active:l/m,ratio:1-m/w});
    t=end;y=next;
  }
  return result;
}
for(const [t,layers] of [
  [.4,[[.65,.5],[.9,1],[1,.33]]],
  [.4,[[.65,.5],[.9,1],[1,1/3]]],
  [.7,[[.8,.9],[.85,1],[1,.5]]],
]){
  const coarse=run(t,layers,1024),fine=run(t,layers,4096);
  const diff=Math.max(...fine.flatMap((row,i)=>Object.keys(row).map(k=>Math.abs(row[k]-coarse[i][k]))));
  console.log({t,diff}); console.table(fine);
}
