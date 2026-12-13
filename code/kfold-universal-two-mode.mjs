// Integer certificate for all finite orders K >= 3, including 4 and 5.
// The common radial inequalities are checked by the original interval kernel.
import assert from 'node:assert/strict';

// K=3+s. Polynomials in s have coefficients in ascending order.
function times(a,b) {
  const c=Array(a.length+b.length-1).fill(0n);
  a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));
  return c;
}
const K=[3n,1n],K2=times(K,K);
const angular=[K2[0]-4n,...K2.slice(1)];
const surplus=[angular[0]-5n,...angular.slice(1)];
assert.deepEqual(surplus,[0n,6n,1n]);
assert(surplus.every(x=>x>=0n));
// In units 4*q^2: Dirichlet bound K^2 and periodic bound
// 4 + (K^2-4)(4-4*n). Shared breakpoint n=3/4.
// Both affine comparisons on each side follow from the endpoints.
for (const j of [0n,3n,4n]) {
  const periodic=angular.map((v,i)=>(4n-j)*v+(i===0?4n:0n));
  const diff=periodic.map((v,i)=>v-K2[i]);
  assert.deepEqual(diff,angular.map(v=>v*(3n-j)));
  const bound=j<=3n?periodic:K2;
  assert.equal(bound[0],j===0n?24n:9n);
  assert(bound.slice(1).every(v=>v>=0n));
}
// Full circle n=1 has only the periodic bound 4. At n=0 it is >=24.
function evalAt(p,s){return p.reduceRight((x,c)=>s*x+c,0n);}
for(const k of [4n,5n]){
  const coefficient=evalAt(angular,k-3n);
  assert.equal(coefficient,k===4n?12n:21n);
  console.log('K, angular coefficient, gap over K=3:',k,coefficient,coefficient-5n);
}
// J0(sqrt(5)) >= 1-5/4+25/64-125/2304,
// J1(x)/(x/2) >= 1-x^2/8 >0 up to sqrt(5).
assert(2304n-5n*576n+25n*36n-125n>0n && 8n>5n);
assert(3n*5n*500n>7341n); // J < 7341/500 verified by the kernel.
console.log('Angular comparison and 3*j01^2 > 15: PASS');
await import('./k3-s-universal-two-mode.mjs');
console.log('Common radial certificate: PASS',process.argv.includes('--refine')?'128 bits':'96 bits');
