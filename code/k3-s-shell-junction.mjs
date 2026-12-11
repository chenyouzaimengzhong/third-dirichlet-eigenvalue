// Even traces, with angular measure d(phi)/pi on the positive half of the arc.
// The first cosine has its actual potential; its full orthogonal complement
// gets the third Dirichlet potential. No angular tail is set equal to zero.
const matrix = (rows, cols, entry) => Array.from({ length: rows }, (_, i) =>
  Array.from({ length: cols }, (_, k) => entry(i, k)));
const dot = (v, w) => v.reduce((s, x, i) => s + x * w[i], 0);

function gaussBand(left, right, n) {
  return Array.from({ length: n }, (_, i) => {
    let z = Math.cos(Math.PI * (i + 0.75) / (n + 0.5)), derivative;
    for (let iter = 0; iter < 12; iter++) {
      let previous = 1, current = z;
      for (let k = 2; k <= n; k++) {
        [previous, current] = [current, ((2*k-1)*z*current-(k-1)*previous)/k];
      }
      derivative = n * (previous - z * current) / (1 - z*z);
      const shift = current / derivative;
      z -= shift;
      if (Math.abs(shift) < 2e-15) break;
    }
    return { t: (left+right+(right-left)*z)/2, weight: (right-left)/((1-z*z)*derivative**2) };
  });
}

// Propagate the two fundamental solutions using fourth-order Runge-Kutta.
function radialBlock(x, width, q, m, ja, step) {
  const count = Math.ceil(width / step), h = width / count;
  const potential = (1 + 5*m*m/4) / (q*q);
  function advance(y, v, left, mid, right) {
    const k1 = left*y, v2 = v+h*k1/2, k2 = mid*(y+h*v/2);
    const v3 = v+h*k2/2, k3 = mid*(y+h*v2/2);
    const v4 = v+h*k3, k4 = right*(y+h*v3);
    return [y+h*(v+2*v2+2*v3+v4)/6, v+h*(k1+2*k2+2*k3+k4)/6];
  }
  let c=1, dc=0, s=0, ds=1;
  for (let i=0; i<count; i++) {
    const p = x+i*h;
    const [l, mid, r] = [p,p+h/2,p+h].map(t => potential-ja*ja*Math.exp(2*t));
    [c,dc] = advance(c,dc,l,mid,r);
    [s,ds] = advance(s,ds,l,mid,r);
  }
  return [c/s, -1/s, ds/s];
}

function cholesky(A) {
  const L = matrix(A.length, A.length, () => 0);
  for (let i=0; i<A.length; i++) {
    for (let j=0; j<=i; j++) {
      let s = A[i][j];
      for (let k=0; k<j; k++) s -= L[i][k]*L[j][k];
      if (i===j && !(s>0)) throw new Error("Nonpositive Schur pivot");
      L[i][j] = i===j ? Math.sqrt(s) : s/L[j][j];
    }
  }
  return L;
}

function forwardSolve(L, b) {
  const x = [];
  for (let i=0; i<b.length; i++) {
    let s = b[i];
    for (let k=0; k<i; k++) s -= L[i][k]*x[k];
    x.push(s/L[i][i]);
  }
  return x;
}

export function shellBound(layers, ja, mu, order, step) {
  let D = [], nodes = [], innerEdge = 0;
  const starts = layers.map(({width}) => { const x=innerEdge; innerEdge+=width; return x; });
  let complementCost = Infinity; // Unforced angular directions outside the quadrature span.
  for (let i=layers.length-1; i>=0; i--) {
    const {q,width} = layers[i], x = starts[i];
    const narrow = layers[i+1]?.q ?? 0;
    if (!(width>0 && q>=narrow && q>0 && q<1)) throw new Error("Expected nested partial arcs");
    if (!(Math.PI**2/width**2 + 2.25/q**2 > ja**2*Math.exp(2*(x+width)))) {
      throw new Error("Layer Dirichlet positivity test inconclusive");
    }
    if (q>narrow) nodes.push(...gaussBand(narrow,q,order));
    const n = nodes.length, k = D.length;
    const mode = nodes.map(({t,weight}) => Math.sqrt(2*weight/q)*Math.cos(Math.PI*t/(2*q)));
    const norm = Math.sqrt(dot(mode,mode));
    if (Math.abs(norm-1)>1e-10) throw new Error("Angular quadrature too coarse");
    const first = radialBlock(x,width,q,1,ja,step), tail = radialBlock(x,width,q,3,ja,step);
    const entry = (b,j,l) => (j===l ? tail[b] : 0) + (first[b]-tail[b])*mode[j]*mode[l]/(norm*norm);
    const A = matrix(n,n,(j,l)=>entry(0,j,l));
    if (k) {
      if (!(tail[2]+complementCost>0)) throw new Error("Nonpositive complement pivot");
      const L = cholesky(matrix(k,k,(j,l)=>entry(2,j,l)+D[j][l]));
      const rows = A.map((_,j)=>forwardSolve(L,Array.from({length:k},(_,l)=>entry(1,j,l))));
      D = matrix(n,n,(j,l)=>A[j][l]-dot(rows[j],rows[l]));
      complementCost = Math.min(tail[0],tail[0]-tail[1]**2/(tail[2]+complementCost));
    } else {
      D = A;
      complementCost = tail[0];
    }
  }
  if (!(mu+complementCost>0)) throw new Error("Nonpositive final complement");
  const H = D.map((row,j)=>row.map((v,l)=>v+(j===l ? mu : 0)));
  const z = forwardSolve(cholesky(H),nodes.map(({weight})=>Math.sqrt(weight)));
  return dot(z,z);
}
