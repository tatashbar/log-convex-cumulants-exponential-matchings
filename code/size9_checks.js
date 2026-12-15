// size9_checks.js -- exact checks for the size-nine tail argument (k = 9).
// Run: node size9_checks.js   (Node.js, no packages; size9_model.js must be in the same folder).
// All arithmetic is exact (BigInt). Coordinates: z = t/R, R = mn/9; in the two-parameter numerator the
// two exponents belong to 1/m and 1/n (the numerator is symmetric, checked below); in the edge numerator
// (m = 9) the first exponent belongs to x = 1/n.
//  (a) axis identity: P(z;0,y) = prod_{i,j>=0, i+j<=7} (9(1-jy) - (8-i-j) z), and its edge form at y = 1/9;
//  (b) constant term: P(0;x,y) = K prod_{i=1..7} (1-ix)^(8-i) (1-iy)^(8-i) with K > 0, same on the edge;
//      signs of the edge numerator at x = 0 at z = 0, 283/256, 314/256 (all positive);
//  (c) reciprocal poles pi_ij = (9-i-j)/(9(1-ix)(1-jy)), i+j<9: values at the corners of the parameter sets;
//      with the monotonicity in x and y (each pi_ij is nondecreasing in x and y on [0,1/9)) this gives
//      pi <= 1 everywhere, exactly nine equal to 1 on the edge, exactly one in the bulk.
const t0 = Date.now();
const path = require('path');
const { bulk, edge } = require(path.join(__dirname, 'size9_model.js'));
const fail = (msg) => { console.log('FAILED: ' + msg); process.exit(1); };

// polynomials in two variables (u, z) as Map key u*1000+z -> BigInt
const add = (a, b) => { const r = new Map(a); for (const [k, v] of b) { const s = (r.get(k) || 0n) + v; if (s) r.set(k, s); else r.delete(k); } return r; };
const mul = (a, b) => { const r = new Map(); for (const [k, v] of a) for (const [l, w] of b) { const s = k + l, q = (r.get(s) || 0n) + v * w; if (q) r.set(s, q); else r.delete(s); } return r; };
const eq = (a, b) => a.size === b.size && [...a].every(([k, v]) => b.get(k) === v);
const scal = (a, c) => new Map([...a].map(([k, v]) => [k, v * c]));

// symmetry of the two-parameter numerator
{
  const D = new Map(bulk.map(([a, b, z, c]) => [a + ',' + b + ',' + z, BigInt(c)]));
  for (const [a, b, z, c] of bulk) if (D.get(b + ',' + a + ',' + z) !== BigInt(c)) fail('symmetry');
  console.log(`(0) numerators: two-parameter ${bulk.length} terms, symmetric in its two coordinates; edge ${edge.length} terms`);
}

// (a) axis identity
{
  let prodB = new Map([[0, 1n]]), prodE = new Map([[0, 1n]]);
  for (let i = 0; i <= 7; i++) for (let j = 0; j <= 7 - i; j++) {
    // 9 - 9j*y - (8-i-j) z ; key y-exponent*1000 + z-exponent
    prodB = mul(prodB, new Map([[0, 9n], [1000, BigInt(-9 * j)], [1, BigInt(-(8 - i - j))]].filter(([, v]) => v !== 0n)));
    prodE = mul(prodE, new Map([[0, BigInt(9 - j)], [1, BigInt(-(8 - i - j))]].filter(([, v]) => v !== 0n)));
  }
  let PB = new Map(), PE = new Map();
  for (const [a, b, z, c] of bulk) if (a === 0) PB = add(PB, new Map([[b * 1000 + z, BigInt(c)]]));
  for (const [a, b, z, c] of edge) if (a === 0) PE = add(PE, new Map([[z, BigInt(c)]]));
  if (!eq(PB, prodB)) fail('axis identity, two-parameter numerator');
  if (!eq(PE, prodE)) fail('axis identity, edge numerator');
  console.log('(a) axis identity: P(z;0,y) = prod_{i+j<=7} (9(1-jy)-(8-i-j)z) exactly (constant 1), ' + PB.size + ' coefficients; edge P(z;0) = prod ((9-j)-(8-i-j)z), ' + PE.size + ' coefficients');
}

// (b) constant term and edge signs at x = 0
{
  let G = new Map([[0, 1n]]); // prod (1-ix)^(8-i) (1-iy)^(8-i), key x-exp*1000 + y-exp
  let Gx = new Map([[0, 1n]]);
  for (let i = 1; i <= 7; i++) for (let e = 0; e < 8 - i; e++) {
    G = mul(mul(G, new Map([[0, 1n], [1000, BigInt(-i)]])), new Map([[0, 1n], [1, BigInt(-i)]]));
    Gx = mul(Gx, new Map([[0, 1n], [1, BigInt(-i)]]));
  }
  let C = new Map(), Ce = new Map();
  for (const [a, b, z, c] of bulk) if (z === 0) C = add(C, new Map([[a * 1000 + b, BigInt(c)]]));
  for (const [a, b, z, c] of edge) if (z === 0) Ce = add(Ce, new Map([[a, BigInt(c)]]));
  const K = C.get(0), Ke = Ce.get(0);
  if (!(K > 0n) || !(Ke > 0n)) fail('constant term sign');
  if (!eq(C, scal(G, K))) fail('constant term product formula, two-parameter');
  if (!eq(Ce, scal(Gx, Ke))) fail('constant term product formula, edge');
  console.log(`(b) constant term: P(0;x,y) = K prod_{i=1..7} (1-ix)^(8-i)(1-iy)^(8-i), K = ${K} > 0; edge P(0;x) = ${Ke} prod (1-ix)^(8-i); positive for 0 <= x,y < 1/7`);
  // signs of the edge numerator at x = 0: evaluate sum_z c_z * Z^z with Z = A/256, scaled by 256^36
  const sgnAt = (A) => { let s = 0n; for (const [a, b, z, c] of edge) if (a === 0) s += BigInt(c) * BigInt(A) ** BigInt(z) * 256n ** BigInt(36 - z); return s > 0n ? '+' : s < 0n ? '-' : '0'; };
  const sg = [0, 283, 314].map(sgnAt);
  if (sg.join('') !== '+++') fail('edge signs at x = 0: ' + sg.join(''));
  console.log('(b) edge numerator at x = 0: signs at z = 0, 283/256, 314/256 are ' + sg.join(', '));
}

// (c) reciprocal poles at the corners
{
  const poles = (N, M) => { const r = []; for (let i = 0; i < 9; i++) for (let j = 0; j < 9 - i; j++) r.push([i, j, BigInt((9 - i - j) * N * M), BigInt(9 * (N - i) * (M - j))]); return r; };
  // corners: (x,y) = (1/N, 1/M)
  for (const [N, M, name, units] of [[64, 9, 'edge corner x=1/64, y=1/9', 9], [64, 10, 'bulk corner x=1/64, y=1/10', 1], [10, 64, 'bulk corner x=1/10, y=1/64', 1]]) {
    const P = poles(N, M);
    if (P.length !== 45) fail('pole count');
    if (P.some(([, , a, b]) => a > b)) fail('pole above 1 at ' + name);
    const one = P.filter(([, , a, b]) => a === b);
    if (one.length !== units) fail('unit poles at ' + name);
    if (units === 9 && one.some(([i]) => i !== 0)) fail('edge unit poles');
    if (units === 1 && !(one[0][0] === 0 && one[0][1] === 0)) fail('bulk unit pole');
    console.log(`(c) ${name}: all 45 reciprocal poles <= 1, exactly ${units} equal to 1 (${units === 9 ? 'i = 0' : 'i = j = 0'})`);
  }
  // pi_0j = (9-j)/(9(1-j/9)) = 1 identically on y = 1/9; pi_00 = 1 identically
  console.log('(c) with monotonicity in x and y: on the edge exactly nine reciprocal poles equal 1 and all are <= 1; in the bulk exactly one equals 1 and all are <= 1');
}
console.log(`size9 checks: all passed (${((Date.now() - t0) / 1000).toFixed(1)} s including the numerator construction)`);
