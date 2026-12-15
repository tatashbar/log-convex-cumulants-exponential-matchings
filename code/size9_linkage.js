// size9_linkage.js -- exact linkage checks for the size-nine low-order programs.
//
// Run with Node.js from a directory that holds size9_edge.js, size9_bulk.js and size9_model.js.
// No packages, no input data. The three programs are not modified and not executed as a whole:
// this program reads the source text of size9_edge.js and size9_bulk.js, takes out the block that
// builds the symbolic numerator and the nested identity (from "const {ij,R}=(()=>{" to
// "return {ij,R};})();"), and evaluates that block with its return statement widened so that the
// numerator P0, the difference E0 = P0 - J, the Janson factors and the basis R are returned.
// size9_model.js is loaded with require(); it exports its two exact expansions.
//
// Checks, all in exact integer arithmetic:
//  (a) the numerator P0 built by size9_edge.js and by size9_bulk.js equals the model numerator of
//      size9_model.js term by term (15,283 terms), the model numerator is symmetric under exchange
//      of its two coordinates, and P0 specialised at the second coordinate 1/9 equals the
//      667-term edge expansion of size9_model.js;
//  (b) the degree bounds (asserted: y <= 57, z <= 35) under which the packed monomial code used inside the programs
//      (index = x*4096 + y*64 + z) is exact for every product formed in the identity check:
//      z-degree <= 35 and y-degree <= 57 in every term z^2 C_l prod_{h<l} L_h, and y, z degrees
//      of E0 below 64;
//  (c) the nested identity E0 = z^2 sum_l C_l/d_l prod_{h<l} L_h, recomputed here with an
//      unpacked monomial code (base 1000, all degrees asserted below 1000): E.size === 0.

const fs = require('fs');
const path = require('path');
const t0 = Date.now();
const fail = msg => { throw Error('size9 linkage FAILED: ' + msg); };

function generator(file) {
  const src = fs.readFileSync(path.join(process.cwd(), file), 'utf8');
  const a = src.indexOf('const {ij,R}=(()=>{'), endTok = 'return {ij,R};})();', b = src.indexOf(endTok);
  if (a < 0 || b < 0 || src.indexOf(endTok, b + 1) >= 0) fail('generator block not found uniquely in ' + file);
  const body = src.slice(a + 'const {ij,R}=(()=>{'.length, b) + 'return {ij,R,P0,E0,factors};';
  return new Function(body)();
}

// unpacked exact polynomials in x, y, z: key = x*1e6 + y*1e3 + z, every degree < 1000
const K = (x, y, z) => { if (x < 0 || y < 0 || z < 0 || x > 999 || y > 999 || z > 999) fail('degree range'); return x * 1e6 + y * 1e3 + z; };
const unpack = k => [Math.floor(k / 1e6), Math.floor(k / 1e3) % 1000, k % 1000];
function padd(P, Q, s = 1n) { const R = new Map(P); for (const [k, v] of Q) { const w = (R.get(k) || 0n) + s * v; if (w) R.set(k, w); else R.delete(k); } return R; }
function pmul(P, Q) {
  const R = new Map();
  for (const [i, v] of P) for (const [j, w] of Q) {
    const [a1, b1, c1] = unpack(i), [a2, b2, c2] = unpack(j), k = K(a1 + a2, b1 + b2, c1 + c2);
    const h = (R.get(k) || 0n) + v * w; if (h) R.set(k, h); else R.delete(k);
  }
  return R;
}
const fromPacked = P => { const R = new Map(); for (const [i, v] of P) { const z = i % 64, y = (i % 4096) >> 6, x = Math.floor(i / 4096); R.set(K(x, y, z), v); } return R; };
const gcd = (a, b) => { a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a; };

const { bulk: model, edge: modelEdge } = require(path.join(process.cwd(), 'size9_model.js'));
const keyOf = r => r[0] + ',' + r[1] + ',' + r[2];
const M = new Map(model.map(r => [keyOf(r), r[3]]));
if (M.size !== 15283) fail('model size');
const sym = model.every(r => M.get(r[1] + ',' + r[0] + ',' + r[2]) === r[3]);
if (!sym) fail('model numerator not symmetric');
console.log(`model: ${M.size} terms, symmetric under exchange of the two coordinates`);

for (const file of ['size9_edge.js', 'size9_bulk.js']) {
  const g = generator(file);
  // (a) linkage
  if (g.P0.length !== 15283) fail(file + ' P0 size ' + g.P0.length);
  for (const r of g.P0) if (M.get(keyOf(r)) !== r[3]) fail(file + ' P0 differs at ' + keyOf(r));
  const A = new Map(), B = new Map();
  for (const [x, y, z, v] of g.P0) { const q = x + 1000 * z; A.set(q, (A.get(q) ?? 0n) + BigInt(v) * 9n ** BigInt(28 - y)); }
  if (modelEdge.length !== 667) fail('model edge size');
  for (const [x, y, z, v] of modelEdge) B.set(x + 1000 * z, BigInt(v) * 9n ** 28n);
  for (const q of new Set([...A.keys(), ...B.keys()])) if ((A.get(q) ?? 0n) !== (B.get(q) ?? 0n)) fail(file + ' edge specialisation');
  console.log(`(a) ${file}: P0 equals the model numerator in all 15283 terms; specialisation at 1/9 equals the 667-term edge expansion`);

  // (b) degree bounds for the packed code inside the program
  const yDepFactor = g.factors.map(L => [...L.keys()].some(i => ((i % 4096) >> 6) > 0));
  let maxY = 0, maxZ = 0, maxX = 0;
  for (const [keep, rows] of g.R) {
    const yk = keep.filter(h => yDepFactor[h]).length;
    let cy = 0; for (const [i, j] of rows) { cy = Math.max(cy, j); maxX = Math.max(maxX, i + keep.length); }
    maxY = Math.max(maxY, cy + yk); maxZ = Math.max(maxZ, 2 + keep.length);
  }
  let e0y = 0, e0z = 0; for (const i of g.E0.keys()) { e0y = Math.max(e0y, (i % 4096) >> 6); e0z = Math.max(e0z, i % 64); }
  const P0y = Math.max(...g.P0.map(r => r[1])), P0z = Math.max(...g.P0.map(r => r[2]));
  if (!(maxY <= 57 && maxZ <= 35 && e0y < 64 && e0z < 64 && P0y < 64 && P0z < 64)) fail(file + ' degree bounds');
  if (g.R.length !== 34 || g.R.at(-1)[0].length !== 33 || g.factors.length !== 36) fail(file + ' basis shape');
  console.log(`(b) ${file}: 34 basis terms over the first 33 of 36 Janson factors; term degrees y <= ${maxY} (<= 57), z <= ${maxZ} (<= 35), x <= ${maxX}; E0 degrees y <= ${e0y}, z <= ${e0z}`);

  // (c) the identity, recomputed with unpacked monomials
  const F = g.factors.map(fromPacked), E0 = fromPacked(g.E0);
  const C0 = g.R.reduce((s, v) => { const d = BigInt(v[2]); return s / gcd(s, d) * d; }, 1n);
  let E = new Map([...E0].map(([k, v]) => [k, v * C0]));
  const prefix = [new Map([[K(0, 0, 0), 1n]])];
  for (let h = 0; h < 33; h++) prefix.push(pmul(prefix[h], F[h]));
  let J = prefix[33]; for (let h = 33; h < 36; h++) J = pmul(J, F[h]);
  const P = new Map(g.P0.map(([x, y, z, v]) => [K(x, y, z), BigInt(v)]));
  if (padd(padd(P, J, -1n), E0, -1n).size !== 0) fail(file + ' E0 != P0 - J');
  for (const [keep, rows, d] of g.R) {
    keep.forEach((h, i) => { if (h !== i) fail('basis order'); });
    const s = C0 / BigInt(d), C = new Map();
    for (const [i, j, v] of rows) C.set(K(i, j, 2), BigInt(v) * s);
    E = padd(E, pmul(C, prefix[keep.length]), -1n);
  }
  if (E.size !== 0) fail(file + ' nested identity');
  console.log(`(c) ${file}: E0 = P0 - J has ${E0.size} terms; E0 = z^2 sum_{l=0}^{33} C_l prod_{h<l} L_h holds exactly (E.size === 0)`);
}
console.log(`size9 linkage: all passed (${Math.round((Date.now() - t0) / 1000)} s)`);
