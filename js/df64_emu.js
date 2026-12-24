// df64_emu.js: a JS emulation of df64.glsl, operation for operation, with Math.fround after every float32 operation
// (the guard G is the identity here: it only stops compiler rewrites). For the T5.3 F1 fidelity check and the
// Amendment 9a range log. Real df64 = [hi, lo]; complex df64 = [re.hi, re.lo, im.hi, im.lo], as in df64.glsl.
// Assumes IEEE float32 with round-to-nearest for + - * / and sqrt, and no fma contraction (the guard forbids it).
// Range recorder: every df64 value an add/mul/div/sqrt produces is passed to REC (|hi|), when REC is set.
'use strict';
const f = Math.fround;
const R = { on: false, min: Infinity, max: 0, zeros: 0, below: 0, above: 0, n: 0 };
function rec(v) {
  if (!R.on) return v;
  const a = Math.abs(v[0]); R.n++;
  if (a === 0) R.zeros++;
  else { if (a < R.min) R.min = a; if (a > R.max) R.max = a; if (a < 1e-24) R.below++; if (a >= 1e34) R.above++; }
  return v;
}
function recReset() { R.min = Infinity; R.max = 0; R.zeros = 0; R.below = 0; R.above = 0; R.n = 0; }

function two_sum(a, b) { const s = f(a + b), bb = f(s - a), t = f(s - bb); return [s, f(f(a - t) + f(b - bb))]; }
function quick_two_sum(a, b) { const s = f(a + b); return [s, f(b - f(s - a))]; }
function split(a) { const c = f(4097 * a), hi = f(c - f(c - a)); return [hi, f(a - hi)]; }
function two_prod(a, b) {
  const p = f(a * b), sa = split(a), sb = split(b);
  return [p, f(f(f(f(f(sa[0] * sb[0]) - p) + f(sa[0] * sb[1])) + f(sa[1] * sb[0])) + f(sa[1] * sb[1]))];
}
function add_(a, b) {
  let s = two_sum(a[0], b[0]); const t = two_sum(a[1], b[1]);
  s = [s[0], f(s[1] + t[0])]; s = quick_two_sum(s[0], s[1]);
  s = [s[0], f(s[1] + t[1])]; return quick_two_sum(s[0], s[1]);
}
const add = (a, b) => rec(add_(a, b));
const sub = (a, b) => rec(add_(a, [-b[0], -b[1]]));
function mul_(a, b) { const p = two_prod(a[0], b[0]); return quick_two_sum(p[0], f(p[1] + f(f(a[0] * b[1]) + f(a[1] * b[0])))); }
const mul = (a, b) => rec(mul_(a, b));
function div(a, b) {
  const q1 = f(a[0] / b[0]);
  let rem = add_(a, neg(mul_(b, [q1, 0])));
  const q2 = f(rem[0] / b[0]);
  rem = add_(rem, neg(mul_(b, [q2, 0])));
  const q3 = f(rem[0] / b[0]);
  return rec(add_(quick_two_sum(q1, q2), [q3, 0]));
}
function neg(a) { return [-a[0], -a[1]]; }
function sqrt(a) {
  if (a[0] < 0) return rec([NaN, 0]);
  if (a[0] === 0) return rec([0, 0]);
  const x = f(1 / f(Math.sqrt(a[0]))), ax = f(a[0] * x);
  const d = add_(a, neg(two_prod(ax, ax)));
  return rec(quick_two_sum(ax, f(f(d[0] * x) * 0.5)));
}
const lt = (a, b) => a[0] < b[0] || (a[0] === b[0] && a[1] < b[1]);
const gt = (a, b) => a[0] > b[0] || (a[0] === b[0] && a[1] > b[1]);
const eq = (a, b) => a[0] === b[0] && a[1] === b[1];
// complex
const re = z => [z[0], z[1]], im = z => [z[2], z[3]], C = (r, i) => [r[0], r[1], i[0], i[1]];
const cadd = (a, b) => C(add(re(a), re(b)), add(im(a), im(b)));
const csub = (a, b) => C(sub(re(a), re(b)), sub(im(a), im(b)));
const cmul = (a, b) => C(sub(mul(re(a), re(b)), mul(im(a), im(b))), add(mul(re(a), im(b)), mul(im(a), re(b))));
const cabs2 = a => add(mul(re(a), re(a)), mul(im(a), im(a)));
function cdiv(a, b) {
  const d = cabs2(b);
  return C(div(add(mul(re(a), re(b)), mul(im(a), im(b))), d), div(sub(mul(im(a), re(b)), mul(re(a), im(b))), d));
}
function split64(x) { const hi = f(x); return [hi, f(x - hi)]; }
module.exports = { f, two_sum, quick_two_sum, split, two_prod, add, sub, mul, div, sqrt, lt, gt, eq, neg,
  cadd, csub, cmul, cabs2, cdiv, re, im, C, split64, R, rec, recReset };
