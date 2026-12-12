// M50 viewer core (adapted from hyp/M42 m42_viewer_core.js): the CORE interface of E93's live page (init, mapData, fate, newton, coeffs, Grel,
// cabs, csub), backed by E96 pern_math.js (PM.fate) and ../js/m50_core.js (M50.mapYX, the merge map).
// Chart (projection m, rule R2 with PP44's minimal monic fibre): s = A + B, y' = 1/(s - 3/2), x' = 16 M(s) A y'^4, M(s) = s (s^2 + s + 1).
// For fixed y' (so fixed s) A is a root of the cubic G(A) = F_{5,0}(A, s - A). The exact x' is computed by Newton's method in A on G
// (G' = F_A - F_B), evaluated term by term in double-double arithmetic, started from the chart's A = x'/(16 M(s) y'^4).
var CORE = (function () {
  var cm = PM.cmul, ca = PM.cadd, cs = PM.csub, cdv = PM.cdiv, cab = PM.cabs;
  var GT = [[1,5,1],[2,5,0],[5,4,2],[17,4,1],[12,4,0],[11,3,3],[49,3,2],[60,3,1],[22,3,0],[13,2,4],[66,2,3],[104,2,2],[63,2,1],[12,2,0],[8,1,5],[43,1,4],[77,1,3],[59,1,2],[19,1,1],[2,1,0],[2,0,6],[11,0,5],[21,0,4],[18,0,3],[7,0,2],[1,0,1]];   // F_{5,0}: [coef, i, j] for A^i B^j (cells/F_5_0_0.txt)
  var SPL = 134217729;
  function twoSum(a, b) { var s = a + b, bb = s - a; return [s, (a - (s - bb)) + (b - bb)]; }
  function split(a) { var t = SPL*a, hi = t - (t - a); return [hi, a - hi]; }
  function twoProd(a, b) { var p = a*b, A = split(a), B = split(b); return [p, ((A[0]*B[0] - p) + A[0]*B[1] + A[1]*B[0]) + A[1]*B[1]]; }
  function ddAdd(x, y) { var s = twoSum(x[0], y[0]), e = s[1] + x[1] + y[1]; return twoSum(s[0], e); }
  function ddMul(x, y) { var p = twoProd(x[0], y[0]); p[1] += x[0]*y[1] + x[1]*y[0]; return twoSum(p[0], p[1]); }
  function ddNeg(x) { return [-x[0], -x[1]]; }
  function ddDiv(x, y) { var q1 = x[0]/y[0], r = ddAdd(x, ddNeg(ddMul(y, [q1, 0]))), q2 = r[0]/y[0]; r = ddAdd(r, ddNeg(ddMul(y, [q2, 0]))); var q3 = r[0]/y[0]; return ddAdd(ddAdd([q1, 0], [q2, 0]), [q3, 0]); }
  function D(v) { return [v, 0]; }
  function zAdd(z, w) { return [ddAdd(z[0], w[0]), ddAdd(z[1], w[1])]; }
  function zSub(z, w) { return [ddAdd(z[0], ddNeg(w[0])), ddAdd(z[1], ddNeg(w[1]))]; }
  function zMul(z, w) { return [ddAdd(ddMul(z[0], w[0]), ddNeg(ddMul(z[1], w[1]))), ddAdd(ddMul(z[0], w[1]), ddMul(z[1], w[0]))]; }
  function zScale(z, c) { return [ddMul(z[0], D(c)), ddMul(z[1], D(c))]; }
  function zDiv(z, w) { var den = ddAdd(ddMul(w[0], w[0]), ddMul(w[1], w[1])), n = zMul(z, [w[0], ddNeg(w[1])]); return [ddDiv(n[0], den), ddDiv(n[1], den)]; }
  function zOf(c) { return [D(c[0]), D(c[1])]; }
  function zTo(z) { return [z[0][0] + z[0][1], z[1][0] + z[1][1]]; }
  function fDD(a, b) {   // F(a, b) and dF/da - dF/db (= dG/dA along B = s - A), double-double, term by term
    var g = zOf([0, 0]), dg = zOf([0, 0]), ap = [zOf([1, 0])], bp = [zOf([1, 0])];
    for (var k = 1; k <= 6; k++) { ap.push(zMul(ap[k - 1], a)); bp.push(zMul(bp[k - 1], b)); }
    GT.forEach(function (t) { var c = t[0], i = t[1], j = t[2]; g = zAdd(g, zScale(zMul(ap[i], bp[j]), c));
      if (i > 0) dg = zAdd(dg, zScale(zMul(ap[i - 1], bp[j]), c*i)); if (j > 0) dg = zSub(dg, zScale(zMul(ap[i], bp[j - 1]), c*j)); });
    return [g, dg];
  }
  function sOf(y) { return ca([1.5, 0], cdv([1, 0], y)); }
  function scaleOf(y) { var s = sOf(y), y2 = cm(y, y); return cm(cm([16, 0], cm(s, ca(ca(cm(s, s), s), [1, 0]))), cm(y2, y2)); }   // x' = scale * A
  // 'newton' kept as the name E93's page calls: [x' of the Newton root from the chart value, iterations (-1: no convergence), |A moved|/|A|]
  function newton(x, q) {
    var y = q.y, sc = scaleOf(y), s = sOf(y), a0 = cdv(x, sc), a = zOf(a0), sz = zOf(s), it;
    for (it = 0; it < 60; it++) { var h = fDD(a, zSub(sz, a)), d = zDiv(h[0], h[1]); a = zSub(a, d); if (cab(zTo(d)) <= 1e-26*(1 + cab(zTo(a)))) break; }
    if (it >= 60) it = -1;
    var af = zTo(a); return [cm(sc, af), it, cab(cs(af, a0))/(1e-300 + cab(a0))];
  }
  function coeffsY(y) { return { y: y }; }
  function Grel(a, b) {
    var s = [0, 0], tot = 0; GT.forEach(function (t) { var v = [t[0], 0]; for (var i = 0; i < t[1]; i++) v = cm(v, a); for (var j = 0; j < t[2]; j++) v = cm(v, b); s = ca(s, v); tot += cab(v); });
    return cab(s)/tot; }
  return { init: function () {}, mapData: function (x, y) { return M50.mapYX(y, x); }, fate: function (M, z, it, d, tol) { return PM.fate(M, z, it, d, tol); },
           newton: newton, coeffs: coeffsY, Grel: Grel, cabs: PM.cabs, csub: PM.csub };
})();
if (typeof module !== 'undefined') module.exports = CORE;
