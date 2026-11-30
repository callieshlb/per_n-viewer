// PP26 (adapted from PP25 pp25_core.js and PP61 pp61_core.js): the PrePer_{2,6} map from a site-chart point (a, b), built exactly as E96 PM.ppMap
// (k = 2, n = 6): f(z) = 1 + b/z + a/z^2 (A = 1, B = b, C = a, D = 1, E = F = 0), omega' = -2a/b, w_0 = 0, w_1 = inf, w_2 = 1, w_j = f(w_(j-1));
// tail = w_0, w_1; marked = the landing cycle w_2 .. w_7; scale as PM.mapFrom. Dynamics: PM.fz, PM.fate (E96).
// Chart of the conformal model (projection m, PP26 REGISTRATION): y = 1/(s - 3/2), s = a + b, x' = 256 x y^8, x = M(s) a,
// M = s (s + 1)^2 (s^2 + 3s + 1)^2; so s = 3/2 + 1/y, a = x'/(256 y^8 M(s)), b = s - a.
var PM = (typeof module !== 'undefined') ? require('./pern_math.js') : window.PM;
var PP26 = (function () {
  var K = 2, N = 6;
  function mapAB(a, b) {
    var M = { n: N, k: K, A: [1, 0], B: b, C: a, D: [1, 0], E: [0, 0], F: [0, 0], a: a, b: b };
    M.omega = PM.cabs(b) === 0 ? null : PM.cdiv(PM.cmul([-2, 0], a), b);
    var w = [[0, 0], null, [1, 0]]; for (var j = 3; j < K + N; j++) w.push(PM.fz(M, w[j - 1]));
    M.tail = w.slice(0, K); M.marked = w.slice(K, K + N);
    M.scale = M.marked.map(function (p, j) { var m = 1; for (var i = 0; i < M.marked.length; i++) if (i !== j) m = Math.min(m, PM.chord(p, M.marked[i])); return m; });
    return M;
  }
  function Mof(s) { var s1 = PM.cadd(s, [1, 0]), q = PM.cadd(PM.cmul(s, PM.cadd(s, [3, 0])), [1, 0]); return PM.cmul(s, PM.cmul(PM.cmul(s1, s1), PM.cmul(q, q))); }
  function abFromYX(y, x) {
    var s = PM.cadd([1.5, 0], PM.cdiv([1, 0], y)), y2 = PM.cmul(y, y), y4 = PM.cmul(y2, y2), y8 = PM.cmul(y4, y4);
    var a = PM.cdiv(x, PM.cmul([256, 0], PM.cmul(y8, Mof(s)))); return [a, PM.csub(s, a)];
  }
  function mapYX(y, x) { var ab = abFromYX(y, x); return mapAB(ab[0], ab[1]); }
  return { mapAB: mapAB, mapYX: mapYX, abFromYX: abFromYX, Mof: Mof, K: K, N: N };
})();
if (typeof module !== 'undefined') module.exports = PP26;
