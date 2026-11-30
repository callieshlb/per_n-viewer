// PP53 (adapted from PP61 pp61_core.js): the PrePer_{5,3} map from a site-chart point (a, b), built exactly as E96 PM.ppMap does for
// (k = 5, n = 3): f(z) = 1 + b/z + a/z^2 (A = 1, B = b, C = a, D = 1, E = F = 0), omega' = -2a/b, w_0 = 0, w_1 = inf, w_2 = 1,
// w_j = f(w_(j-1)); tail = w_0 .. w_4; marked = the landing 3-cycle w_5, w_6, w_7; scale as PM.mapFrom (min chordal distance to the others).
// Chart of the conformal model (projection m, PP53 REGISTRATION): y = 1/(s - 3/2), s = a + b, x' = 64 s (s^2 + 3s + 1)^2 a y^6, so
// s = 3/2 + 1/y, a = x'/(64 y^6 s (s^2 + 3s + 1)^2), b = s - a.
var PM = (typeof module !== 'undefined') ? require('./pern_math.js') : window.PM;
var PP53 = (function () {
  function mapAB(a, b) {
    var M = { n: 3, k: 5, A: [1, 0], B: b, C: a, D: [1, 0], E: [0, 0], F: [0, 0], a: a, b: b };
    M.omega = PM.cabs(b) === 0 ? null : PM.cdiv(PM.cmul([-2, 0], a), b);
    var w = [[0, 0], null, [1, 0]]; for (var j = 3; j < 8; j++) w.push(PM.fz(M, w[j - 1]));
    M.tail = w.slice(0, 5); M.marked = w.slice(5, 8);
    M.scale = M.marked.map(function (p, j) { var m = 1; for (var i = 0; i < M.marked.length; i++) if (i !== j) m = Math.min(m, PM.chord(p, M.marked[i])); return m; });
    return M;
  }
  function abFromYX(y, x) {
    var s = PM.cadd([1.5, 0], PM.cdiv([1, 0], y)), y2 = PM.cmul(y, y), y6 = PM.cmul(PM.cmul(y2, y2), y2);
    var q = PM.cadd(PM.cadd(PM.cmul(s, s), PM.cmul([3, 0], s)), [1, 0]), M5 = PM.cmul(s, PM.cmul(q, q));
    var a = PM.cdiv(x, PM.cmul([64, 0], PM.cmul(y6, M5))); return [a, PM.csub(s, a)];
  }
  function mapYX(y, x) { var ab = abFromYX(y, x); return mapAB(ab[0], ab[1]); }
  return { mapAB: mapAB, mapYX: mapYX, abFromYX: abFromYX };
})();
if (typeof module !== 'undefined') module.exports = PP53;
