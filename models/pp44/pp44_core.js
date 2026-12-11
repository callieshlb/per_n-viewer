// PP44 (adapted from PP53 pp53_core.js): the PrePer_{4,4} map from a site-chart point (a, b), built exactly as E96 PM.ppMap does for
// (k = 4, n = 4): f(z) = 1 + b/z + a/z^2 (A = 1, B = b, C = a, D = 1, E = F = 0), omega' = -2a/b, w_0 = 0, w_1 = inf, w_2 = 1,
// w_j = f(w_(j-1)); tail = w_0 .. w_3; marked = the landing 4-cycle w_4, w_5, w_6, w_7; scale as PM.mapFrom (min chordal distance to the others).
// Chart of the conformal model (projection m, PP44 REGISTRATION): y = 1/(s - 2), s = a + b, x' = s (s + 1)^2 (s^2 + 4s + 2) a y^6, so
// s = 2 + 1/y, a = x'/(y^6 s (s + 1)^2 (s^2 + 4s + 2)), b = s - a.
var PM = (typeof module !== 'undefined') ? require('./pern_math.js') : window.PM;
var PP44 = (function () {
  function mapAB(a, b) {
    var M = { n: 4, k: 4, A: [1, 0], B: b, C: a, D: [1, 0], E: [0, 0], F: [0, 0], a: a, b: b };
    M.omega = PM.cabs(b) === 0 ? null : PM.cdiv(PM.cmul([-2, 0], a), b);
    var w = [[0, 0], null, [1, 0]]; for (var j = 3; j < 8; j++) w.push(PM.fz(M, w[j - 1]));
    M.tail = w.slice(0, 4); M.marked = w.slice(4, 8);
    M.scale = M.marked.map(function (p, j) { var m = 1; for (var i = 0; i < M.marked.length; i++) if (i !== j) m = Math.min(m, PM.chord(p, M.marked[i])); return m; });
    return M;
  }
  function abFromYX(y, x) {
    var s = PM.cadd([2, 0], PM.cdiv([1, 0], y)), y2 = PM.cmul(y, y), y6 = PM.cmul(PM.cmul(y2, y2), y2);
    var s1 = PM.cadd(s, [1, 0]), q = PM.cadd(PM.cadd(PM.cmul(s, s), PM.cmul([4, 0], s)), [2, 0]), Ms = PM.cmul(s, PM.cmul(PM.cmul(s1, s1), q));
    var a = PM.cdiv(x, PM.cmul(y6, Ms)); return [a, PM.csub(s, a)];
  }
  function mapYX(y, x) { var ab = abFromYX(y, x); return mapAB(ab[0], ab[1]); }
  return { mapAB: mapAB, mapYX: mapYX, abFromYX: abFromYX };
})();
if (typeof module !== 'undefined') module.exports = PP44;
