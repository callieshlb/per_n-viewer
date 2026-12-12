// M50 (from hyp/M42 js/m42_core.js): the Merge_{5,0} map from a site-chart point (a, b) = (A, B), built exactly as E96 pern_math.js mergeMap
// does (no marked cycle: tail = marked = [], scale = []; omega = c2 = -2a/b, null (= infinity) when b = 0; c1 orbit 0 -> inf -> 1 -> ...),
// so PM.fate gives only 'cycle' (by period) or 'undecided', as the merge shader branch (glsl.js fam 40/41, nm = 0).
// Chart of the conformal model (projection m, rule R2 with PP44's minimal monic fibre): s = A + B, y' = 1/(s - 3/2),
// x' = 16 M(s) A y'^4, M(s) = s (s^2 + s + 1); so s = 3/2 + 1/y', A = x' / (16 M(s) y'^4), B = s - A.
// M50.mapYX(y, x) returns the map object; its fields .a, .b are (A, B).
var PM = (typeof module !== 'undefined') ? require('./pern_math.js') : window.PM;
var M50 = (function () {
  function mapAB(a, b) {
    var M = { n: 0, k: 0, A: [1, 0], B: b, C: a, D: [1, 0], E: [0, 0], F: [0, 0], a: a, b: b, merge: { a: 5, b: 0 } };
    M.omega = PM.cabs(b) === 0 ? null : PM.cdiv(PM.cmul([-2, 0], a), b);
    var o1 = [[0, 0]]; for (var i = 0; i < 5; i++) o1.push(PM.fz(M, o1[i]));
    var o2 = [M.omega];
    M.tail = []; M.marked = []; M.scale = []; M.c1orbit = o1; M.c2orbit = o2;
    return M;
  }
  function abFromYX(y, x) {
    var s = PM.cadd([1.5, 0], PM.cdiv([1, 0], y)), Ms = PM.cmul(s, PM.cadd(PM.cadd(PM.cmul(s, s), s), [1, 0]));
    var y2 = PM.cmul(y, y), A = PM.cdiv(x, PM.cmul(PM.cscale(Ms, 16), PM.cmul(y2, y2)));
    return [A, PM.csub(s, A)];
  }
  function mapYX(y, x) { var ab = abFromYX(y, x); return mapAB(ab[0], ab[1]); }
  return { mapAB: mapAB, mapYX: mapYX, abFromYX: abFromYX };
})();
if (typeof module !== 'undefined') module.exports = M50;
