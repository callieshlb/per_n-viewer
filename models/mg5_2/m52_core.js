// M52 (from hyp/M50 js/m50_core.js): the Merge_{5,2} map from a site-chart point (a, b) = (A, B), built exactly as E96 pern_math.js mergeMap
// does with D = {a: 5, b: 2} (no marked cycle: tail = marked = [], scale = []; omega = c2 = -2a/b, null (= infinity) when b = 0; c1 orbit
// 0 -> inf -> 1 -> ... (5 steps); c2 orbit omega -> ... (2 steps, null -> [1, 0] as mergeMap)), so PM.fate gives only 'cycle' (by period)
// or 'undecided', as the merge shader branch.
// Chart of the conformal model (registered projection, P-M52): y = B, x = A. M52.mapYX(y, x) returns the map object; .a, .b are (A, B).
var PM = (typeof module !== 'undefined') ? require('./pern_math.js') : window.PM;
var M52 = (function () {
  function mapAB(a, b) {
    var M = { n: 0, k: 0, A: [1, 0], B: b, C: a, D: [1, 0], E: [0, 0], F: [0, 0], a: a, b: b, merge: { a: 5, b: 2 } };
    M.omega = PM.cabs(b) === 0 ? null : PM.cdiv(PM.cmul([-2, 0], a), b);
    var o1 = [[0, 0]]; for (var i = 0; i < 5; i++) o1.push(PM.fz(M, o1[i]));
    var o2 = [M.omega]; for (var j = 0; j < 2; j++) o2.push(o2[j] === null ? [1, 0] : PM.fz(M, o2[j]));
    M.tail = []; M.marked = []; M.scale = []; M.c1orbit = o1; M.c2orbit = o2;
    return M;
  }
  function abFromYX(y, x) { return [x, y]; }
  function mapYX(y, x) { var ab = abFromYX(y, x); return mapAB(ab[0], ab[1]); }
  return { mapAB: mapAB, mapYX: mapYX, abFromYX: abFromYX };
})();
if (typeof module !== 'undefined') module.exports = M52;
