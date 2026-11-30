// PP53 viewer core (copied from PP61 pp61_viewer_core.js; changes: G and P_s of PrePer_{5,3}, fibre x' = 64 s (s^2 + 3s + 1)^2 a y^6, PP53.mapYX). PP61 viewer core (adapted from PP24 pp24_viewer_core.js): the CORE interface that E93's live page expects (init, mapData, fate, newton,
// coeffs, cabs, csub), backed by E96 pern_math.js (PM.fate) and ../js/pp53_core.js (PP53.mapYX).
// Chart (projection m): y = 1/(s - 3/2), s = a + b, x' = 64 s (s + 1)^4 a y^6 (P_m monic of degree 8 in x', coefficients up to 1.5e40).
// Ruling 2026-11-25 (x exact from y, chart x selects the sheet): for degree 8 the exact root is computed by Newton's method on
// g(a) = G(a, s - a), evaluated term by term in double-double arithmetic (double alone cannot resolve the root near the places
// at [-1:1:0], where the terms cancel to 1e-16 of their size), started from the chart's a = x'/(64 s (s + 1)^4 y^6)
// (registered: "Newton iterations started at the chart x"). Global root finding in double (Aberth on the expanded g or on P_s) was
// tried on the 31 polynomial points and rejected: cancellation cost up to 30% accuracy. aberth/cofs are kept for diagnostics only.
var CORE = (function () {
  var cm = PM.cmul, ca = PM.cadd, cs = PM.csub, cdv = PM.cdiv, cab = PM.cabs;
  var GT = [[1,  16,  0],  [16,  15,  1],  [16,  15,  0],  [124,  14,  2],  [252,  14,  1],  [128,  14,  0],  [618,  13,  3],  [1918,  13,  2],  [1984,  13,  1],  [684,  13,  0],  [2216,  12,  4],  [9347,  12,  3],  [14761,  12,  2],  [10334,  12,  1],  [2704,  12,  0],  [6056,  11,  5],  [32550,  11,  4],  [69638,  11,  3],  [74004,  11,  2],  [39020,  11,  1],  [8160,  11,  0],  [13028,  10,  6],  [85570,  10,  5],  [231871,  10,  4],  [331180,  10,  3],  [262718,  10,  2],  [109697,  10,  1],  [18830,  10,  0],  [22460,  9,  7],  [174898,  9,  6],  [574278,  9,  5],  [1029332,  9,  4],  [1087434,  9,  3],  [677244,  9,  2],  [230292,  9,  1],  [32990,  9,  0],  [31285,  8,  8],  [282112,  8,  7],  [1087195,  8,  6],  [2338417,  8,  5],  [3072867,  8,  4],  [2528848,  8,  3],  [1273963,  8,  2],  [359431,  8,  1],  [43498,  8,  0],  [35232,  7,  9],  [360914,  7,  8],  [1593094,  7,  7],  [3983210,  7,  6],  [6230148,  7,  5],  [6334040,  7,  4],  [4192360,  7,  3],  [1743904,  7,  2],  [413974,  7,  1],  [42740,  7,  0],  [31880,  6,  10],  [365078,  6,  9],  [1810403,  6,  8],  [5138014,  6,  7],  [9274197,  6,  6],  [11156724,  6,  5],  [9078475,  6,  4],  [4941720,  6,  3],  [1723813,  6,  2],  [348152,  6,  1],  [30920,  6,  0],  [22866,  5,  11],  [288752,  5,  10],  [1583632,  5,  9],  [5007932,  5,  8],  [10195302,  5,  7],  [14082610,  5,  6],  [13504068,  5,  5],  [9006946,  5,  4],  [4100188,  5,  3],  [1214206,  5,  2],  [210600,  5,  1],  [16210,  5,  0],  [12706,  4,  12],  [174881,  4,  11],  [1047150,  4,  10],  [3635692,  4,  9],  [8202070,  4,  8],  [12723428,  4,  7],  [13961085,  4,  6],  [10942903,  4,  5],  [6090276,  4,  4],  [2349541,  4,  3],  [596771,  4,  2],  [89635,  4,  1],  [6022,  4,  0],  [5272,  3,  13],  [78304,  3,  12],  [506456,  3,  11],  [1907638,  3,  10],  [4702856,  3,  9],  [8054924,  3,  8],  [9897562,  3,  7],  [8856912,  3,  6],  [5782390,  3,  5],  [2723616,  3,  4],  [900382,  3,  3],  [197938,  3,  2],  [25946,  3,  1],  [1532,  3,  0],  [1536,  2,  14],  [24412,  2,  13],  [169038,  2,  12],  [683986,  2,  11],  [1821995,  2,  10],  [3399759,  2,  9],  [4601489,  2,  8],  [4602534,  2,  7],  [3425710,  2,  6],  [1890927,  2,  5],  [762743,  2,  4],  [218182,  2,  3],  [41861,  2,  2],  [4824,  2,  1],  [252,  2,  0],  [280,  1,  15],  [4728,  1,  14],  [34790,  1,  13],  [150000,  1,  12],  [427776,  1,  11],  [860270,  1,  10],  [1265998,  1,  9],  [1392744,  1,  8],  [1157458,  1,  7],  [727872,  1,  6],  [343944,  1,  5],  [120040,  1,  4],  [29974,  1,  3],  [5058,  1,  2],  [516,  1,  1],  [24,  1,  0],  [24,  0,  16],  [428,  0,  15],  [3326,  0,  14],  [15177,  0,  13],  [45985,  0,  12],  [98792,  0,  11],  [156438,  0,  10],  [186908,  0,  9],  [170713,  0,  8],  [119814,  0,  7],  [64492,  0,  6],  [26371,  0,  5],  [8037,  0,  4],  [1766,  0,  3],  [264,  0,  2],  [24,  0,  1],  [1,  0,  0]];   // PP53: G(a, b) of PrePer_{5,3} (pp53_poly.txt), [coef, i, j]
  var PS = [[0,  0,  0,  0,  1,  66,  2105,  43220,  642097,  7355609,  67614674,  512457709,  3265595516,  17754647564,  83291493754,  340150107479,  1217816010075,  3844082809840,  10747046646073,  26710023728761,  59188435749941,  117219840529021,  207857008171424,  330466267454756,  471532602000750,  604200508188150,  695421973964730,  718926321566820,  667298711456845,  555708793841064,  414774179804249,  277080671717300,  165369605921425,  87982690114553,  41615283438696,  17441842346131,  6451839878806,  2096163660094,  594640861556,  146224703941,  30888710191,  5541492710,  831917725,  102473407,  10078049,  760369,  41294,  1436,  24],  [0,  0,  0,  0,  -12,  -672,  -18086,  -311551,  -3859644,  -36632460,  -277094956,  -1715757099,  -8864613406,  -38762038218,  -145005791142,  -467972706423,  -1311412651512,  -3207394118154,  -6873512320078,  -12946017163028,  -21478566618018,  -31439551401078,  -40642713159458,  -46421981862828,  -46846651120198,  -41745767904058,  -32815163729478,  -22718940434148,  -13823904489958,  -7372324464666,  -3433924219036,  -1390872799437,  -487214269482,  -146593802334,  -37559663658,  -8104702377,  -1451769124,  -211740572,  -24476940,  -2155461,  -135710,  -5436,  -104,  0,  0,  0,  0,  0,  0],  [0,  0,  0,  6,  341,  9052,  150238,  1757539,  15471174,  106755231,  593625174,  2712888372,  10337566273,  33202248541,  90621279950,  211490037554,  423984525213,  732592348663,  1093495525476,  1411898385030,  1577796208809,  1525635469983,  1275154579358,  919613322946,  570724321585,  303706775029,  137917334808,  53116738758,  17211168360,  4643170239,  1028563492,  183613045,  25725659,  2720372,  203874,  9640,  216,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [0,  0,  -2,  -126,  -3382,  -53829,  -582336,  -4609050,  -27923058,  -133423879,  -513385480,  -1614419808,  -4193470442,  -9066061705,  -16400094924,  -24908251814,  -31821341790,  -34212424369,  -30930932832,  -23466224384,  -14888006438,  -7859452927,  -3428415976,  -1224155834,  -353206734,  -80894917,  -14336514,  -1892286,  -174820,  -10072,  -272,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [0,  0,  23,  811,  13245,  133264,  926509,  4730911,  18405530,  55857660,  134291842,  258332485,  400015044,  500033342,  504738691,  410534019,  267819473,  139094882,  56879277,  18020803,  4319500,  755158,  90640,  6665,  226,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [0,  -5,  -174,  -2565,  -21868,  -122295,  -478944,  -1363610,  -2884682,  -4588318,  -5513242,  -4999422,  -3399726,  -1712637,  -626324,  -160873,  -27414,  -2775,  -126,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [1,  30,  357,  2288,  8920,  22426,  37340,  41445,  30390,  14363,  4171,  673,  46,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [-2,  -24,  -104,  -204,  -186,  -73,  -10,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0]];   // PP53: P_s coefficients (pp53_P_s.txt), diagnostics only
  function cofs(s) { return PS.map(function (row) { var acc = [0, 0]; for (var j = row.length - 1; j >= 0; j--) acc = ca(cm(acc, s), [row[j], 0]); return acc; }); }
  function hornerD(c, z) { var p = [0, 0], dp = [0, 0]; for (var k = c.length - 1; k >= 0; k--) { dp = ca(cm(dp, z), p); p = ca(cm(p, z), c[k]); } return [p, dp]; }
  function aberth(c) {     // all roots of the monic polynomial with coefficients c[0..n] (c[n] = 1), Aberth-Ehrlich iteration
    var n = c.length - 1, R = 0; for (var k = 0; k < n; k++) R = Math.max(R, Math.pow(cab(c[k]), 1/(n - k)));
    var z = []; for (var k = 0; k < n; k++) z.push([R*Math.cos(2*Math.PI*k/n + 0.4), R*Math.sin(2*Math.PI*k/n + 0.4)]);
    for (var it = 0; it < 800; it++) { var mx = 0;
      for (var k = 0; k < n; k++) { var h = hornerD(c, z[k]); if (cab(h[1]) === 0) continue; var r = cdv(h[0], h[1]), sm = [0, 0];
        for (var j = 0; j < n; j++) if (j !== k) sm = ca(sm, cdv([1, 0], cs(z[k], z[j])));
        var w = cdv(r, cs([1, 0], cm(r, sm))); z[k] = cs(z[k], w); mx = Math.max(mx, cab(w)/(1 + cab(z[k]))); }
      if (mx < 1e-16) break; }
    return z;
  }
  function gdirect(a, s) {   // g(a) = G(a, s - a) and dg/da = G_a - G_b, evaluated term by term (well conditioned)
    var b = cs(s, a), g = [0, 0], dg = [0, 0], ap = [[1, 0]], bp = [[1, 0]];
    for (var k = 1; k <= 16; k++) { ap.push(cm(ap[k - 1], a)); bp.push(cm(bp[k - 1], b)); }
    GT.forEach(function (t) { var c = t[0], i = t[1], j = t[2]; g = ca(g, cm([c, 0], cm(ap[i], bp[j])));
      if (i > 0) dg = ca(dg, cm([c*i, 0], cm(ap[i - 1], bp[j]))); if (j > 0) dg = cs(dg, cm([c*j, 0], cm(ap[i], bp[j - 1]))); });
    return [g, dg];
  }
  function aberthG(z, s) {  // Aberth-Ehrlich on g(a) = G(a, s - a) (degree 8) from the starting values z, term-by-term evaluation
    z = z.slice(); var n = z.length;
    for (var it = 0; it < 400; it++) { var mx = 0;
      for (var k = 0; k < n; k++) { var h = gdirect(z[k], s); if (cab(h[1]) === 0) continue; var r = cdv(h[0], h[1]), sm = [0, 0];
        for (var j = 0; j < n; j++) if (j !== k) sm = ca(sm, cdv([1, 0], cs(z[k], z[j])));
        var w = cdv(r, cs([1, 0], cm(r, sm))); z[k] = cs(z[k], w); mx = Math.max(mx, cab(w)/(1e-300 + cab(z[k]))); }
      if (mx < 1e-15) break; }
    return z;
  }
  // ---- double-double complex arithmetic (Dekker/Knuth; ~32 significant digits) for the Newton step on g(a) = G(a, s - a) ----
  var SPL = 134217729;
  function twoSum(a, b) { var s = a + b, bb = s - a; return [s, (a - (s - bb)) + (b - bb)]; }
  function split(a) { var t = SPL*a, hi = t - (t - a); return [hi, a - hi]; }
  function twoProd(a, b) { var p = a*b, A = split(a), B = split(b); return [p, ((A[0]*B[0] - p) + A[0]*B[1] + A[1]*B[0]) + A[1]*B[1]]; }
  function ddAdd(x, y) { var s = twoSum(x[0], y[0]), e = s[1] + x[1] + y[1], r = twoSum(s[0], e); return r; }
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
  function gdirectDD(a, s) {
    var b = zSub(s, a), g = zOf([0, 0]), dg = zOf([0, 0]), ap = [zOf([1, 0])], bp = [zOf([1, 0])];
    for (var k = 1; k <= 16; k++) { ap.push(zMul(ap[k - 1], a)); bp.push(zMul(bp[k - 1], b)); }
    GT.forEach(function (t) { var c = t[0], i = t[1], j = t[2]; g = zAdd(g, zScale(zMul(ap[i], bp[j]), c));
      if (i > 0) dg = zAdd(dg, zScale(zMul(ap[i - 1], bp[j]), c*i)); if (j > 0) dg = zSub(dg, zScale(zMul(ap[i], bp[j - 1]), c*j)); });
    return [g, dg];
  }
  function sOf(y) { return ca([1.5, 0], cdv([1, 0], y)); }
  function y6(y) { var y2 = cm(y, y); return cm(cm(y2, y2), y2); }
  function scaleOf(y) { var s = sOf(y), q = ca(ca(cm(s, s), cm([3, 0], s)), [1, 0]); return cm([64, 0], cm(y6(y), cm(s, cm(q, q)))); }   // PP53
  // 'newton' kept as the name E93's page calls: returns [exact root x' nearest the chart x', 0, distance (in x') to the next root]
  function newton(x, q) {   // [x' of the Newton root from the chart value (double-double), iterations (-1: no convergence), |a moved|/|a|]
    var y = q.y, M = scaleOf(y), s = sOf(y), a0 = cdv(x, M), a = zOf(a0), sz = zOf(s), it;
    for (it = 0; it < 60; it++) { var h = gdirectDD(a, sz), d = zDiv(h[0], h[1]); a = zSub(a, d);
      if (cab(zTo(d)) <= 1e-26*(1 + cab(zTo(a)))) break; }
    if (it >= 60) it = -1;
    var af = zTo(a); return [cm(M, af), it, cab(cs(af, a0))/(1e-300 + cab(a0))];
  }
  function coeffsY(y) { return { y: y }; }
  function Grel(a, b) {
    var s = [0, 0], tot = 0; GT.forEach(function (t) { var v = [t[0], 0]; for (var i = 0; i < t[1]; i++) v = cm(v, a); for (var j = 0; j < t[2]; j++) v = cm(v, b); s = ca(s, v); tot += cab(v); });
    return cab(s)/tot; }
  return { init: function () {}, mapData: function (x, y) { return PP53.mapYX(y, x); }, fate: function (M, z, it, d, tol) { return PM.fate(M, z, it, d, tol); },
           newton: newton, coeffs: coeffsY, Grel: Grel, aberth: aberth, cofs: cofs, cabs: PM.cabs, csub: PM.csub };
})();
if (typeof module !== 'undefined') module.exports = CORE;
