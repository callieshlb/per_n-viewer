// PP44 viewer core (copied from PP53; changes: GT / PS tables of PrePer_{4,4} (gen_core_tables.py), s = 2 + 1/y, fibre x' = s (s+1)^2 (s^2+4s+2) a y^6, PP44.mapYX). PP53 viewer core (copied from PP61 pp61_viewer_core.js; changes: G and P_s of PrePer_{5,3}, fibre x' = 64 s (s^2 + 3s + 1)^2 a y^6, PP53.mapYX). PP61 viewer core (adapted from PP24 pp24_viewer_core.js): the CORE interface that E93's live page expects (init, mapData, fate, newton,
// coeffs, cabs, csub), backed by E96 pern_math.js (PM.fate) and ../js/pp44_core.js (PP44.mapYX).
// Chart (projection m, PP44): y = 1/(s - 2), s = a + b, x' = s (s + 1)^2 (s^2 + 4s + 2) a y^6 (P_m monic of degree 8 in x', coefficients up to 1.0e30).
// Ruling 2026-11-25 (x exact from y, chart x selects the sheet): for degree 8 the exact root is computed by Newton's method on
// g(a) = G(a, s - a), evaluated term by term in double-double arithmetic (double alone cannot resolve the root near the places
// at [-1:1:0], where the terms cancel to 1e-16 of their size), started from the chart's a = x'/(64 s (s + 1)^4 y^6)
// (registered: "Newton iterations started at the chart x"). Global root finding in double (Aberth on the expanded g or on P_s) was
// tried on the 31 polynomial points and rejected: cancellation cost up to 30% accuracy. aberth/cofs are kept for diagnostics only.
var CORE = (function () {
  var cm = PM.cmul, ca = PM.cadd, cs = PM.csub, cdv = PM.cdiv, cab = PM.cabs;
  var GT = [[1,  16,  0],  [16,  15,  1],  [16,  15,  0],  [124,  14,  2],  [256,  14,  1],  [132,  14,  0],  [618,  13,  3],  [1968,  13,  2],  [2072,  13,  1],  [722,  13,  0],  [2216,  12,  4],  [9637,  12,  3],  [15482,  12,  2],  [10919,  12,  1],  [2858,  12,  0],  [6056,  11,  5],  [33582,  11,  4],  [72918,  11,  3],  [77822,  11,  2],  [40938,  11,  1],  [8508,  11,  0],  [13028,  10,  6],  [88078,  10,  5],  [241487,  10,  4],  [345549,  10,  3],  [273115,  10,  2],  [113309,  10,  1],  [19306,  10,  0],  [22460,  9,  7],  [179278,  9,  6],  [593770,  9,  5],  [1064458,  9,  4],  [1120028,  9,  3],  [693516,  9,  2],  [234378,  9,  1],  [33384,  9,  0],  [31285,  8,  8],  [287740,  8,  7],  [1115461,  8,  6],  [2397379,  8,  5],  [3138606,  8,  4],  [2570721,  8,  3],  [1288963,  8,  2],  [362158,  8,  1],  [43683,  8,  0],  [35232,  7,  9],  [366266,  7,  8],  [1622778,  7,  7],  [4052798,  7,  6],  [6319494,  7,  5],  [6401984,  7,  4],  [4223172,  7,  3],  [1751824,  7,  2],  [414980,  7,  1],  [42784,  7,  0],  [31880,  6,  10],  [368810,  6,  9],  [1832863,  6,  8],  [5195862,  6,  7],  [9357171,  6,  6],  [11228889,  6,  5],  [9117248,  6,  4],  [4954237,  6,  3],  [1726046,  6,  2],  [348334,  6,  1],  [30924,  6,  0],  [22866,  5,  11],  [290610,  5,  10],  [1595588,  5,  9],  [5041156,  5,  8],  [10247328,  5,  7],  [14132810,  5,  6],  [13534688,  5,  5],  [9018570,  5,  4],  [4102774,  5,  3],  [1214500,  5,  2],  [210612,  5,  1],  [16210,  5,  0],  [12706,  4,  12],  [175507,  4,  11],  [1051403,  4,  10],  [3648253,  4,  9],  [8223155,  4,  8],  [12745487,  4,  7],  [13975905,  4,  6],  [10949242,  4,  5],  [6091921,  4,  4],  [2349772,  4,  3],  [596784,  4,  2],  [89635,  4,  1],  [6022,  4,  0],  [5272,  3,  13],  [78432,  3,  12],  [507364,  3,  11],  [1910452,  3,  10],  [4707844,  3,  9],  [8060480,  3,  8],  [9901580,  3,  7],  [8858790,  3,  6],  [5782934,  3,  5],  [2723704,  3,  4],  [900388,  3,  3],  [197938,  3,  2],  [25946,  3,  1],  [1532,  3,  0],  [1536,  2,  14],  [24424,  2,  13],  [169126,  2,  12],  [684269,  2,  11],  [1822518,  2,  10],  [3400370,  2,  9],  [4601956,  2,  8],  [4602767,  2,  7],  [3425783,  2,  6],  [1890940,  2,  5],  [762744,  2,  4],  [218182,  2,  3],  [41861,  2,  2],  [4824,  2,  1],  [252,  2,  0],  [280,  1,  15],  [4728,  1,  14],  [34790,  1,  13],  [150000,  1,  12],  [427776,  1,  11],  [860270,  1,  10],  [1265998,  1,  9],  [1392744,  1,  8],  [1157458,  1,  7],  [727872,  1,  6],  [343944,  1,  5],  [120040,  1,  4],  [29974,  1,  3],  [5058,  1,  2],  [516,  1,  1],  [24,  1,  0],  [24,  0,  16],  [428,  0,  15],  [3326,  0,  14],  [15177,  0,  13],  [45985,  0,  12],  [98792,  0,  11],  [156438,  0,  10],  [186908,  0,  9],  [170713,  0,  8],  [119814,  0,  7],  [64492,  0,  6],  [26371,  0,  5],  [8037,  0,  4],  [1766,  0,  3],  [264,  0,  2],  [24,  0,  1],  [1,  0,  0]];   // PP44: G(a, b) (pp44_poly.txt), [coef, i, j] (gen_core_tables.py)
  var PS = [[0,  0,  0,  0,  128,  6656,  167744,  2730368,  32273376,  295314688,  2177681424,  13301814496,  68655314536,  303939703648,  1167581758076,  3927861669560,  11657087065098,  30702891414576,  72116567576747,  151663011052914,  286492095511999,  487370746575044,  748183334876402,  1038091920590735,  1303256069024446,  1481496411987271,  1525430513848815,  1422617360636999,  1201188091821059,  917536148526637,  633314779570990,  394383481457514,  221130116475894,  111358594729462,  50214028846249,  20200254671520,  7217750652581,  2278533797470,  631445600982,  152426099715,  31743865674,  5635381603,  839801517,  102948343,  10096305,  760705,  41294,  1436,  24],  [0,  0,  0,  0,  -768,  -33792,  -717440,  -9792448,  -96590784,  -733794112,  -4468224672,  -22409003856,  -94390910288,  -338845342816,  -1048331411064,  -2819762245364,  -6639401792852,  -13759633623924,  -25205869295838,  -40949854495067,  -59148455155596,  -76093717685212,  -87289625895604,  -89334479622321,  -81565013179446,  -66398413938484,  -48136256878140,  -31022667943662,  -17730827133280,  -8959041655704,  -3986223906488,  -1554168442598,  -527760895560,  -154924901948,  -38948552814,  -8287512951,  -1470022420,  -213037772,  -24535308,  -2156709,  -135710,  -5436,  -104,  0,  0,  0,  0,  0,  0],  [0,  0,  0,  192,  8992,  194464,  2617648,  24822944,  177496320,  998769744,  4552939624,  17166856972,  54367132290,  146309436594,  337560971679,  672239653068,  1161500777951,  1747759048028,  2296426167437,  2638952886605,  2654065632487,  2335590973237,  1796409235989,  1205192055997,  703136448461,  355275630973,  154627507485,  57568520759,  18171888211,  4808086605,  1050608296,  185859091,  25897952,  2730435,  204322,  9652,  216,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [0,  0,  -32,  -1760,  -39552,  -519712,  -4622864,  -30110784,  -150705392,  -598473664,  -1928366194,  -5123362694,  -11356437588,  -21181652598,  -33445705326,  -44888806583,  -51327997900,  -50039066700,  -41559611370,  -29339436873,  -17537092724,  -8824767354,  -3709019082,  -1288279169,  -364558884,  -82437520,  -14498284,  -1905593,  -175640,  -10100,  -272,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [0,  0,  192,  5552,  74368,  615776,  3544056,  15100872,  49505196,  128041384,  265707034,  447358847,  615366169,  694049352,  642232005,  486488245,  300111096,  149491320,  59371324,  18461665,  4378337,  761480,  91181,  6691,  226,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [0,  -24,  -704,  -8596,  -60744,  -283934,  -941272,  -2304315,  -4267346,  -6059875,  -6637500,  -5603910,  -3621318,  -1765836,  -634606,  -161891,  -27552,  -2787,  -126,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [2,  68,  721,  3936,  13100,  28684,  42792,  43956,  30819,  14325,  4164,  675,  46,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [-4,  -36,  -124,  -210,  -182,  -73,  -10,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  [1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0]];   // PP44: P_s (pp44_P_s.txt), PS[k][j] = coef of x^k y^j (gen_core_tables.py)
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
  function sOf(y) { return ca([2, 0], cdv([1, 0], y)); }   // PP44: s* = 2
  function y6(y) { var y2 = cm(y, y); return cm(cm(y2, y2), y2); }
  function scaleOf(y) { var s = sOf(y), s1 = ca(s, [1, 0]), q = ca(ca(cm(s, s), cm([4, 0], s)), [2, 0]); return cm(y6(y), cm(s, cm(cm(s1, s1), q))); }   // PP44: s (s+1)^2 (s^2+4s+2) y^6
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
  return { init: function () {}, mapData: function (x, y) { return PP44.mapYX(y, x); }, fate: function (M, z, it, d, tol) { return PM.fate(M, z, it, d, tol); },
           newton: newton, coeffs: coeffsY, Grel: Grel, aberth: aberth, cofs: cofs, cabs: PM.cabs, csub: PM.csub };
})();
if (typeof module !== 'undefined') module.exports = CORE;
