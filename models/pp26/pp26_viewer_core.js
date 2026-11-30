// PP26 viewer core (copied from PP61 pp61_viewer_core.js; changes: G = PrePer_{2,6} (190 terms, degree 18), P_s of PP26 (diagnostics only),
// projection m of PP26: y = 1/(s - 3/2), x' = 256 x y^8, x = M(s) a, M = s (s + 1)^2 (s^2 + 3s + 1)^2; mapData via ../js/pp26_core.js (PP26.mapYX)).
// Ruling R5 (PP26 REGISTRATION): the shader uses the stored chart x'; this click core recomputes the exact root nearest the chart value.
// PP61 viewer core (adapted from PP24 pp24_viewer_core.js): the CORE interface that E93's live page expects (init, mapData, fate, newton,
// coeffs, cabs, csub), backed by E96 pern_math.js (PM.fate) and ../js/pp61_core.js (PP26.mapYX).
// Chart (projection m): y = 1/(s - 3/2), s = a + b, x' = 64 s (s + 1)^4 a y^6 (P_m monic of degree 8 in x', coefficients up to 1.5e40).
// Ruling 2026-11-25 (x exact from y, chart x selects the sheet): for degree 8 the exact root is computed by Newton's method on
// g(a) = G(a, s - a), evaluated term by term in double-double arithmetic (double alone cannot resolve the root near the places
// at [-1:1:0], where the terms cancel to 1e-16 of their size), started from the chart's a = x'/(64 s (s + 1)^4 y^6)
// (registered: "Newton iterations started at the chart x"). Global root finding in double (Aberth on the expanded g or on P_s) was
// tried on the 31 polynomial points and rejected: cancellation cost up to 30% accuracy. aberth/cofs are kept for diagnostics only.
var CORE = (function () {
  var cm = PM.cmul, ca = PM.cadd, cs = PM.csub, cdv = PM.cdiv, cab = PM.cabs;
  var GT = [[1,18,0],[18,17,1],[20,17,0],[157,16,2],[356,16,1],[202,16,0],[882,15,3],[3054,15,2],[3510,15,1],[1334,15,0],[3576,14,4],[16767,14,3],[29211,14,2],[22350,14,1],[6331,14,0],[11106,13,5],[65944,13,4],[154454,13,3],[178072,13,2],[101034,13,1],[22578,13,0],[27356,12,6],[196975,12,5],[580161,12,4],[894001,12,3],[760429,12,2],[338779,12,1],[61809,12,0],[54572,11,7],[462100,11,6],[1639286,11,5],[3158390,11,4],[3572486,11,3],[2374834,11,2],[859928,11,1],[130948,11,0],[89233,10,8],[868270,10,7],[3598494,10,6],[8303885,10,5],[11685157,10,4],[10281904,10,3],[5531166,10,2],[1664762,10,1],[214771,10,0],[120262,9,9],[1320452,9,8],[6248918,9,7],[16755582,9,6],[28103192,9,5],[30627382,9,4],[21718682,9,3],[9674042,9,2],[2457930,9,1],[271526,9,0],[133629,8,10],[1631390,8,9],[8659326,8,8],[26375527,8,7],[51165920,8,6],[66183874,8,5],[57905598,8,4],[33880119,8,3],[12698379,8,2],[2754642,8,1],[262700,8,0],[121858,7,11],[1634078,7,10],[9589090,7,9],[32598948,7,8],[71524788,7,7],[106590620,7,6],[110301474,7,5],[79374498,7,4],[38968304,7,3],[12439288,7,2],[2324606,7,1],[192688,7,0],[90318,6,12],[1316739,6,11],[8441607,6,10],[31581346,6,9],[77027425,6,8],[129371816,6,7],[153755322,6,6],[130503816,6,5],[78611008,6,4],[32802359,6,3],[9005393,6,2],[1460924,6,1],[105927,6,0],[53550,5,13],[841416,5,12],[5835138,5,11],[23748014,5,10],[63508034,5,9],[118196278,5,8],[157880494,5,7],[153538754,5,6],[108867446,5,5],[55646038,5,4],[19944324,5,3],[4749112,5,2],[673622,5,1],[42996,5,0],[24786,4,14],[416635,4,13],[3099437,4,12],[13591897,4,11],[39411201,4,10],[80197847,4,9],[118422228,4,8],[129177769,4,7],[104773708,4,6],[62958143,4,5],[27615492,4,4],[8580152,4,3],[1786023,4,2],[223045,4,1],[12613,4,0],[8624,3,15],[154096,3,14],[1221042,3,13],[5723720,3,12],[17830566,3,11],[39245026,3,10],[63232802,3,9],[76124582,3,8],[69165518,3,7],[47496086,3,6],[24476718,3,5],[9304356,3,4],[2527200,3,3],[463308,3,2],[51290,3,1],[2586,3,0],[2120,2,16],[40048,2,15],[335984,2,14],[1672227,2,13],[5554039,2,12],[13105696,2,11],[22801086,2,10],[29911920,2,9],[29964203,2,8],[23034403,2,7],[13560674,2,6],[6055873,2,5],[2012826,2,4],[481711,2,3],[78334,2,2],[7738,2,1],[350,2,0],[328,1,17],[6520,1,16],[57618,1,15],[302756,1,14],[1065244,1,13],[2675122,1,12],[4982628,1,11],[7050576,1,10],[7690746,1,9],[6515470,1,8],[4293258,1,7],[2190454,1,6],[855596,1,5],[250700,1,4],[53256,1,3],[7734,1,2],[686,1,1],[28,1,0],[24,0,18],[500,0,17],[4634,0,16],[25583,0,15],[94842,0,14],[251924,0,13],[498799,0,12],[755014,0,11],[887875,0,10],[818861,0,9],[594647,0,8],[339661,0,7],[151642,0,6],[52248,0,5],[13599,0,4],[2582,0,3],[337,0,2],[27,0,1],[1,0,0]];
  var PS = [[0,0,0,0,1,83,3361,88500,1704057,25582606,311798929,3171933248,27482672962,205932451055,1350569879170,7827000870996,40397322677852,186894853849636,779260038224236,2941691835787256,10093370229925084,31582816903422808,90383467727531284,237151463859113384,571726272465833664,1268743643476133956,2595776843514242672,4902887148471736496,8558937706694674526,13822314113008385986,20666537217028747254,28624813149053529648,36745172806233002454,43729152063189188324,48252874237592452654,49370092973674314776,46831709589585309412,41175333152512357946,33541221739458838036,25300245253007729496,17659038269755834244,11395336662186181828,6791258526856015564,3733352124246374824,1890362806963011164,880156977386200056,376098835542521572,147163550299127576,52594045815448496,17116714648564996,5055430536110144,1349626134658928,324157212555689,69661227826819,13306705217073,2241613664508,329808613881,41873414846,4517560649,405837160,29524970,1670415,68922,1844,24],[0,0,0,1,60,1668,27736,286484,1404560,-9730067,-300158726,-3827845983,-34721537372,-250674023218,-1509670205364,-7782728265949,-34915550758816,-137895314015375,-483543217944654,-1515436677622060,-4266998054640296,-10839639422826795,-24928861718819978,-52047984988347219,-98882131865220496,-171260766241104054,-270818858181379124,-391467726226253219,-517724479796795908,-626847302582990683,-695107895697058266,-706048393827208832,-656860104734655144,-559541760306026785,-436192040150408538,-310934634742898189,-202468685240243852,-120275813567231998,-65078457120413212,-32011078376816311,-14281506403707176,-5763454332814269,-2097198103392290,-685497609506156,-200374792824280,-52100572452129,-11973871749590,-2413575494017,-422660414536,-63541377754,-8076663036,-850684746,-72215216,-4745373,-226382,-6972,-104],[0,0,1,56,1560,29081,410676,4691358,44943507,368047479,2602210692,15977522893,85564520746,401271644830,1654526496511,6021491110389,19415998574738,55661280790278,142315066394868,325431222290728,667145357219739,1228611064982056,2035930859343586,3039736527762994,4093132567790292,4973961137161532,5456511709525695,5403729151185738,4829431437119884,3892554994908957,2826630506944996,1846689893940334,1083490899567961,569611204000623,267572524976168,111927644456145,41521717376442,13592032010758,3902318335025,975328045961,210256766698,38641581092,5964025956,757787372,77112969,6036978,341074,12368,216],[0,0,-6,-297,-7224,-115150,-1351452,-12422139,-92780962,-576527316,-3028052746,-13594003930,-52597066534,-176509771680,-516371399944,-1322254025222,-2973500724864,-5888212526156,-10289063577048,-15890311115586,-21713236509940,-26267193626780,-28135304118324,-26673286771764,-22361623964300,-16554193405996,-10799521190726,-6191727175961,-3108913129128,-1361037241670,-516630487292,-168852449915,-47100601386,-11087949384,-2170819282,-346612882,-43924958,-4245244,-293612,-12928,-272],[0,2,97,2217,32052,330830,2602570,16239235,82484964,347119694,1225218493,3659121096,9304892087,20239518566,37778986256,60646154270,83829731315,99816378160,102333256617,90212856782,68229841074,44125790422,24290818915,11313250192,4422464017,1435887100,381862615,81623605,13655769,1719274,152933,8555,226],[0,-9,-290,-4422,-42464,-288097,-1467506,-5819411,-18380562,-46925244,-97743732,-167050317,-234910802,-271944759,-258765230,-201651878,-127936264,-65507979,-26738478,-8549341,-2087998,-374984,-46548,-3559,-126],[1,34,464,3599,18236,64804,167996,324603,472129,517676,425520,258910,114139,35213,7169,861,46],[-2,-27,-144,-404,-656,-627,-338,-93,-10],[1]];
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
    for (var k = 1; k <= 18; k++) { ap.push(cm(ap[k - 1], a)); bp.push(cm(bp[k - 1], b)); }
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
    for (var k = 1; k <= 18; k++) { ap.push(zMul(ap[k - 1], a)); bp.push(zMul(bp[k - 1], b)); }
    GT.forEach(function (t) { var c = t[0], i = t[1], j = t[2]; g = zAdd(g, zScale(zMul(ap[i], bp[j]), c));
      if (i > 0) dg = zAdd(dg, zScale(zMul(ap[i - 1], bp[j]), c*i)); if (j > 0) dg = zSub(dg, zScale(zMul(ap[i], bp[j - 1]), c*j)); });
    return [g, dg];
  }
  function sOf(y) { return ca([1.5, 0], cdv([1, 0], y)); }
  function y8(y) { var y2 = cm(y, y), y4 = cm(y2, y2); return cm(y4, y4); }
  function scaleOf(y) { var s = sOf(y), s1 = ca(s, [1, 0]), q = ca(cm(s, ca(s, [3, 0])), [1, 0]); return cm([256, 0], cm(y8(y), cm(s, cm(cm(s1, s1), cm(q, q))))); }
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
  return { init: function () {}, mapData: function (x, y) { return PP26.mapYX(y, x); }, fate: function (M, z, it, d, tol) { return PM.fate(M, z, it, d, tol); },
           newton: newton, coeffs: coeffsY, Grel: Grel, aberth: aberth, cofs: cofs, cabs: PM.cabs, csub: PM.csub };
})();
if (typeof module !== 'undefined') module.exports = CORE;
