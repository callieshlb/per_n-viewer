/* E96 Per_n atlas: df64 ("double-float", about 46 bits) variant of the plane / dynamical fragment shader (js/glsl.js), and its
 * JS emulation, generated from ONE op program (PROGRAM below). REGISTRATION: runs/2026-12-13-df64/REGISTRATION.md v2, Item 5
 * (and Amendment 1: torus families 5, 10, 12, 41 have no df64 program). Browser: window.GLSLDF64; Node: module.exports.
 *
 * The op program is written in a small typed C-like language (types cx = complex df64, rl = real df64, float, int, bool).
 * compile() parses it once and emits it twice:
 *   - GLSL ES 3.00 on df64.glsl (window.DF64.GLSL, df64_* functions); every float32 operation of the program is wrapped in
 *     df64.glsl's guard G() so that no compiler rewrite (FMA contraction, reassociation) changes it;
 *   - JS on df64_emu.js (E.*), with Math.fround after every float32 operation.
 * Blocks between "#glsl" and "#end" are emitted to GLSL only: they compute colors and shading only (J highlight, the
 * escape-time shading of the attracting fixed point), never the fate code; the emulation therefore covers the fate code,
 * the capture iteration and the debug point exactly. The main() of the shader (modes, color of a fate code) is written
 * once, in GLSL (MAIN_GLSL), and the emulation's run() returns the same quantities.
 * Rules of the df64 program (static audit: runs/2026-12-13-df64/item5/AUDIT_f32_ops.md):
 *   all point and map arithmetic (pixel mapping, sphere map, rotation and invz Moebius maps, family maps, f, chordal
 *   distances, the Merge polynomials) in df64; tests against thresholds (capture radii, tolP, the small-modulus tests
 *   1e-20, 1e-24, 1e-28, 1e-30 on squared moduli, the chart switch |z|^2 > 1) on hi parts in float32, as the f32 shader;
 *   complex division rescales the divisor by an exact power of two so that its largest hi part is in [1, 2) (df64's
 *   accuracy domain is [1e-24, 1e34), see df64.glsl).
 * Fate codes (REGISTRATION section 1, identical on CPU and GPU flat output): 0 undecided, 1 degenerate / overflow /
 *   the chart point at infinity of a parameter pane, 1 + p attracting cycle of period p (p = 1..24), 32 + phase capture by
 *   the marked cycle, 64 + phase capture by the attracting cycle of the free critical orbit (uCy). Codes that are not fates
 *   (flat output only, no point): 255 outside the 3D sphere disc, 254 plain surface, 253 a family with no df64 program.
 * Modes (uniform int uMode): 0 color (the page), 1 flat (red = fate code, green = min(capture iteration, 255); RGBA8),
 *   2 debug: the argument of the fate function (parameter panes: p after the sphere / rotation / square maps; dynamical
 *   pane: z0 after invz) as (re.hi, re.lo, im.hi, im.lo) (RGBA32F; +Inf in all four at infinity, NaN for codes 254, 255),
 *   3 echo: pixel i (gl_FragCoord.x - 0.5) writes the i-th hi/lo uniform vec4 in ECHO order (RGBA32F).
 * Labels (exact strings): LABELS.f32, LABELS.df64, LABELS.torusParam, LABELS.cylParam. The df64 path is never called double precision.
 */
(function (root, factory) {
  var api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.GLSLDF64 = api;
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  var LABELS = { f32: 'GPU, single precision (float32)', df64: 'GPU, df64 (about 46 bits)',
                 torusParam: 'parameter chart in single precision (theta series); df64 applies to the dynamical pane',
                 cylParam: 'parameter chart in single precision (exponential chart); df64 applies to the dynamical pane' };
  var CLAMP_REL = 1.338e-11;               // REGISTRATION section 1 "Clamp": df64 minimum units per CSS pixel at DPR 1
  function clampUpp(c) { return CLAMP_REL*Math.max(1, Math.hypot(c[0], c[1])); }
  var SPH_RHO_MAX = 1/CLAMP_REL;           // sphere mode: 1/sphR >= 1.338e-11 (sphR = sphere radius in pixels at DPR 1)
  var TORUS_FAMS = [5, 10, 12, 41];        // Amendment 1: no df64 program (theta series), f32 with LABELS.torusParam
  function hasDf64(fam) { return TORUS_FAMS.indexOf(fam) < 0; }
  var TOLP_DF64 = 1e-7;                    // the CPU's tolP (shell.js: PM.fate(M, M.omega, maxIt, delta, 1e-7))

  /* ======================= the op program ======================= */
  var PROGRAM = [
    'uniform cx ctr; uniform rl upp; uniform rl sphR; uniform float resX; uniform float resY;',
    'uniform cx uR[4]; uniform cx uM[4]; uniform cx uF6[6];',
    'uniform cx uMk[12]; uniform int uMkI[12]; uniform int nM;',
    'uniform cx uCy[32]; uniform int uCyI[32]; uniform int nCy; uniform float thCy;',
    'uniform int maxIt; uniform float delta; uniform float tolP;',
    'uniform int fam; uniform int sqp; uniform int invz; uniform int rotOn; uniform int sph; uniform int plain; uniform int uMode;',
    'uniform int mgN[4];',
    'cx A_; cx B_; cx C_; cx D_; cx E_; cx F_; cx mk[12]; bool mi[12]; int nm;',
    'bool FZI; bool MGOK; int gK; float gDj; float gTh; int gPh; int gPer; cx gArg; bool gArgI;',
    '// squared modulus of the hi parts, in float32 (the small-modulus and chart tests)',
    'float hd(cx z) { return z.re.hi*z.re.hi + z.im.hi*z.im.hi; }',
    '// complex division; the divisor is rescaled by an exact power of two (largest hi part in [1, 2))',
    'cx cd(cx a, cx b) {',
    '  float m = fmax(fabs(b.re.hi), fabs(b.im.hi));',
    '  if (m == 0.) return cdiv64(a, b);',
    '  float s = pw2(m);',
    '  return cdiv64(cscl(a, s), cscl(b, s));',
    '}',
    'cx cinv(cx z) { return cd(cc(1., 0.), z); }',
    '// chordal distance, all in df64; the float32 result is the hi part',
    'float chd(cx a, cx b) {',
    '  rl n = rsqrt(cabs2(a - b));',
    '  rl q = rsqrt((rc(1.) + cabs2(a))*(rc(1.) + cabs2(b)));',
    '  return (n/q).hi;',
    '}',
    'float chF(cx a, cx b) {',
    '  if (hd(a) > 1. && hd(b) > 1.) return chd(cinv(a), cinv(b));',
    '  return chd(a, b);',
    '}',
    'float chI(cx a) { return (rc(1.)/rsqrt(rc(1.) + cabs2(a))).hi; }',
    'float chN(cx a, bool ai, cx b, bool bi) { if (ai && bi) return 0.; if (ai) return chI(b); if (bi) return chI(a); return chF(a, b); }',
    '// z -> f(z); infinity as a flag: returns the new z, FZI = its infinity flag (z unchanged when FZI)',
    'cx fz(cx z, bool zi) {',
    '  cx num; cx den;',
    '  if (zi || hd(z) > 1.) {',
    '    cx w = cc(0., 0.); if (!zi) w = cinv(z);',
    '    cx w2 = w*w;',
    '    num = A_ + B_*w + C_*w2; den = D_ + E_*w + F_*w2;',
    '  } else {',
    '    cx z2 = z*z;',
    '    num = A_*z2 + B_*z + C_; den = D_*z2 + E_*z + F_;',
    '  }',
    '  float ln = fsqrt(hd(num)); float ld = fsqrt(hd(den));',
    '  if (ld <= 1e-30*ln || ld == 0.) { FZI = true; return z; }',
    '  if (ld < ln) { cx r = cd(den, num); if (hd(r) < 1e-28) { FZI = true; return z; } FZI = false; return cinv(r); }',
    '  FZI = false; return cd(num, den);',
    '}',
    'cx corMap(cx x, cx y, int n) {',
    '  cx one = cc(1., 0.);',
    '  cx w = cd(x + y - one, x - one); cx s = x + w; cx p = x*w;',
    '  A_ = one; B_ = -s; C_ = p; D_ = one; E_ = cc(0., 0.); F_ = cc(0., 0.);',
    '  cx om = cd(rc(2.)*p, s);',
    '  nm = n; mk[0] = cc(0., 0.); mi[0] = false; mk[1] = cc(0., 0.); mi[1] = true; mk[2] = one; mi[2] = false;',
    '  if (n >= 4) { mk[3] = y; mi[3] = false; }',
    '  for (int k = 4; k < 11; k++) { if (k >= n - 1) break; mk[k] = fz(mk[k - 1], mi[k - 1]); mi[k] = FZI; }',
    '  if (n >= 5) { mk[n - 1] = x; mi[n - 1] = false; }',
    '  return om;',
    '}',
    '// Merge_{a,b} (genus 0): P(t)/Q(t), coefficients mgc(i) (hi/lo); |t| > 32: in s = 1/t',
    'cx mgPoly(int off, int len, cx z) { cx r = cc(0., 0.); for (int k = 0; k < 64; k++) { if (k >= len) break; r = r*z + cxr(mgc(off + len - 1 - k), rc(0.)); } return r; }',
    'cx mgPolyR(int off, int len, cx s) { cx r = cc(0., 0.); for (int k = 0; k < 64; k++) { if (k >= len) break; r = r*s + cxr(mgc(off + k), rc(0.)); } return r; }',
    'cx cpowi(cx z, int e) { cx r = cc(1., 0.); bool neg = e < 0; int m = e; if (neg) m = -e; for (int k = 0; k < 64; k++) { if (k >= m) break; r = r*z; } if (neg) return cinv(r); return r; }',
    'cx mgRat(int off1, int len1, int off2, int len2, cx t) {',
    '  if (hd(t) <= 1024.) { cx q = mgPoly(off2, len2, t); if (hd(q) == 0.) { MGOK = false; return t; } MGOK = true; return cd(mgPoly(off1, len1, t), q); }',
    '  cx s = cinv(t); cx q = mgPolyR(off2, len2, s); if (hd(q) == 0.) { MGOK = false; return t; }',
    '  MGOK = true; return cd(mgPolyR(off1, len1, s), q)*cpowi(t, len1 - len2);',
    '}',
    '// fate of z: the code; gK = capture iteration (or maxIt), gDj / gTh = distance and radius at capture, gPh phase, gPer period',
    'int fate(cx z, bool zi) {',
    '  float th[12];',
    '  for (int j = 0; j < 12; j++) { if (j >= nm) break; float m = 1.; for (int i = 0; i < 12; i++) { if (i >= nm) break; if (i != j) m = fmin(m, chN(mk[j], mi[j], mk[i], mi[i])); } th[j] = delta*m; }',
    '  cx ring[32]; bool ringI[32];',
    '#glsl',
    '  LD = 0.; tconv = -1.;',
    '#end',
    '  for (int it = 0; it < 20000; it++) {',
    '    if (it >= maxIt) break;',
    '#glsl',
    '    if (jHL == 1) LD += lsd32(z.xz, zi);',
    '#end',
    '    z = fz(z, zi); zi = FZI;',
    '    for (int j = 0; j < 12; j++) { if (j >= nm) break;',
    '      float dj = chN(z, zi, mk[j], mi[j]);',
    '      if (dj < th[j]) { int ph = ((j - 1 - (it + 1)) % nm + nm) % nm; gK = it + 1; gDj = dj; gTh = th[j]; gPh = ph; return 32 + ph; } }',
    '    for (int j = 0; j < 32; j++) { if (j >= nCy) break;',
    '      float dj = chN(z, zi, uCy[j], uCyI[j] == 1);',
    '      if (dj < thCy) { int ph = ((j - (it + 1)) % nCy + nCy) % nCy; gK = it + 1; gDj = dj; gTh = thCy; gPh = ph; return 64 + ph; } }',
    '#glsl',
    '    if (uMode == 0 && it > 0) { float dc = chN32(z.xz, zi, ring[(it - 1) & 31].xz, ringI[(it - 1) & 31]);',
    '      if (tconv < 0. && dc < 1e-3) tconv = float(it); if (tconv >= 0. && dc > 1e-2) tconv = -1.; }',
    '#end',
    '    ring[it & 31] = z; ringI[it & 31] = zi;',
    '  }',
    '  for (int per = 1; per < 25; per++) {',
    '    int a = (maxIt - 1 - per + 3200) & 31; int b = (maxIt - 1) & 31;',
    '    if (chN(ring[b], ringI[b], ring[a], ringI[a]) < tolP) { gPer = per; gK = maxIt; return 1 + per; }',
    '  }',
    '  gK = maxIt; return 0;',
    '}',
    'int run() {',
    '  initG();',
    '  float qx = fragX() - .5*resX; float qy = fragY() - .5*resY;',
    '  cx p = ctr + cxr(rf(qx)*upp, rf(qy)*upp);',
    '  bool pinf = false;',
    '  if (sph == 1) {',
    '    cx q = cxr(rf(qx)/sphR, rf(qy)/sphR);',
    '    rl r2 = cabs2(q);',
    '    if (r2.hi > 1.) return 255;',
    '    rl om2 = rc(1.) - r2; if (om2.hi < 0.) om2 = rc(0.);',
    '    rl den = rc(1.) + rsqrt(om2);',
    '    p = cxr(q.re/den, q.im/den);',
    '  }',
    '  if (rotOn == 1) { cx nu = uR[0]*p + uR[1]; cx de = uR[2]*p + uR[3]; if (hd(de) <= 1e-30*fmax(hd(nu), 1e-30)) pinf = true; else p = cd(nu, de); }',
    '  if (sqp == 1) p = p*p;',
    '  if (plain == 1) return 254;',
    '  gArg = p; gArgI = pinf;',
    '  cx om = cc(0., 0.); bool ok = true; cx z0 = cc(0., 0.); bool z0i = false; cx one = cc(1., 0.);',
    '  if (fam == 0) {',
    '    A_ = uF6[0]; B_ = uF6[1]; C_ = uF6[2]; D_ = uF6[3]; E_ = uF6[4]; F_ = uF6[5]; nm = nM;',
    '    for (int j = 0; j < 12; j++) { mk[j] = uMk[j]; mi[j] = uMkI[j] == 1; }',
    '    z0 = p;',
    '    if (pinf) { if (invz == 1 && hd(uM[2]) > 0.) z0 = cd(uM[0], uM[2]); else z0i = true; }',
    '    else if (invz == 1) { cx nu = uM[0]*p + uM[1]; cx de = uM[2]*p + uM[3]; if (hd(de) < 1e-30*fmax(hd(nu), 1e-30)) z0i = true; else z0 = cd(nu, de); }',
    '    gArg = z0; gArgI = z0i;',
    '    if (uMode == 2) return 0;',
    '#glsl',
    '    if (jHL == 1) { vec2 zh = z0.xz, zv = cinv32(zh), g1 = vec2(length(dFdx(zh)), length(dFdy(zh))), g2 = vec2(length(dFdx(zv)), length(dFdy(zv)));',
    '      PIXC = (z0i || dot(zh, zh) > 1.) ? max(g2.x, g2.y)/(1. + dot(zv, zv)) : max(g1.x, g1.y)/(1. + dot(zh, zh)); }',
    '#end',
    '  } else {',
    '    if (uMode == 2) return 0;',
    '    if (pinf) return 1;',
    '    if (fam == 1) { A_ = one; B_ = cc(0., 0.); C_ = p; D_ = cc(0., 0.); E_ = cc(0., 0.); F_ = one; nm = 1; mk[0] = cc(0., 0.); mi[0] = true; om = cc(0., 0.); }',
    '    else if (fam == 2) { A_ = one; B_ = cc(0., 0.); C_ = -p; D_ = one; E_ = cc(0., 0.); F_ = cc(-1., 0.); nm = 2;',
    '      mk[0] = cc(0., 0.); mi[0] = true; mk[1] = one; mi[1] = false; om = cc(0., 0.); }',
    '    else if (fam == 3) { om = corMap(cd(p, cc(2., 0.) - p), cc(0., 0.), 3); }',
    '    else if (fam == 4) { cx y4 = cd(cc(0.1, 0.), p) + cc(0.6180339887498949, 0.); om = corMap(y4, y4, 4); }',
    '    else if (fam == 40) {',
    '      cx a = cc(0., 0.); cx b = cc(0., 0.);',
    '      int o1 = mgN[0]; int o2 = o1 + mgN[1]; int o3 = o2 + mgN[2];',
    '      a = mgRat(0, mgN[0], o1, mgN[1], p); bool okA = MGOK;',
    '      if (!okA) ok = false;',
    '      else { b = mgRat(o2, mgN[2], o3, mgN[3], p); if (!MGOK) ok = false; }',
    '      if (ok) { A_ = one; B_ = b; C_ = a; D_ = one; E_ = cc(0., 0.); F_ = cc(0., 0.); nm = 0;',
    '        if (hd(a) < 1e-30) ok = false; else if (hd(b) < 1e-30) om = one; else om = cd(rc(-2.)*a, b); }',
    '    }',
    '    else if ((fam >= 6 && fam <= 9) || fam == 11 || fam == 13 || fam == 14) {',
    '      cx a = cc(0., 0.); cx b = cc(0., 0.);',
    '      int kk = 3; if (fam <= 7 || fam == 13) kk = 2; else if (fam == 11 || fam == 14) kk = 4;',
    '      int nn = 2; if (fam == 6 || fam == 9 || fam == 11) nn = 1; else if (fam == 13) nn = 3;',
    '      if (fam == 6) { b = cinv(p); a = -b; }',
    '      else if (fam == 7) { a = cinv(one - p); b = -one; }',
    '      else if (fam == 8) { a = cinv(rc(2.)*p + cc(4., 0.)); b = cc(-0.5, 0.) - a; }',
    '      else if (fam == 13) { cx q = p*p - rc(2.)*p + rc(2.)*one; cx tm = p - one; a = cd(p - rc(2.)*one, q); b = -cd(tm*tm, q); }',
    '      else if (fam == 14) { cx q = p*(p + rc(2.)*one); cx t2 = p*p; a = cd((p + one)*(t2 + rc(3.)*p + one), q); b = -cd(rc(2.)*t2 + rc(4.)*p + one, q); }',
    '      else if (fam == 9) { cx t1 = p + one; cx q = t1*t1; a = cd(p, q); b = cd(rc(-2.)*p - one, q); }',
    '      else { cx t1 = p + one; cx q = (t1*t1)*(p*p + rc(2.)*p + rc(2.)*one); a = cd(p*(p*p + p + one), q); b = -cd((p*p)*(rc(2.)*p + rc(4.)*one) + rc(4.)*p + one, q); }',
    '      A_ = one; B_ = b; C_ = a; D_ = one; E_ = cc(0., 0.); F_ = cc(0., 0.);',
    '      if (hd(b) < 1e-30) ok = false; else om = cd(rc(-2.)*a, b);',
    '      cx w = one; bool wi = false; for (int i = 2; i < 4; i++) { if (i >= kk) break; w = fz(w, wi); wi = FZI; }',
    '      nm = nn; mk[0] = w; mi[0] = wi; if (nn >= 2) { mk[1] = fz(w, wi); mi[1] = FZI; } if (nn == 3) { mk[2] = fz(mk[1], mi[1]); mi[2] = FZI; }',
    '    }',
    '    else return 253;',
    '    z0 = om;',
    '    if (!ok || hd(om) > 1e30 || hd(B_) > 1e30 || hd(C_) > 1e30 || !(hd(om) >= 0.)) return 1;',
    '  }',
    '  return fate(z0, z0i);',
    '}'
  ].join('\n');

  /* ======================= compiler: tokenizer, parser, two emitters ======================= */
  var TYPES = { cx: 1, rl: 1, float: 1, int: 1, bool: 1, void: 1 };
  function tokenize(src) {
    var T = [], i = 0, n = src.length, line = 1;
    while (i < n) {
      var c = src[i];
      if (c === '\n') { line++; i++; continue; }
      if (/\s/.test(c)) { i++; continue; }
      if (src.startsWith('//', i)) { while (i < n && src[i] !== '\n') i++; continue; }
      if (src.startsWith('#glsl', i)) { var e = src.indexOf('#end', i); if (e < 0) throw new Error('unterminated #glsl at line ' + line);
        var raw = src.slice(i + 5, e); T.push({ k: 'raw', v: raw, line: line }); line += (raw.match(/\n/g) || []).length; i = e + 4; continue; }
      var m = /^(\d+\.\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?|\d+[eE][+-]?\d+|\d+)/.exec(src.slice(i, i + 40));
      if (m) { T.push({ k: 'num', v: m[1], line: line }); i += m[1].length; continue; }
      m = /^[A-Za-z_]\w*/.exec(src.slice(i, i + 64));
      if (m) { T.push({ k: 'id', v: m[0], line: line }); i += m[0].length; continue; }
      var two = src.substr(i, 2);
      if (['&&', '||', '==', '!=', '<=', '>=', '++'].indexOf(two) >= 0) { T.push({ k: 'op', v: two, line: line }); i += 2; continue; }
      if ('+-*/%&<>!=?:(){}[],;.'.indexOf(c) >= 0) { T.push({ k: 'op', v: c, line: line }); i++; continue; }
      throw new Error('bad character ' + c + ' at line ' + line);
    }
    T.push({ k: 'eof', v: '', line: line });
    return T;
  }
  function parse(src) {
    var T = tokenize(src), pos = 0;
    var peek = function (o) { return T[pos + (o || 0)]; };
    var next = function () { return T[pos++]; };
    var err = function (msg) { throw new Error(msg + ' at line ' + peek().line + ' near "' + peek().v + '"'); };
    var is = function (v) { return peek().v === v && peek().k !== 'num'; };
    var expect = function (v) { if (!is(v)) err('expected ' + v); return next(); };
    var ident = function () { if (peek().k !== 'id') err('expected identifier'); return next().v; };
    function primary() {
      var t = peek();
      if (t.k === 'num') { next(); return { n: 'num', v: t.v, isF: /[.eE]/.test(t.v) }; }
      if (is('(')) { next(); var e = expr(); expect(')'); return e; }
      if (t.k === 'id') { next(); if (is('(')) { next(); var args = []; if (!is(')')) { args.push(expr()); while (is(',')) { next(); args.push(expr()); } } expect(')'); return { n: 'call', f: t.v, args: args }; }
        return { n: 'name', v: t.v }; }
      err('unexpected token');
    }
    function postfix() {
      var e = primary();
      for (;;) {
        if (is('[')) { next(); var ix = expr(); expect(']'); e = { n: 'index', b: e, i: ix }; }
        else if (is('.')) { next(); e = { n: 'member', b: e, f: ident() }; }
        else return e;
      }
    }
    function unary() { if (is('-') || is('!')) { var op = next().v; return { n: 'un', op: op, e: unary() }; } return postfix(); }
    var LEVELS = [['||'], ['&&'], ['&'], ['==', '!='], ['<', '>', '<=', '>='], ['+', '-'], ['*', '/', '%']];
    function bin(l) {
      if (l === LEVELS.length) return unary();
      var e = bin(l + 1);
      while (peek().k === 'op' && LEVELS[l].indexOf(peek().v) >= 0) { var op = next().v; e = { n: 'bin', op: op, l: e, r: bin(l + 1) }; }
      return e;
    }
    function expr() { var c = bin(0); if (is('?')) { next(); var a = expr(); expect(':'); var b = expr(); return { n: 'tern', c: c, a: a, b: b }; } return c; }
    function block() { if (is('{')) { next(); var L = []; while (!is('}')) L.push(stmt()); next(); return L; } return [stmt()]; }
    function declRest(type) {     // after the type: name ([N])? (= e)? (, ...)* ;
      var out = [];
      do { var nm = ident(), size = null, init = null;
        if (is('[')) { next(); size = +next().v; expect(']'); }
        if (is('=')) { next(); init = expr(); }
        out.push({ n: 'decl', t: type, name: nm, size: size, init: init });
      } while (is(',') && next());
      expect(';');
      return out;
    }
    function stmt() {
      var t = peek();
      if (t.k === 'raw') { next(); return { n: 'raw', v: t.v }; }
      if (is('{')) return { n: 'block', b: block() };
      if (is('if')) { next(); expect('('); var c = expr(); expect(')'); var a = block(), b = null; if (is('else')) { next(); b = block(); } return { n: 'if', c: c, a: a, b: b }; }
      if (is('for')) { next(); expect('('); expect('int'); var v = ident(); expect('='); var i0 = expr(); expect(';');
        if (ident() !== v) err('for: loop variable'); expect('<'); var lim = expr(); var le = false; expect(';');
        if (ident() !== v) err('for: loop variable'); expect('++'); expect(')'); return { n: 'for', v: v, i0: i0, lim: lim, b: block() }; }
      if (is('break')) { next(); expect(';'); return { n: 'break' }; }
      if (is('return')) { next(); if (is(';')) { next(); return { n: 'ret', e: null }; } var e = expr(); expect(';'); return { n: 'ret', e: e }; }
      if (t.k === 'id' && TYPES[t.v] && peek(1).k === 'id') { next(); return { n: 'decls', d: declRest(t.v) }; }
      var lhs = expr();
      if (is('=')) { next(); var rhs = expr(); expect(';'); return { n: 'assign', l: lhs, r: rhs }; }
      expect(';'); return { n: 'expr', e: lhs };
    }
    var prog = { uniforms: [], globals: [], fns: [] };
    while (peek().k !== 'eof') {
      if (is('uniform')) { next(); var ty = next().v; declRest(ty).forEach(function (d) { prog.uniforms.push(d); }); continue; }
      var ty2 = next().v; if (!TYPES[ty2]) err('expected a type');
      if (peek(1).v === '(') { var fname = ident(); expect('('); var params = [];
        if (!is(')')) { do { var pt = next().v; params.push({ t: pt, name: ident() }); } while (is(',') && next()); }
        expect(')'); prog.fns.push({ t: ty2, name: fname, params: params, body: block() }); continue; }
      declRest(ty2).forEach(function (d) { prog.globals.push(d); });
    }
    return prog;
  }

  // exact literals: float32 values printed with the shortest round-trip double repr (exactly representable, so any correct
  // parser returns the same float32)
  var fr = Math.fround;
  function flit(x) { var s = String(fr(x)); if (s === 'Infinity' || s === '-Infinity' || s === 'NaN') throw new Error('literal ' + x); return /[.eNI]/.test(s) ? s : s + '.0'; }
  function constVal(e) { if (e.n === 'num') return +e.v; if (e.n === 'un' && e.op === '-') return -constVal(e.e); throw new Error('constant expected'); }
  function split64(x) { var hi = fr(x); return [hi, fr(x - hi)]; }

  var GT = { cx: 'vec4', rl: 'vec2', float: 'float', int: 'int', bool: 'bool', void: 'void' };
  var ZERO = { cx: { g: 'vec4(0.0)', j: 'Z4' }, rl: { g: 'vec2(0.0)', j: 'Z2' }, float: { g: '0.0', j: '0' }, int: { g: '0', j: '0' }, bool: { g: 'false', j: 'false' } };

  function emitter(prog, lang) {
    var G = lang === 'glsl';
    var funcs = {}; prog.fns.forEach(function (f) { funcs[f.name] = f; });
    funcs.initG = { t: 'void', name: 'initG', params: [] };
    var uni = {}; prog.uniforms.forEach(function (d) { uni[d.name] = d; });
    var glob = {}; prog.globals.forEach(function (d) { glob[d.name] = d; });
    var scopes = [];
    function look(name) {
      for (var i = scopes.length - 1; i >= 0; i--) if (scopes[i][name]) return scopes[i][name];
      if (glob[name]) return { t: glob[name].t, arr: glob[name].size, kind: 'global' };
      if (uni[name]) return { t: uni[name].t, arr: uni[name].size, kind: 'uniform' };
      throw new Error('unknown name ' + name);
    }
    function nameRef(name) { var v = look(name); return { s: (!G && v.kind === 'uniform' ? 'U.' : '') + name, t: v.t, arr: v.arr }; }
    var BIN = {
      glsl: { rl: { '+': 'df64_add', '-': 'df64_sub', '*': 'df64_mul', '/': 'df64_div' }, cx: { '+': 'df64_cadd', '-': 'df64_csub', '*': 'df64_cmul' } },
      js: { rl: { '+': 'E.add', '-': 'E.sub', '*': 'E.mul', '/': 'E.div' }, cx: { '+': 'E.cadd', '-': 'E.csub', '*': 'E.cmul' } } };
    function ex(e) {
      var a, b, t;
      switch (e.n) {
        case 'num':
          if (e.isF) return { s: G ? flit(+e.v) : String(fr(+e.v)), t: 'float' };
          return { s: e.v, t: 'int' };
        case 'name': if (e.v === 'true' || e.v === 'false') return { s: e.v, t: 'bool' }; var r = nameRef(e.v); if (r.arr) throw new Error('array used as value: ' + e.v); return r;
        case 'index':
          if (e.b.n !== 'name') throw new Error('index of a non-name');
          var base = nameRef(e.b.v), ix = ex(e.i); if (!base.arr) throw new Error('index of a scalar ' + e.b.v); if (ix.t !== 'int') throw new Error('non-int index');
          return { s: base.s + '[' + ix.s + ']', t: base.t };
        case 'member':
          a = ex(e.b);
          if (a.t === 'cx' && (e.f === 're' || e.f === 'im')) return { s: G ? a.s + (e.f === 're' ? '.xy' : '.zw') : (e.f === 're' ? 'RE(' : 'IM(') + a.s + ')', t: 'rl' };
          if (a.t === 'rl' && (e.f === 'hi' || e.f === 'lo')) {
            if (!G && /^(RE|IM)\(/.test(a.s)) { var inner = a.s.slice(3, -1), k = (a.s[0] === 'R' ? 0 : 2) + (e.f === 'hi' ? 0 : 1); return { s: '(' + inner + ')[' + k + ']', t: 'float' }; }
            return { s: G ? a.s + (e.f === 'hi' ? '.x' : '.y') : '(' + a.s + ')[' + (e.f === 'hi' ? 0 : 1) + ']', t: 'float' };
          }
          throw new Error('bad member .' + e.f + ' of ' + a.t);
        case 'un':
          a = ex(e.e);
          if (e.op === '!') { if (a.t !== 'bool') throw new Error('! of ' + a.t); return { s: '(!' + a.s + ')', t: 'bool' }; }
          if (a.t === 'float' || a.t === 'int') return { s: '(-' + a.s + ')', t: a.t };
          if (a.t === 'rl' || a.t === 'cx') return { s: G ? '(-' + a.s + ')' : 'NEG(' + a.s + ')', t: a.t };
          throw new Error('- of ' + a.t);
        case 'tern':
          var c = ex(e.c); a = ex(e.a); b = ex(e.b); if (c.t !== 'bool' || a.t !== b.t) throw new Error('ternary types');
          return { s: '(' + c.s + ' ? ' + a.s + ' : ' + b.s + ')', t: a.t };
        case 'bin':
          a = ex(e.l); b = ex(e.r);
          if (e.op === '&&' || e.op === '||') { if (a.t !== 'bool' || b.t !== 'bool') throw new Error(e.op + ' types'); return { s: '(' + a.s + ' ' + e.op + ' ' + b.s + ')', t: 'bool' }; }
          if (['<', '>', '<=', '>=', '==', '!='].indexOf(e.op) >= 0) {
            if (a.t !== b.t || (a.t !== 'float' && a.t !== 'int' && !(a.t === 'bool' && (e.op === '==' || e.op === '!=')))) throw new Error('comparison of ' + a.t + ', ' + b.t);
            var op = G ? e.op : (e.op === '==' ? '===' : e.op === '!=' ? '!==' : e.op); return { s: '(' + a.s + ' ' + op + ' ' + b.s + ')', t: 'bool' };
          }
          if (a.t === 'int' && b.t === 'int') {
            if (e.op === '/') return { s: G ? '(' + a.s + ' / ' + b.s + ')' : '((' + a.s + ' / ' + b.s + ') | 0)', t: 'int' };
            if (e.op === '%' || e.op === '&') return { s: '(' + a.s + ' ' + e.op + ' ' + b.s + ')', t: 'int' };
            return { s: G ? '(' + a.s + ' ' + e.op + ' ' + b.s + ')' : '((' + a.s + ' ' + e.op + ' ' + b.s + ') | 0)', t: 'int' };
          }
          if (a.t === 'float' && b.t === 'float' && '+-*/'.indexOf(e.op) >= 0) return { s: (G ? 'G(' : 'f(') + a.s + ' ' + e.op + ' ' + b.s + ')', t: 'float' };
          if (a.t === b.t && (a.t === 'rl' || a.t === 'cx') && BIN[lang][a.t][e.op]) return { s: BIN[lang][a.t][e.op] + '(' + a.s + ', ' + b.s + ')', t: a.t };
          if (e.op === '*' && ((a.t === 'rl' && b.t === 'cx') || (a.t === 'cx' && b.t === 'rl'))) {
            var C = a.t === 'cx' ? a : b, R = a.t === 'cx' ? b : a; return { s: (G ? 'cmulr(' : 'CMULR(') + C.s + ', ' + R.s + ')', t: 'cx' }; }
          throw new Error('operator ' + e.op + ' on ' + a.t + ', ' + b.t);
        case 'call': return call(e);
      }
      throw new Error('bad node ' + e.n);
    }
    function call(e) {
      var A = e.args, f = e.f, x;
      var want = function (k, ts) { if (A.length !== ts.length) throw new Error(f + ': ' + ts.length + ' arguments'); return A.map(function (q, i) { var v = ex(q); if (v.t !== ts[i]) throw new Error(f + ' argument ' + i + ': ' + v.t + ' for ' + ts[i]); return v.s; }); };
      switch (f) {
        case 'rc': x = split64(constVal(A[0])); return { s: G ? 'vec2(' + flit(x[0]) + ', ' + flit(x[1]) + ')' : '[' + x[0] + ', ' + x[1] + ']', t: 'rl' };
        case 'cc': { var re = split64(constVal(A[0])), im = split64(constVal(A[1]));
          return { s: G ? 'vec4(' + [re[0], re[1], im[0], im[1]].map(flit).join(', ') + ')' : '[' + [re[0], re[1], im[0], im[1]].join(', ') + ']', t: 'cx' }; }
        case 'rf': x = want(f, ['float']); return { s: G ? 'vec2(' + x[0] + ', 0.0)' : '[' + x[0] + ', 0]', t: 'rl' };
        case 'cxr': x = want(f, ['rl', 'rl']); return { s: G ? 'vec4(' + x[0] + ', ' + x[1] + ')' : 'CXR(' + x[0] + ', ' + x[1] + ')', t: 'cx' };
        case 'rsqrt': x = want(f, ['rl']); return { s: (G ? 'df64_sqrt(' : 'E.sqrt(') + x[0] + ')', t: 'rl' };
        case 'cabs2': x = want(f, ['cx']); return { s: (G ? 'df64_cabs2(' : 'E.cabs2(') + x[0] + ')', t: 'rl' };
        case 'cdiv64': x = want(f, ['cx', 'cx']); return { s: (G ? 'df64_cdiv(' : 'E.cdiv(') + x[0] + ', ' + x[1] + ')', t: 'cx' };
        case 'cscl': x = want(f, ['cx', 'float']); return { s: (G ? 'cscl(' : 'CSCL(') + x[0] + ', ' + x[1] + ')', t: 'cx' };
        case 'pw2': x = want(f, ['float']); return { s: (G ? 'pw2(' : 'PW2(') + x[0] + ')', t: 'float' };
        case 'fmin': x = want(f, ['float', 'float']); return { s: (G ? 'min(' : 'Math.min(') + x[0] + ', ' + x[1] + ')', t: 'float' };
        case 'fmax': x = want(f, ['float', 'float']); return { s: (G ? 'max(' : 'Math.max(') + x[0] + ', ' + x[1] + ')', t: 'float' };
        case 'fabs': x = want(f, ['float']); return { s: (G ? 'abs(' : 'Math.abs(') + x[0] + ')', t: 'float' };
        case 'fsqrt': x = want(f, ['float']); return { s: G ? 'G(sqrt(' + x[0] + '))' : 'f(Math.sqrt(' + x[0] + '))', t: 'float' };
        case 'float': x = want(f, ['int']); return { s: G ? 'float(' + x[0] + ')' : x[0], t: 'float' };
        case 'fragX': want(f, []); return { s: G ? 'gl_FragCoord.x' : 'FX', t: 'float' };
        case 'fragY': want(f, []); return { s: G ? 'gl_FragCoord.y' : 'FY', t: 'float' };
        case 'mgc': x = want(f, ['int']); return { s: G ? 'mgcf(' + x[0] + ')' : 'MGC(' + x[0] + ')', t: 'rl' };
      }
      var fn = funcs[f]; if (!fn) throw new Error('unknown function ' + f);
      var args = fn.params.map(function (p, i) { var v = ex(A[i]); if (v.t !== p.t) throw new Error(f + ' argument ' + i + ': ' + v.t + ' for ' + p.t); return v.s; });
      if (A.length !== fn.params.length) throw new Error(f + ': argument count');
      return { s: f + '(' + args.join(', ') + ')', t: fn.t };
    }
    var curFn = null;
    function stmts(L, ind) { return L.map(function (s) { return st(s, ind); }).join('\n'); }
    function st(s, ind) {
      var I = ind, v, r;
      switch (s.n) {
        case 'raw': return G ? s.v.replace(/^\n|\n$/g, '') : '';
        case 'block': scopes.push({}); r = I + '{\n' + stmts(s.b, ind + '  ') + '\n' + I + '}'; scopes.pop(); return r;
        case 'decls': return s.d.map(function (d) {
          var sc = scopes[scopes.length - 1]; sc[d.name] = { t: d.t, arr: d.size };
          if (d.size) {
            if (d.init) throw new Error('array initializer');
            return G ? I + GT[d.t] + ' ' + d.name + '[' + d.size + ']; for (int i_ = 0; i_ < ' + d.size + '; i_++) ' + d.name + '[i_] = ' + ZERO[d.t].g + ';'
                     : I + 'const ' + d.name + ' = new Array(' + d.size + ').fill(' + ZERO[d.t].j + ');';
          }
          var init = d.init ? ex(d.init) : { s: G ? ZERO[d.t].g : ZERO[d.t].j, t: d.t };
          if (init.t !== d.t) throw new Error('init of ' + d.name + ': ' + init.t + ' for ' + d.t);
          return I + (G ? GT[d.t] + ' ' : 'let ') + d.name + ' = ' + init.s + ';'; }).join('\n');
        case 'assign':
          var l = ex(s.l); r = ex(s.r); if (l.t !== r.t) throw new Error('assign ' + r.t + ' to ' + l.t + ' (' + l.s + ')');
          if (s.l.n === 'name' && look(s.l.v).kind === 'uniform') throw new Error('assign to uniform');
          return I + l.s + ' = ' + r.s + ';';
        case 'expr': return I + ex(s.e).s + ';';
        case 'if':
          v = ex(s.c); if (v.t !== 'bool') throw new Error('if on ' + v.t);
          scopes.push({}); r = I + 'if ' + (v.s[0] === '(' && balanced(v.s) ? v.s : '(' + v.s + ')') + ' {\n' + stmts(s.a, ind + '  ') + '\n' + I + '}'; scopes.pop();
          if (s.b) { scopes.push({}); r += ' else {\n' + stmts(s.b, ind + '  ') + '\n' + I + '}'; scopes.pop(); }
          return r;
        case 'for':
          var i0 = ex(s.i0), lim = ex(s.lim); if (i0.t !== 'int' || lim.t !== 'int') throw new Error('for bounds');
          scopes.push({}); scopes[scopes.length - 1][s.v] = { t: 'int' };
          r = I + 'for (' + (G ? 'int ' : 'let ') + s.v + ' = ' + i0.s + '; ' + s.v + ' < ' + lim.s + '; ' + s.v + '++) {\n' + stmts(s.b, ind + '  ') + '\n' + I + '}';
          scopes.pop(); return r;
        case 'break': return I + 'break;';
        case 'ret':
          if (!s.e) { if (curFn.t !== 'void') throw new Error('return without value in ' + curFn.name); return I + 'return;'; }
          v = ex(s.e); if (v.t !== curFn.t) throw new Error('return ' + v.t + ' from ' + curFn.name + ' (' + curFn.t + ')');
          return I + 'return ' + v.s + ';';
      }
      throw new Error('bad statement ' + s.n);
    }
    function balanced(s) { var d = 0; for (var i = 0; i < s.length; i++) { if (s[i] === '(') d++; else if (s[i] === ')') { d--; if (d === 0 && i < s.length - 1) return false; } } return d === 0; }
    function fn(f) {
      curFn = f; var sc = {}; f.params.forEach(function (p) { sc[p.name] = { t: p.t }; }); scopes = [sc];
      var head = G ? GT[f.t] + ' ' + f.name + '(' + f.params.map(function (p) { return GT[p.t] + ' ' + p.name; }).join(', ') + ')'
                   : 'function ' + f.name + '(' + f.params.map(function (p) { return p.name; }).join(', ') + ')';
      var body = stmts(f.body, '  '); scopes = []; return head + ' {\n' + body + '\n}';
    }
    var initBody = prog.globals.map(function (d) {
      if (d.size) return G ? '  for (int i_ = 0; i_ < ' + d.size + '; i_++) ' + d.name + '[i_] = ' + ZERO[d.t].g + ';' : '  ' + d.name + ' = new Array(' + d.size + ').fill(' + ZERO[d.t].j + ');';
      return '  ' + d.name + ' = ' + (G ? ZERO[d.t].g : ZERO[d.t].j) + ';'; }).join('\n');
    var decls = G ? prog.uniforms.map(function (d) { return 'uniform ' + GT[d.t] + ' ' + d.name + (d.size ? '[' + d.size + ']' : '') + ';'; }).join('\n') + '\n' +
                    prog.globals.map(function (d) { return GT[d.t] + ' ' + d.name + (d.size ? '[' + d.size + ']' : '') + ';'; }).join('\n')
                  : 'let ' + prog.globals.map(function (d) { return d.name; }).join(', ') + ';';
    var fns = (G ? 'void initG() {\n' : 'function initG() {\n') + initBody + '\n}\n' + prog.fns.map(fn).join('\n');
    return { decls: decls, fns: fns };
  }
  var _compiled = null;
  function compile() {
    if (_compiled) return _compiled;
    var prog = parse(PROGRAM);
    _compiled = { glsl: emitter(prog, 'glsl'), js: emitter(prog, 'js'), prog: prog };
    return _compiled;
  }

  /* ======================= GLSL around the program ======================= */
  // helpers used by the program (GLSL side; their JS twins are in EMU_HELPERS)
  var GLSL_HELPERS = [
    'vec4 cmulr(vec4 c, vec2 r) { return vec4(df64_mul(c.xy, r), df64_mul(c.zw, r)); }',
    'vec4 cscl(vec4 z, float s) { return vec4(G(z.x*s), G(z.y*s), G(z.z*s), G(z.w*s)); }',
    'float pw2(float m) { int e = int((floatBitsToUint(m) >> 23) & 255u); int be = clamp(254 - e, 1, 254); return uintBitsToFloat(uint(be) << 23); }',
    'uniform vec4 mgC2[256];   // Merge coefficients: (hi_2k, lo_2k, hi_2k+1, lo_2k+1)',
    'vec2 mgcf(int i) { vec4 v = mgC2[i >> 1]; return (i & 1) == 0 ? v.xy : v.zw; }'
  ].join('\n');
  // GLSL-only: colors, shading, J highlight (float32 on hi parts; never part of the fate code)
  var GLSL_COLOR = [
    'uniform vec3 CAP[9]; uniform int flatPal; uniform int bands; uniform int perCol; uniform int jHL;',
    'float LD = 0.; float tconv = -1.; float PIXC = 0.;',
    'vec2 cm32(vec2 a, vec2 b){ return vec2(a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x); }',
    'vec2 cinv32(vec2 z){ return vec2(z.x, -z.y)/dot(z, z); }',
    'float chF32(vec2 a, vec2 b){ float A = dot(a, a), B = dot(b, b);',
    '  if (A > 1. && B > 1.) { vec2 ia = cinv32(a), ib = cinv32(b); return length(ia - ib)/sqrt((1. + dot(ia, ia))*(1. + dot(ib, ib))); }',
    '  return length(a - b)/sqrt((1. + A)*(1. + B)); }',
    'float chI32(vec2 a){ return 1./sqrt(1. + dot(a, a)); }',
    'float chN32(vec2 a, bool ai, vec2 b, bool bi){ if (ai && bi) return 0.; if (ai) return chI32(b); if (bi) return chI32(a); return chF32(a, b); }',
    'float lsd32(vec2 z, bool zi){ vec2 A = A_.xz, B = B_.xz, C = C_.xz, D = D_.xz, E = E_.xz, F = F_.xz;',
    '  vec2 w = z, N, Dn, Np, Dp; bool inv = zi || dot(z, z) > 1.; if (inv) w = zi ? vec2(0.) : cinv32(z);',
    '  if (inv) { N = A + cm32(B, w) + cm32(C, cm32(w, w)); Dn = D + cm32(E, w) + cm32(F, cm32(w, w)); Np = B + 2.*cm32(C, w); Dp = E + 2.*cm32(F, w); }',
    '  else { N = cm32(A, cm32(w, w)) + cm32(B, w) + C; Dn = cm32(D, cm32(w, w)) + cm32(E, w) + F; Np = 2.*cm32(A, w) + B; Dp = 2.*cm32(D, w) + E; }',
    '  float s = max(max(length(N), length(Dn)), 1e-30); N /= s; Dn /= s; Np /= s; Dp /= s;',
    '  return log(max(length(cm32(Np, Dn) - cm32(N, Dp)), 1e-30)) + log(1. + dot(w, w)) - log(max(dot(N, N) + dot(Dn, Dn), 1e-30)); }',
    'vec3 shadeT(vec3 c, float t){',
    '  float s = flatPal == 1 ? 1. : max(.3, min(1., 1. - .6*log(1. + t)/log(81.)));',
    '  if (bands == 1) s *= .72 + .28*cos(.55*t);',
    '  return (c*s + 20.*(1. - s))/255.; }',
    'vec3 perColor(int per){ if (per == 2) return vec3(214.,170.,170.)/255.; if (per == 3) return vec3(170.,205.,175.)/255.; if (per == 4) return vec3(170.,185.,225.)/255.; if (per == 5) return vec3(225.,212.,160.)/255.; if (per == 6) return vec3(200.,172.,220.)/255.; if (per == 7) return vec3(160.,210.,212.)/255.; if (per == 8) return vec3(228.,190.,150.)/255.; if (per == 9) return vec3(190.,200.,140.)/255.; return vec3(163.)/255.; }',
    'vec3 greyT(float base, float t){ float v = base; if (bands == 1) v = base*(.78 + .22*cos(.5*t)) + 12.*(1. - exp(-.02*t)); return vec3(v)/255.; }',
    'vec3 jMark(vec3 c, float L, float th){ if (jHL == 1 && th*exp(-min(L, 80.)) < 1.5*PIXC) return vec3(1.); return c; }'
  ].join('\n');
  var N_ECHO = 1 + 1 + 4 + 4 + 6 + 12 + 32 + 256;
  var MAIN_GLSL = [
    'void main(){',
    '  if (uMode == 3) { int i = int(gl_FragCoord.x);',
    '    if (i == 0) o = ctr; else if (i == 1) o = vec4(upp, sphR); else if (i < 6) o = uR[i - 2]; else if (i < 10) o = uM[i - 6];',
    '    else if (i < 16) o = uF6[i - 10]; else if (i < 28) o = uMk[i - 16]; else if (i < 60) o = uCy[i - 28]; else if (i < ' + N_ECHO + ') o = mgC2[i - 60];',
    '    else o = vec4(0.); return; }',
    '  int code = run();',
    '  if (uMode == 2) { o = code >= 254 ? vec4(uintBitsToFloat(0x7fc00000u | uZero)) : (gArgI ? vec4(uintBitsToFloat(0x7f800000u | uZero)) : gArg); return; }',
    '  if (uMode == 1) { o = vec4(float(code)/255., float(min(gK, 255))/255., 0., 1.); return; }',
    '  vec3 c = vec3(18.)/255.;',
    '  if (code == 255) c = vec3(17./255.);',
    '  else if (code == 254) c = vec3(.94, .93, .90);',
    '  else if (code == 1 || code == 253) c = vec3(85., 20., 20.)/255.;',
    '  else if (code >= 64) { float ts = float(gK) - log2(max(1., log(max(gDj, 1e-30))/log(gTh)));',
    '    vec3 c0 = nCy == 1 ? vec3(150.) : mix(CAP[gPh % 9], vec3(225.), .28); c = jMark(shadeT(c0, max(ts, 0.)), LD, gTh); }',
    '  else if (code >= 32) { float ts = float(gK) - log2(max(1., log(max(gDj, 1e-30))/log(gTh))); c = jMark(shadeT(CAP[gPh % 9], max(ts, 0.)), LD, gTh); }',
    '  else if (code >= 2) c = gPer == 1 ? greyT(85., max(tconv, 0.)) : (perCol == 1 ? perColor(gPer) : greyT(163., float(maxIt)));',
    '  o = vec4(c, 1.);',
    '}'
  ].join('\n');
  var VS = '#version 300 es\nin vec2 p; void main(){ gl_Position = vec4(p, 0., 1.); gl_PointSize = 1.; }';
  function fragSource(DF64GLSL) {
    var C = compile().glsl;
    return ['#version 300 es', 'precision highp float;', 'precision highp int;',
      '// glsl_df64.js: plane / dynamical pane in df64 (about 46 bits). ' + LABELS.df64 + '.',
      DF64GLSL, 'out vec4 o;', C.decls, GLSL_HELPERS, GLSL_COLOR, C.fns, MAIN_GLSL].join('\n');
  }
  // fragment uniform vectors of the df64 program (arrays: one slot per element); budget check against MAX_FRAGMENT_UNIFORM_VECTORS
  function uniformVectors() { return 1 + 1 + 1 + 2 + 4 + 4 + 6 + 12 + 12 + 1 + 32 + 32 + 3 + 3 + 7 + 4 + 256 + 9 + 5 + 1; }

  /* ======================= uniforms (pack) ======================= */
  /* S: the state in float64, as PlaneView assembles it (doubles everywhere): res [GW, GH], ctr [re, im], upp, sphR, rot (null or
   * the 2x2 complex matrix pixel w -> chart t, i.e. Rinv), sph, plain, maxIt, delta, tolP, bands, perCol, and rec: every value
   * the page's setUniforms callback set, by uniform name (fam, sqp, invz, mA..mD, uA..uF, uMk (Float64Array), uMkI, nM, uCy,
   * uCyI, nCy, thCy, jHL, CAP, flatPal, mgC (Float64Array), mgN). opts.droplo: lo parts of the center ctr, the six map
   * coefficients uA..uF and the Merge coefficients mgC zeroed (REGISTRATION section 2 negative control). Returns the
   * uniforms exactly as uploaded (Float32Array / Int32Array / float32 numbers) and src: the float64 value behind each echo vec4. */
  function pack(S, opts) {
    opts = opts || {}; var dl = !!opts.droplo, rec = S.rec || {};
    var get = function (k, d) { return rec[k] !== undefined ? rec[k] : (S[k] !== undefined ? S[k] : d); };
    var sp = function (x, drop) { var s = split64(+x || 0); return drop ? [s[0], 0] : s; };
    var cpx = function (z, drop) { z = z || [0, 0]; var a = sp(z[0], drop), b = sp(z[1], drop); return [a[0], a[1], b[0], b[1]]; };
    var vecs = function (list, drop) { var out = new Float32Array(4*list.length); list.forEach(function (z, i) { out.set(cpx(z, drop), 4*i); }); return out; };
    var pairs = function (arr, n) { var out = []; for (var j = 0; j < n; j++) out.push(arr && arr.length >= 2*j + 2 ? [arr[2*j], arr[2*j + 1]] : [0, 0]); return out; };
    var ints = function (arr, n) { var out = new Int32Array(n); if (arr) for (var j = 0; j < Math.min(n, arr.length); j++) out[j] = arr[j] | 0; return out; };
    var rot = S.rot, R = rot ? rot : [[1, 0], [0, 0], [0, 0], [1, 0]];
    var M4 = ['mA', 'mB', 'mC', 'mD'].map(function (k) { return get(k, [0, 0]); });
    var F6 = ['uA', 'uB', 'uC', 'uD', 'uE', 'uF'].map(function (k) { return get(k, [0, 0]); });
    var mk = pairs(get('uMk', null), 12), cy = pairs(get('uCy', null), 32);
    var mg = get('mgC', null), mgArr = new Float32Array(1024), mgSrc = [];
    for (var k = 0; k < 512; k++) { var v = mg && k < mg.length ? +mg[k] : 0, s = sp(v, dl); mgArr[2*k] = s[0]; mgArr[2*k + 1] = s[1]; mgSrc.push(v); }
    var ctr = S.ctr, upp = S.upp, sphR = S.sphR || 1, res = S.res;
    var u = {
      ctr: new Float32Array(cpx(ctr, dl)), upp: new Float32Array(sp(upp, false)), sphR: new Float32Array(sp(sphR, false)),
      resX: fr(res[0]), resY: fr(res[1]),
      uR: vecs(R, false), uM: vecs(M4, false), uF6: vecs(F6, dl), uMk: vecs(mk, false), uMkI: ints(get('uMkI', null), 12), nM: get('nM', 0) | 0,
      uCy: vecs(cy, false), uCyI: ints(get('uCyI', null), 32), nCy: get('nCy', 0) | 0, thCy: fr(+get('thCy', 0)),
      maxIt: get('maxIt', 400) | 0, delta: fr(+get('delta', 1e-3)), tolP: fr(+get('tolP', TOLP_DF64)),
      fam: get('fam', 0) | 0, sqp: get('sqp', 0) | 0, invz: get('invz', 0) | 0, rotOn: rot ? 1 : 0, sph: S.sph ? 1 : 0, plain: get('plain', 0) | 0,
      mgN: ints(get('mgN', null), 4), mgC2: mgArr,
      CAP: new Float32Array(get('CAP', new Float32Array(27))), flatPal: get('flatPal', 0) | 0, bands: get('bands', 0) | 0, perCol: get('perCol', 0) | 0, jHL: get('jHL', 0) | 0,
      droplo: dl
    };
    // the float64 values behind each echo vec4 (ECHO order): complex [re, im]; the scale vec4 is [upp, sphR]
    u.src = [ctr.slice(), [upp, sphR]].concat(R.map(function (z) { return z.slice(); }), M4.map(function (z) { return z.slice(); }), F6.map(function (z) { return z.slice(); }), mk, cy);
    for (k = 0; k < 256; k++) u.src.push([mgSrc[2*k], mgSrc[2*k + 1]]);
    return u;
  }
  function echoNames() {
    var n = ['ctr', 'upp|sphR'], j;
    for (j = 0; j < 4; j++) n.push('uR[' + j + ']'); for (j = 0; j < 4; j++) n.push('uM[' + j + ']'); for (j = 0; j < 6; j++) n.push('uF6[' + j + ']');
    for (j = 0; j < 12; j++) n.push('uMk[' + j + ']'); for (j = 0; j < 32; j++) n.push('uCy[' + j + ']'); for (j = 0; j < 256; j++) n.push('mgC2[' + j + ']');
    return n;
  }
  /* the packed hi/lo uniforms in ECHO order, one Float32Array (4 per vec4) */
  function echoArray(u) {
    var out = new Float32Array(4*N_ECHO);
    out.set(u.ctr, 0); out.set([u.upp[0], u.upp[1], u.sphR[0], u.sphR[1]], 4); out.set(u.uR, 8); out.set(u.uM, 24); out.set(u.uF6, 40);
    out.set(u.uMk, 64); out.set(u.uCy, 112); out.set(u.mgC2, 240);
    return out;
  }

  /* ======================= WebGL2 renderer of the df64 program ======================= */
  function Renderer(gl, attribLoc) {
    this.gl = gl; this.ok = false; this.error = null; this.attribLoc = attribLoc || 0;
    var isGL2 = typeof WebGL2RenderingContext !== 'undefined' && gl instanceof WebGL2RenderingContext;
    if (!isGL2) { this.error = 'the df64 program needs WebGL2 (this context is WebGL1)'; return; }
    if (typeof window === 'undefined' || !window.DF64 || !window.DF64.GLSL) { this.error = 'df64.js did not load'; return; }
    this.maxVec = gl.getParameter(gl.MAX_FRAGMENT_UNIFORM_VECTORS);
    this.need = uniformVectors();
    if (this.need > this.maxVec) { this.error = 'the df64 program needs ' + this.need + ' fragment uniform vectors; this device allows ' + this.maxVec; return; }
    this.ok = true;
  }
  Renderer.prototype.build = function () {               // compile + link (lazily, on first use); false with this.error
    if (this.prog) return true; if (!this.ok) return false;
    var gl = this.gl, self = this;
    var sh = function (type, src) { var s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) { self.error = 'df64 shader compile error: ' + gl.getShaderInfoLog(s); gl.deleteShader(s); return null; } return s; };
    var src = fragSource(window.DF64.GLSL), vs = sh(gl.VERTEX_SHADER, VS); if (!vs) { this.ok = false; return false; }
    var fs = sh(gl.FRAGMENT_SHADER, src); if (!fs) { gl.deleteShader(vs); this.ok = false; return false; }
    var p = gl.createProgram(); gl.attachShader(p, vs); gl.attachShader(p, fs); gl.bindAttribLocation(p, this.attribLoc, 'p'); gl.linkProgram(p);
    gl.deleteShader(vs); gl.deleteShader(fs);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) { this.error = 'df64 shader link error: ' + gl.getProgramInfoLog(p); gl.deleteProgram(p); this.ok = false; return false; }
    this.prog = p; this.src = src; this.loc = {};
    ['ctr', 'upp', 'sphR', 'resX', 'resY', 'uR', 'uM', 'uF6', 'uMk', 'uMkI', 'nM', 'uCy', 'uCyI', 'nCy', 'thCy', 'maxIt', 'delta', 'tolP', 'fam', 'sqp', 'invz',
     'rotOn', 'sph', 'plain', 'uMode', 'mgN', 'mgC2', 'CAP', 'flatPal', 'bands', 'perCol', 'jHL', 'uZero'].forEach(function (n) {
      self.loc[n] = gl.getUniformLocation(p, n) || gl.getUniformLocation(p, n + '[0]'); });
    this.cbf = gl.getExtension('EXT_color_buffer_float');
    this.buf = gl.createBuffer();
    return true;
  };
  Renderer.prototype.upload = function (u, mode) {
    var gl = this.gl, L = this.loc;
    gl.useProgram(this.prog);
    gl.uniform1ui(L.uZero, 0);
    gl.uniform4fv(L.ctr, u.ctr); gl.uniform2fv(L.upp, u.upp); gl.uniform2fv(L.sphR, u.sphR); gl.uniform1f(L.resX, u.resX); gl.uniform1f(L.resY, u.resY);
    gl.uniform4fv(L.uR, u.uR); gl.uniform4fv(L.uM, u.uM); gl.uniform4fv(L.uF6, u.uF6); gl.uniform4fv(L.uMk, u.uMk); gl.uniform1iv(L.uMkI, u.uMkI); gl.uniform1i(L.nM, u.nM);
    gl.uniform4fv(L.uCy, u.uCy); gl.uniform1iv(L.uCyI, u.uCyI); gl.uniform1i(L.nCy, u.nCy); gl.uniform1f(L.thCy, u.thCy);
    gl.uniform1i(L.maxIt, u.maxIt); gl.uniform1f(L.delta, u.delta); gl.uniform1f(L.tolP, u.tolP);
    gl.uniform1i(L.fam, u.fam); gl.uniform1i(L.sqp, u.sqp); gl.uniform1i(L.invz, u.invz); gl.uniform1i(L.rotOn, u.rotOn); gl.uniform1i(L.sph, u.sph); gl.uniform1i(L.plain, u.plain);
    gl.uniform1iv(L.mgN, u.mgN); gl.uniform4fv(L.mgC2, u.mgC2);
    gl.uniform3fv(L.CAP, u.CAP); gl.uniform1i(L.flatPal, u.flatPal); gl.uniform1i(L.bands, u.bands); gl.uniform1i(L.perCol, u.perCol); gl.uniform1i(L.jHL, u.jHL);
    gl.uniform1i(L.uMode, mode);
  };
  /* the page picture (mode 0) with the pane's own vertex buffer (full-screen triangle) bound by the caller */
  Renderer.prototype.drawPage = function (u) { this.upload(u, 0); this.gl.drawArrays(this.gl.TRIANGLES, 0, 3); };
  Renderer.prototype.target = function (w, h, f32) {
    var gl = this.gl, tex = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, tex);
    if (f32) gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, w, h, 0, gl.RGBA, gl.FLOAT, null);
    else gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, w, h, 0, gl.RGBA, gl.UNSIGNED_BYTE, null);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    var fb = gl.createFramebuffer(); gl.bindFramebuffer(gl.FRAMEBUFFER, fb);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, tex, 0);
    var st = gl.checkFramebufferStatus(gl.FRAMEBUFFER);
    return { tex: tex, fb: fb, ok: st === gl.FRAMEBUFFER_COMPLETE, status: st };
  };
  Renderer.prototype.release = function (t) { var gl = this.gl; gl.bindFramebuffer(gl.FRAMEBUFFER, null); gl.deleteFramebuffer(t.fb); gl.deleteTexture(t.tex); };
  // draw vertices v (Float32Array, clip coordinates) with this program's own buffer at the shared attribute location; restore the pane's buffer after
  Renderer.prototype.drawVerts = function (v, prim, n) {
    var gl = this.gl, prev = gl.getParameter(gl.ARRAY_BUFFER_BINDING);
    gl.bindBuffer(gl.ARRAY_BUFFER, this.buf); gl.bufferData(gl.ARRAY_BUFFER, v, gl.STREAM_DRAW);
    gl.enableVertexAttribArray(this.attribLoc); gl.vertexAttribPointer(this.attribLoc, 2, gl.FLOAT, false, 0, 0);
    gl.drawArrays(prim, 0, n);
    gl.bindBuffer(gl.ARRAY_BUFFER, prev); gl.vertexAttribPointer(this.attribLoc, 2, gl.FLOAT, false, 0, 0);
  };
  /* single pixels (col, row; row 0 = bottom) of a w x h buffer, drawn as points; mode 1 (flat, RGBA8) or 2 (debug, RGBA32F).
   * Returns per pixel mode 1: {code, k}; mode 2: [re.hi, re.lo, im.hi, im.lo]. */
  Renderer.prototype.readPixelsAt = function (pixels, w, h, u, mode, chunk) {
    if (!this.build()) return { error: this.error };
    var gl = this.gl, f32 = mode !== 1;
    if (f32 && !this.cbf) return { error: 'EXT_color_buffer_float unavailable (RGBA32F readback)' };
    var t = this.target(w, h, f32); if (!t.ok) { this.release(t); return { error: 'framebuffer status ' + t.status }; }
    this.upload(u, mode); gl.viewport(0, 0, w, h);
    chunk = chunk || 256; var one = f32 ? new Float32Array(4) : new Uint8Array(4);
    for (var i0 = 0; i0 < pixels.length; i0 += chunk) {
      var n = Math.min(chunk, pixels.length - i0), v = new Float32Array(2*n);
      for (var i = 0; i < n; i++) { var q = pixels[i0 + i]; v[2*i] = (q[0] + 0.5)/w*2 - 1; v[2*i + 1] = (q[1] + 0.5)/h*2 - 1; }
      this.drawVerts(v, gl.POINTS, n);
      gl.readPixels(pixels[i0][0], pixels[i0][1], 1, 1, gl.RGBA, f32 ? gl.FLOAT : gl.UNSIGNED_BYTE, one);
    }
    var all = f32 ? new Float32Array(4*w*h) : new Uint8Array(4*w*h);
    gl.readPixels(0, 0, w, h, gl.RGBA, f32 ? gl.FLOAT : gl.UNSIGNED_BYTE, all);
    var out = pixels.map(function (q) { var o = 4*(q[1]*w + q[0]); return f32 ? [all[o], all[o + 1], all[o + 2], all[o + 3]] : { code: all[o], k: all[o + 1] }; });
    var err = gl.getError(); this.release(t);
    return { out: out, glError: err };
  };
  /* mode 3: the hi/lo uniforms as the shader reads them, one vec4 per pixel of an N_ECHO x 1 RGBA32F target */
  Renderer.prototype.readEcho = function (u) {
    if (!this.build()) return { error: this.error };
    var gl = this.gl; if (!this.cbf) return { error: 'EXT_color_buffer_float unavailable (RGBA32F readback)' };
    var t = this.target(N_ECHO, 1, true); if (!t.ok) { this.release(t); return { error: 'framebuffer status ' + t.status }; }
    this.upload(u, 3); gl.viewport(0, 0, N_ECHO, 1);
    this.drawVerts(new Float32Array([-1, -1, 3, -1, -1, 3]), gl.TRIANGLES, 3);
    var px = new Float32Array(4*N_ECHO); gl.readPixels(0, 0, N_ECHO, 1, gl.RGBA, gl.FLOAT, px);
    var err = gl.getError(); this.release(t);
    return { out: px, names: echoNames(), glError: err };
  };

  /* ======================= the JS emulation (df64_emu.js; float32 steps with Math.fround) ======================= */
  var EMU_HELPERS = [
    'const f = E.f, Z2 = [0, 0], Z4 = [0, 0, 0, 0];',
    'const RE = z => [z[0], z[1]], IM = z => [z[2], z[3]], CXR = (a, b) => [a[0], a[1], b[0], b[1]], NEG = a => a.map(v => -v);',
    'const CMULR = (c, r) => CXR(E.mul(RE(c), r), E.mul(IM(c), r));',
    'const CSCL = (z, s) => z.map(v => f(v*s));',
    'const BUF = new DataView(new ArrayBuffer(4));',
    'const PW2 = m => { BUF.setFloat32(0, m); const e = (BUF.getUint32(0) >>> 23) & 255, be = Math.min(254, Math.max(1, 254 - e)); BUF.setUint32(0, be << 23); return BUF.getFloat32(0); };',
    'const MGC = i => [U.mgC2[2*i], U.mgC2[2*i + 1]];',
    'let U = null, FX = 0, FY = 0;'
  ].join('\n');
  function emuSource() {
    var C = compile().js;
    return EMU_HELPERS + '\n' + C.decls + '\n' + C.fns + '\n' +
      'return { run: function (u, fx, fy) { U = u; FX = f(fx); FY = f(fy); const code = run(); ' +
      'return { code: code, k: Math.min(gK, 255), K: gK, arg: gArg, argI: gArgI, per: gPer, ph: gPh }; } };';
  }
  /* E = require('df64_emu.js'). run(u, fx, fy): the flat output (code, k) and the debug point at the pixel center (fx, fy) =
   * gl_FragCoord, u = pack(...) exactly as uploaded; uMode is taken from u.uMode (default 1: the fate is computed). */
  function makeEmulation(E) {
    var api = new Function('E', emuSource())(E);   // eslint-disable-line no-new-func
    var c4 = function (a) { var o = []; for (var i = 0; i < a.length; i += 4) o.push([a[i], a[i + 1], a[i + 2], a[i + 3]]); return o; };
    var shape = function (u, mode) { return { ctr: Array.from(u.ctr), upp: Array.from(u.upp), sphR: Array.from(u.sphR), resX: u.resX, resY: u.resY,
      uR: c4(u.uR), uM: c4(u.uM), uF6: c4(u.uF6), uMk: c4(u.uMk), uMkI: Array.from(u.uMkI), nM: u.nM, uCy: c4(u.uCy), uCyI: Array.from(u.uCyI), nCy: u.nCy, thCy: u.thCy,
      maxIt: u.maxIt, delta: u.delta, tolP: u.tolP, fam: u.fam, sqp: u.sqp, invz: u.invz, rotOn: u.rotOn, sph: u.sph, plain: u.plain, uMode: mode === undefined ? 1 : mode,
      mgN: Array.from(u.mgN), mgC2: u.mgC2 }; };
    return { run: function (u, fx, fy, mode) { return api.run(shape(u, mode), fx, fy); }, source: emuSource() };
  }

  return { LABELS: LABELS, CLAMP_REL: CLAMP_REL, clampUpp: clampUpp, SPH_RHO_MAX: SPH_RHO_MAX, TORUS_FAMS: TORUS_FAMS, hasDf64: hasDf64,
           TOLP_DF64: TOLP_DF64, PROGRAM: PROGRAM, parse: parse, compile: compile, fragSource: fragSource, VS: VS, uniformVectors: uniformVectors,
           N_ECHO: N_ECHO, echoNames: echoNames, echoArray: echoArray, split64: split64, pack: pack, Renderer: Renderer,
           makeEmulation: makeEmulation, emuSource: emuSource };
});
