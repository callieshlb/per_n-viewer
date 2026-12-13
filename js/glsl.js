// E96: fragment shaders (WebGL2, single precision) for the plane / torus parameter panes and the dynamical plane.
// Same coloring as the E92-E94 live viewers: capture into the marked cycle colored by phase (j - t) mod n and shaded by
// time t; attracting fixed point dark gray; other attracting cycle light gray; undecided (bifurcation locus / Julia set)
// near-black; degenerate / overflow dark red. Port of PM.fz / PM.fate (pern_math.js, double) with infinity flags.
'use strict';
var GLSL = (function () {
  var HEAD = `#version 300 es
precision highp float;
uniform vec2 res; uniform vec2 ctr; uniform float upp;           // view: center, units per pixel
uniform int maxIt; uniform float delta; uniform float tolP; uniform int fam; uniform int nM; uniform int sqp;
uniform vec2 uA, uB, uC, uD, uE, uF; uniform vec2 uMk[12]; uniform int uMkI[12];   // dynamical-plane map (mode 0)
uniform float W1, W2, qn, e1; uniform int invz; uniform vec2 mA, mB, mC, mD;
uniform int rotOn; uniform vec2 rA, rB, rC, rD; uniform int sph; uniform float sphR;   // sph: 3D S^2 view (log.md part (b))                 // sphere rotation (log.md "Sphere rotation and g=0 fixes"): pixel w -> chart t = (rA w + rB)/(rC w + rD)
uniform vec2 uCy[32]; uniform int uCyI[32]; uniform int nCy; uniform float thCy; uniform int jHL;   // dynamical pane: the attracting cycle of the free critical orbit (if not the marked one); J highlight   // invz: pixel w -> z = (mA w + mB)/(mC w + mD)                                    // Per_5 torus
uniform int tor; uniform vec3 tM0, tM1, tM2; uniform vec2 tRr, tW1, tW2; uniform float tS, tPsi, tK; uniform int tConf; uniform vec2 tOff;   // 3D torus view (log.md "3D torus view")
uniform int cyl; uniform vec2 cz, cA, cB, cC, cD; uniform float cupp, cS, cL; uniform vec3 cM0, cM1, cM2;   // cylinder view (log.md "Conformal infinite-cylinder view")
out vec4 o;
vec2 cm(vec2 a, vec2 b){ return vec2(a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x); }
vec2 cd(vec2 a, vec2 b){ float q = dot(b, b); if (q > 1e38 || (q < 1e-30 && q > 0.)) { float s = max(abs(b.x), abs(b.y)); a /= s; b /= s; q = dot(b, b); }   // rescaled only where |b|^2 overflows float32 (or is subnormal-small); unchanged otherwise
  return vec2(a.x*b.x + a.y*b.y, a.y*b.x - a.x*b.y)/q; }
vec2 cinv(vec2 z){ return vec2(z.x, -z.y)/dot(z, z); }
float chF(vec2 a, vec2 b){ float A = dot(a, a), B = dot(b, b);
  if (A > 1. && B > 1.) { vec2 ia = cinv(a), ib = cinv(b); return length(ia - ib)/sqrt((1. + dot(ia, ia))*(1. + dot(ib, ib))); }
  return length(a - b)/sqrt((1. + A)*(1. + B)); }
float chI(vec2 a){ return 1./sqrt(1. + dot(a, a)); }
float chN(vec2 a, bool ai, vec2 b, bool bi){ if (ai && bi) return 0.; if (ai) return chI(b); if (bi) return chI(a); return chF(a, b); }
vec2 A_, B_, C_, D_, E_, F_; vec2 mk[12]; bool mi[12]; int nm;
// Merge_{a,b} pages (runs/2026-12-12-MERGE/pages): generic families. mgN[0..3] = lengths of the four coefficient blocks in mgC
// (mrat: PA, QA, PB, QB ascending; mell: NA, DA, NB, DB as triples i, j, c of c X^i Y^j); mgL = W1, W2.x, W2.y, tau.x, tau.y, e1; mgT = t3 t4.
uniform float mgC[512]; uniform int mgN[4]; uniform float mgL[6]; uniform vec2 mgT;
vec2 mgPoly(int off, int len, vec2 z){ vec2 r = vec2(0.); for (int k = 0; k < 64; k++) { if (k >= len) break; r = cm(r, z) + vec2(mgC[off + len - 1 - k], 0.); } return r; }
vec2 mgPolyR(int off, int len, vec2 s){ vec2 r = vec2(0.); for (int k = 0; k < 64; k++) { if (k >= len) break; r = cm(r, s) + vec2(mgC[off + k], 0.); } return r; }   // s^(len-1) P(1/s)
vec2 cpowi(vec2 z, int e){ vec2 r = vec2(1., 0.); bool neg = e < 0; int m = neg ? -e : e; for (int k = 0; k < 64; k++) { if (k >= m) break; r = cm(r, z); } return neg ? cinv(r) : r; }
// P(t)/Q(t) with P at off1 (len1), Q at off2 (len2); |t| > 32: in s = 1/t (no float32 overflow at any |t|); |t| <= 32: as before (bit-identical)
bool mgRat(int off1, int len1, int off2, int len2, vec2 t, out vec2 r){
  if (dot(t, t) <= 1024.) { vec2 q = mgPoly(off2, len2, t); if (dot(q, q) == 0.) return false; r = cd(mgPoly(off1, len1, t), q); return true; }
  vec2 s = cinv(t), q = mgPolyR(off2, len2, s); if (dot(q, q) == 0.) return false; r = cm(cd(mgPolyR(off1, len1, s), q), cpowi(t, len1 - len2)); return true; }
vec2 mgPoly2(int off, int len, vec2 x, vec2 y){ vec2 r = vec2(0.); for (int k = 0; k < 170; k++) { if (k >= len) break; int i = int(mgC[off + 3*k]), j = int(mgC[off + 3*k + 1]);
    vec2 t = vec2(mgC[off + 3*k + 2], 0.); for (int a = 0; a < 16; a++) { if (a >= i) break; t = cm(t, x); } for (int b = 0; b < 16; b++) { if (b >= j) break; t = cm(t, y); } r += t; } return r; }
vec2 mgQp(float x){ float m = exp(-3.14159265358979*mgL[4]*x), ph = 3.14159265358979*mgL[3]*x; return m*vec2(cos(ph), sin(ph)); }
vec2 csinG(vec2 z){ return vec2(sin(z.x)*cosh(z.y), cos(z.x)*sinh(z.y)); }
vec2 ccosG(vec2 z){ return vec2(cos(z.x)*cosh(z.y), -sin(z.x)*sinh(z.y)); }
vec2 mgWp(vec2 u, out bool pole){
  float ry = floor(u.y/mgL[2] + .5); u -= ry*vec2(mgL[1], mgL[2]); u.x -= mgL[0]*floor(u.x/mgL[0] + .5);
  pole = dot(u, u) < 1e-12; vec2 v = 3.14159265358979*u/mgL[0], t1 = vec2(0.), t2 = vec2(0.);
  for (int n = 0; n < 12; n++) { float fn = float(n); vec2 qq = mgQp((fn + .5)*(fn + .5)), arg = (2.*fn + 1.)*v;
    t1 += cm(qq, csinG(arg))*2.*((n & 1) == 1 ? -1. : 1.); t2 += cm(qq, ccosG(arg))*2.; }
  vec2 R = cm(cd(t2, t1), mgT); float k = 3.14159265358979/mgL[0]; return vec2(mgL[5], 0.) + cm(R, R)*k*k;
}

// z' = f(z); infinity as a flag
void fz(inout vec2 z, inout bool zi){
  vec2 num, den;
  if (zi || dot(z, z) > 1.) { vec2 w = zi ? vec2(0.) : cinv(z), w2 = cm(w, w);
    num = A_ + cm(B_, w) + cm(C_, w2); den = D_ + cm(E_, w) + cm(F_, w2); }
  else { vec2 z2 = cm(z, z); num = cm(A_, z2) + cm(B_, z) + C_; den = cm(D_, z2) + cm(E_, z) + F_; }
  float ln = length(num), ld = length(den);
  if (ld <= 1e-30*ln || ld == 0.) { zi = true; return; }
  if (ld < ln) { vec2 r = cd(den, num); if (dot(r, r) < 1e-28) { zi = true; return; } z = cinv(r); zi = false; return; }
  z = cd(num, den); zi = false;
}
void corMap(vec2 x, vec2 y, int n, out vec2 om){
  vec2 one = vec2(1., 0.), w = cd(x + y - one, x - one), s = x + w, p = cm(x, w);
  A_ = one; B_ = -s; C_ = p; D_ = one; E_ = vec2(0.); F_ = vec2(0.); om = cd(2.*p, s);
  nm = n; mk[0] = vec2(0.); mi[0] = false; mk[1] = vec2(0.); mi[1] = true; mk[2] = one; mi[2] = false;
  if (n >= 4) { mk[3] = y; mi[3] = false; }
  for (int k = 4; k < 11; k++) { if (k >= n - 1) break; mk[k] = mk[k - 1]; mi[k] = mi[k - 1]; fz(mk[k], mi[k]); }
  if (n >= 5) { mk[n - 1] = x; mi[n - 1] = false; }
}
vec2 csin(vec2 z){ return vec2(sin(z.x)*cosh(z.y), cos(z.x)*sinh(z.y)); }
vec2 ccos(vec2 z){ return vec2(cos(z.x)*cosh(z.y), -sin(z.x)*sinh(z.y)); }
vec2 wpX(vec2 u, out bool pole){                 // Per_5 torus: wp via theta functions (pern_math.js wpX)
  float a = u.x - W1*floor(u.x/W1 + .5), b = u.y - W2*floor(u.y/W2 + .5);
  pole = (a*a + b*b) < 1e-14; vec2 v = 3.14159265358979*vec2(a, b)/W1, t1 = vec2(0.), t2 = vec2(0.); float t3 = 1., t4 = 1.;
  for (int n = 0; n < 5; n++) { float fn = float(n), qq = pow(qn, (fn + .5)*(fn + .5)); vec2 arg = (2.*fn + 1.)*v;
    t1 += csin(arg)*2.*qq*((n & 1) == 1 ? -1. : 1.); t2 += ccos(arg)*2.*qq;
    if (n > 0) { float q2 = pow(qn, fn*fn); t3 += 2.*q2; t4 += 2.*q2*((n & 1) == 1 ? -1. : 1.); } }
  vec2 R = cd(t2, t1)*t3*t4; float k = 3.14159265358979/W1;
  return vec2(e1, 0.) + cm(R, R)*k*k;
}
vec2 csq(vec2 z){ float r = length(z), t = atan(z.y, z.x)*.5; return sqrt(r)*vec2(cos(t), sin(t)); }
bool torusXY(vec2 u, out vec2 x, out vec2 y){
  bool pole, p1, p2; vec2 X = wpX(u, pole); if (pole) { x = vec2(1., 0.); y = vec2(1., 0.); return true; }
  vec2 r = csq(4.*cm(X, cm(X, X)) - 2.75*X + vec2(.375, 0.));
  float h = 2e-3; vec2 fd = (wpX(u + vec2(h, 0.), p1) - wpX(u - vec2(h, 0.), p2))/(2.*h);
  if (length(fd - r) > length(fd + r)) r = -r;
  vec2 one = vec2(1., 0.), s = X + vec2(1.25, 0.); if (dot(s, s) < 1e-20) return false;
  y = one - cinv(s); vec2 y1 = y - one, vv = cm(r, cm(y1, y1)), y2 = cm(y, y);
  vec2 A = y2 + y - one, B = 2.*y2 + y - one, C = 2.*y2 - y;
  if (length(B + vv) >= length(B - vv)) { if (dot(A, A) < 1e-24) return false; x = cd(B + vv, 2.*A); } else x = cd(2.*C, B - vv);
  return true;
}
// PrePer_{5,2} lattice (addendum (ae)): W1 real, W2 = W1/2 + i h; wp by theta functions with complex nome
const float LW1 = 5.46868952996758, LW2R = 2.73434476498379, LW2I = 1.36318241817043, LTAUI = 0.249270398456596, LE1 = -0.846318709652555;
vec2 qpL(float x){ float m = exp(-3.14159265358979*LTAUI*x), ph = 3.14159265358979*0.5*x; return m*vec2(cos(ph), sin(ph)); }
vec2 wpL(vec2 u, out bool pole){
  float ry = floor(u.y/LW2I + .5); u -= ry*vec2(LW2R, LW2I); u.x -= LW1*floor(u.x/LW1 + .5);
  pole = dot(u, u) < 1e-12; vec2 v = 3.14159265358979*u/LW1, t1 = vec2(0.), t2 = vec2(0.), t3 = vec2(1., 0.), t4 = vec2(1., 0.);
  for (int n = 0; n < 12; n++) { float fn = float(n); vec2 qq = qpL((fn + .5)*(fn + .5)), arg = (2.*fn + 1.)*v;
    t1 += cm(qq, csin(arg))*2.*((n & 1) == 1 ? -1. : 1.); t2 += cm(qq, ccos(arg))*2.;
    if (n > 0) { vec2 q2 = qpL(fn*fn); t3 += 2.*q2; t4 += 2.*q2*((n & 1) == 1 ? -1. : 1.); } }
  vec2 R = cm(cd(t2, t1), cm(t3, t4)); float k = 3.14159265358979/LW1; return vec2(LE1, 0.) + cm(R, R)*k*k;
}
uniform vec3 CAP[9]; uniform int flatPal;                       // phase palette (0..255), flat = no time shading
uniform int bands; uniform int plain; uniform int perCol;                                               // escape-time bands (2026-11-10)
vec3 shadeT(vec3 c, float t){
  float s = flatPal == 1 ? 1. : max(.3, min(1., 1. - .6*log(1. + t)/log(81.)));
  if (bands == 1) s *= .72 + .28*cos(.55*t);
  return (c*s + 20.*(1. - s))/255.; }
vec3 perColor(int per){ if (per == 2) return vec3(214.,170.,170.)/255.; if (per == 3) return vec3(170.,205.,175.)/255.; if (per == 4) return vec3(170.,185.,225.)/255.; if (per == 5) return vec3(225.,212.,160.)/255.; if (per == 6) return vec3(200.,172.,220.)/255.; if (per == 7) return vec3(160.,210.,212.)/255.; if (per == 8) return vec3(228.,190.,150.)/255.; if (per == 9) return vec3(190.,200.,140.)/255.; return vec3(163.)/255.; }
vec3 greyT(float base, float t){ float v = base; if (bands == 1) v = base*(.78 + .22*cos(.5*t)) + 12.*(1. - exp(-.02*t)); return vec3(v)/255.; }
float PIXC = 0.;                                                // chordal size of a pixel at the start point (J highlight)
float lsd(vec2 z, bool zi){                                      // log of the spherical derivative of f at z (overflow-safe)
  vec2 w = z, N, D, Np, Dp; bool inv = zi || dot(z, z) > 1.; if (inv) w = zi ? vec2(0.) : cinv(z);
  if (inv) { N = A_ + cm(B_, w) + cm(C_, cm(w, w)); D = D_ + cm(E_, w) + cm(F_, cm(w, w)); Np = B_ + 2.*cm(C_, w); Dp = E_ + 2.*cm(F_, w); }
  else { N = cm(A_, cm(w, w)) + cm(B_, w) + C_; D = cm(D_, cm(w, w)) + cm(E_, w) + F_; Np = 2.*cm(A_, w) + B_; Dp = 2.*cm(D_, w) + E_; }
  float s = max(max(length(N), length(D)), 1e-30); N /= s; D /= s; Np /= s; Dp /= s;
  return log(max(length(cm(Np, D) - cm(N, Dp)), 1e-30)) + log(1. + dot(w, w)) - log(max(dot(N, N) + dot(D, D), 1e-30)); }
vec3 jMark(vec3 c, float L, float th){ if (jHL == 1 && th*exp(-min(L, 80.)) < 1.5*PIXC) return vec3(1.); return c; }   // distance estimate th / |(f^T)^#| below 1.5 pixels: on J
vec3 fateColour(vec2 z, bool zi){
  float th[12]; float LD = 0.;
  for (int j = 0; j < 12; j++) { if (j >= nm) break; float m = 1.; for (int i = 0; i < 12; i++) { if (i >= nm) break; if (i != j) m = min(m, chN(mk[j], mi[j], mk[i], mi[i])); } th[j] = delta*m; }
  vec2 ring[32]; bool ringI[32]; float tconv = -1.;
  for (int it = 0; it < 20000; it++) {
    if (it >= maxIt) break;
    if (jHL == 1) LD += lsd(z, zi);
    fz(z, zi);
    for (int j = 0; j < 12; j++) { if (j >= nm) break;
      float dj = chN(z, zi, mk[j], mi[j]);
      if (dj < th[j]) { int ph = ((j - 1 - (it + 1)) % nm + nm) % nm;   // critical-value convention     // smooth capture time (superattracting cycle: distances square)
        float ts = float(it + 1) - log2(max(1., log(max(dj, 1e-30))/log(th[j]))); return jMark(shadeT(CAP[ph % 9], max(ts, 0.)), LD, th[j]); } }
    for (int j = 0; j < 32; j++) { if (j >= nCy) break;               // the attracting cycle of the free critical orbit (dynamical pane): phase (j - t) mod p, lighter palette
      float dj = chN(z, zi, uCy[j], uCyI[j] == 1);
      if (dj < thCy) { int ph = ((j - (it + 1)) % nCy + nCy) % nCy; float ts = float(it + 1) - log2(max(1., log(max(dj, 1e-30))/log(thCy)));
        vec3 c0 = nCy == 1 ? vec3(150.) : mix(CAP[ph % 9], vec3(225.), .28); return jMark(shadeT(c0, max(ts, 0.)), LD, thCy); } }
    if (tconv < 0. && it > 0 && chN(z, zi, ring[(it - 1) & 31], ringI[(it - 1) & 31]) < 1e-3) tconv = float(it);
    if (tconv >= 0. && it > 0 && chN(z, zi, ring[(it - 1) & 31], ringI[(it - 1) & 31]) > 1e-2) tconv = -1.;
    ring[it & 31] = z; ringI[it & 31] = zi;
  }
  for (int per = 1; per <= 24; per++) {
    int a = (maxIt - 1 - per + 3200) & 31, b = (maxIt - 1) & 31;
    if (chN(ring[b], ringI[b], ring[a], ringI[a]) < tolP) return per == 1 ? greyT(85., max(tconv, 0.)) : (perCol == 1 ? perColor(per) : greyT(163., float(maxIt)));
  }
  return vec3(18.)/255.;
}
`;
  var MAIN = `
void main(){
  vec2 p = ctr + (gl_FragCoord.xy - .5*res)*upp; bool pinf = false;
  if (sph == 1) { vec2 q = (gl_FragCoord.xy - .5*res)/sphR; float r2 = dot(q, q); if (r2 > 1.) { o = vec4(vec3(17./255.), 1.); return; } p = q/(1. + sqrt(1. - r2)); }   // orthographic sphere, w = q/(1 + Z)
  if (tor == 1) {                          // 3D torus: orthographic ray, first hit by sphere tracing, (theta, phi) -> u (planeview.js torUOfAngles)
    vec2 q = (gl_FragCoord.xy - .5*res)/tS; float Bt = tRr.x + tRr.y, q2 = dot(q, q); if (q2 >= Bt*Bt) { o = vec4(vec3(17./255.), 1.); return; }
    float s = sqrt(Bt*Bt - q2), smin = -s; vec3 bx = q.x*tM0 + q.y*tM1, x = bx; bool hit = false;
    for (int i = 0; i < 300; i++) { x = bx + s*tM2; float dd = length(vec2(length(x.xy) - tRr.x, x.z)) - tRr.y; if (dd < 1e-5*Bt) { hit = true; break; } s -= dd; if (s < smin) break; }
    if (!hit) { o = vec4(vec3(17./255.), 1.); return; }
    float th = atan(x.y, x.x), ph = atan(x.z, length(x.xy) - tRr.x), bt;
    if (tConf == 1) bt = (2.*tRr.y/tK)*atan(sqrt((tRr.x - tRr.y)/(tRr.x + tRr.y))*tan(.5*ph))/tPsi; else bt = ph/6.283185307179586;
    float ta = fract(th/6.283185307179586 + .5 - tOff.x), tb = fract(bt + .5 - tOff.y); p = ta*tW1 + tb*tW2; }
  if (cyl >= 1) {                          // cylinder: pixel -> z (flat strip, or the near hit on the round cylinder |h| <= L) -> w = exp z -> t = M^-1(w) (planeview.js cylTofZ)
    vec2 zz;
    if (cyl == 1) zz = cz + (gl_FragCoord.xy - .5*res)*cupp;
    else { vec2 q = (gl_FragCoord.xy - .5*res)/cS; vec3 B = q.x*cM0 + q.y*cM1, D = cM2; float A = D.y*D.y + D.z*D.z, Bq = 2.*(B.y*D.y + B.z*D.z), Cq = B.y*B.y + B.z*B.z - 1.;
      float disc = Bq*Bq - 4.*A*Cq; if (A <= 1e-12 || disc < 0.) { o = vec4(vec3(17./255.), 1.); return; }
      float sq = sqrt(disc), qq = -.5*(Bq + (Bq >= 0. ? sq : -sq)), s = qq/A; if (qq != 0.) s = max(s, Cq/qq);
      vec3 P = B + s*D; if (abs(P.x) > cL || D.y*P.y + D.z*P.z < 1e-6) { o = vec4(vec3(17./255.), 1.); return; }   // Amendment C4-A: strictly front-facing
      zz = cz + vec2(P.x, atan(P.y, P.z)); }
    float ex = exp(-abs(zz.x)); vec2 e = vec2(cos(zz.y), sin(zz.y)), nu, de;
    if (zz.x <= 0.) { vec2 w = ex*e; nu = cm(cA, w) + cB; de = cm(cC, w) + cD; } else { vec2 iw = ex*vec2(e.x, -e.y); nu = cA + cm(cB, iw); de = cC + cm(cD, iw); }   // |w| > 1: in 1/w
    if (dot(de, de) <= 1e-30*max(dot(nu, nu), 1e-30)) pinf = true; else p = cd(nu, de); }
  if (rotOn == 1) { vec2 nu = cm(rA, p) + rB, de = cm(rC, p) + rD; if (dot(de, de) <= 1e-30*max(dot(nu, nu), 1e-30)) pinf = true; else p = cd(nu, de); }
  if (sqp == 1) p = vec2(p.x*p.x - p.y*p.y, 2.*p.x*p.y);   // symmetry locus: t = k^2 (PrePer_{2,1} chart)
  if (plain == 1) { o = vec4(.94, .93, .90, 1.); return; }        // plain surface: the curve alone, no dynamics
  vec2 om; bool ok = true; vec2 z0; bool z0i = false;
  if (fam == 0) {                          // dynamical plane: the pixel is the starting point
    A_ = uA; B_ = uB; C_ = uC; D_ = uD; E_ = uE; F_ = uF; nm = nM;
    for (int j = 0; j < 12; j++) { mk[j] = uMk[j]; mi[j] = uMkI[j] == 1; }
    z0 = p; if (pinf) { if (invz == 1 && dot(mC, mC) > 0.) z0 = cd(mA, mC); else z0i = true; }
    else if (invz == 1) { vec2 nu = cm(mA, p) + mB, de = cm(mC, p) + mD; if (dot(de, de) < 1e-30*max(dot(nu, nu), 1e-30)) z0i = true; else z0 = cd(nu, de); }
    if (jHL == 1) { vec2 zv = cinv(z0), g1 = vec2(length(dFdx(z0)), length(dFdy(z0))), g2 = vec2(length(dFdx(zv)), length(dFdy(zv)));   // both charts differentiated over the whole quad (no switch inside dFdx)
      PIXC = (z0i || dot(z0, z0) > 1.) ? max(g2.x, g2.y)/(1. + dot(zv, zv)) : max(g1.x, g1.y)/(1. + dot(z0, z0)); }
  } else {
    if (pinf) { o = vec4(85., 20., 20., 255.)/255.; return; }     // the chart point at infinity (a puncture on these pages)
    if (fam == 1) { A_ = vec2(1., 0.); B_ = vec2(0.); C_ = p; D_ = vec2(0.); E_ = vec2(0.); F_ = vec2(1., 0.); nm = 1; mk[0] = vec2(0.); mi[0] = true; om = vec2(0.); }
    else if (fam == 2) { A_ = vec2(1., 0.); B_ = vec2(0.); C_ = -p; D_ = vec2(1., 0.); E_ = vec2(0.); F_ = vec2(-1., 0.); nm = 2;   // (z^2 - c)/(z^2 - 1)
      mk[0] = vec2(0.); mi[0] = true; mk[1] = vec2(1., 0.); mi[1] = false; om = vec2(0.); }
    else if (fam == 3) corMap(cd(p, vec2(2., 0.) - p), vec2(0.), 3, om);                 // x = c/(2 - c); om = c
    else if (fam == 4) { vec2 y4 = cd(vec2(.1, 0.), p) + vec2(.6180339887498949, 0.); corMap(y4, y4, 4, om); }
    else if (fam == 5) { vec2 x, y; ok = torusXY(p, x, y); if (ok) corMap(x, y, 5, om); }
    else if (fam == 40 || fam == 41) {         // Merge_{a,b} (genus 0: rational in t; genus 1: rational in wp, wp'); no marked cycle (nm = 0)
      vec2 a, b, one = vec2(1., 0.);
      if (fam == 40) { int o1 = mgN[0], o2 = o1 + mgN[1], o3 = o2 + mgN[2];
        if (!mgRat(0, mgN[0], o1, mgN[1], p, a) || !mgRat(o2, mgN[2], o3, mgN[3], p, b)) ok = false; }
      else { bool pole; vec2 Xw = mgWp(p, pole), h = vec2(1e-3*(1. + length(p)), 0.); bool p1, p2; vec2 Xp = mgWp(p + h, p1), Xm = mgWp(p - h, p2);
        vec2 Yw = (Xp - Xm)/(2.*h.x);                               // wp' by a central difference (sign-safe; the JS uses the same choice)
        if (pole || p1 || p2) ok = false;
        else { int o1 = 3*mgN[0], o2 = o1 + 3*mgN[1], o3 = o2 + 3*mgN[2]; vec2 da = mgPoly2(o1, mgN[1], Xw, Yw), db = mgPoly2(o3, mgN[3], Xw, Yw);
          if (dot(da, da) == 0. || dot(db, db) == 0.) ok = false; else { a = cd(mgPoly2(0, mgN[0], Xw, Yw), da); b = cd(mgPoly2(o2, mgN[2], Xw, Yw), db); } } }
      if (ok) { A_ = one; B_ = b; C_ = a; D_ = one; E_ = vec2(0.); F_ = vec2(0.); nm = 0;
        if (dot(a, a) < 1e-30) ok = false; else if (dot(b, b) < 1e-30) om = one; else om = cd(-2.*a, b); }   // b = 0: c2 = inf, start at f(inf) = 1 (same fate)
    }
    else if (fam == 12) {                      // PrePer_{5,2} on its own (rhombic) torus (addendum (ae))
      vec2 one = vec2(1., 0.); bool pole, p1, p2; vec2 P = wpL(p, pole); if (pole) ok = false;
      vec2 r = csq(4.*cm(P, cm(P, P)) - (4./3.)*P + vec2(35./27., 0.)); float h = 2e-3; vec2 fd = (wpL(p + vec2(h, 0.), p1) - wpL(p - vec2(h, 0.), p2))/(2.*h);
      if (length(fd - r) > length(fd + r)) r = -r;
      vec2 ddP = 6.*cm(P, P) - vec2(2./3., 0.), Pc = P + vec2(1./6., 0.), N = r - one, D = 2.*cm(Pc, Pc) - vec2(.5, 0.);
      vec2 s = cd(N, D), v = cd(cm(ddP, D) - cm(N, 4.*cm(Pc, r)), cm(D, D)), s2 = cm(s, s);
      vec2 a = cd(7.*cm(s2, s) + 9.*s2 + 5.*s + one + cm(s + one, v), 2.*cm(cm(s + one, 3.*s + 2.*one), 2.*s2 + 2.*s + one)), b = cm(s, a) - one;
      A_ = one; B_ = b; C_ = a; D_ = one; E_ = vec2(0.); F_ = vec2(0.);
      if (dot(b, b) < 1e-30) ok = false; else om = cd(-2.*a, b);
      vec2 w = one; bool wi = false; fz(w, wi); fz(w, wi); fz(w, wi);
      nm = 2; mk[0] = w; mi[0] = wi; mk[1] = w; mi[1] = wi; fz(mk[1], mi[1]);
    }
    else if (fam == 10) {                      // PrePer_{3,3} on the Per_5 torus (addendum (aa))
      vec2 one = vec2(1., 0.); bool pole, p1, p2; vec2 X = wpX(p, pole); if (pole) ok = false;
      vec2 r = csq(4.*cm(X, cm(X, X)) - 2.75*X + vec2(.375, 0.)); float h = 2e-3; vec2 fd = (wpX(p + vec2(h, 0.), p1) - wpX(p - vec2(h, 0.), p2))/(2.*h);
      if (length(fd - r) > length(fd + r)) r = -r;
      vec2 x = -X - vec2(1.25, 0.); if (dot(x, x) < 1e-24) ok = false;
      vec2 s = cinv(x), v = cm(r, cm(s, s)), a = cd(2.*cm(s, s) + 5.*s + 2.*one + v, 2.*s), b = s - a;
      A_ = one; B_ = b; C_ = a; D_ = one; E_ = vec2(0.); F_ = vec2(0.);
      if (dot(b, b) < 1e-30) ok = false; else om = cd(-2.*a, b);
      vec2 w = one; bool wi = false; fz(w, wi);
      nm = 3; mk[0] = w; mi[0] = wi; mk[1] = w; mi[1] = wi; fz(mk[1], mi[1]); mk[2] = mk[1]; mi[2] = mi[1]; fz(mk[2], mi[2]);
    }
    else if ((fam >= 6 && fam <= 9) || fam == 11 || fam == 13 || fam == 14) {           // PrePer_{k,n} (addendum (z)): marked = landing cycle
      vec2 one = vec2(1., 0.), a, b; int kk = (fam <= 7 || fam == 13) ? 2 : ((fam == 11 || fam == 14) ? 4 : 3), nn = (fam == 6 || fam == 9 || fam == 11) ? 1 : (fam == 13 ? 3 : 2);
      if (fam == 6) { b = cinv(p); a = -b; } else if (fam == 7) { a = cinv(one - p); b = -one; } else if (fam == 8) { a = cinv(2.*p + vec2(4., 0.)); b = vec2(-.5, 0.) - a; }   // addendum (ab) coordinates
      else if (fam == 13) { vec2 q = cm(p, p) - 2.*p + 2.*one, tm = p - one; a = cd(p - 2.*one, q); b = -cd(cm(tm, tm), q); }   // PrePer_{2,3} (af)
      else if (fam == 14) { vec2 q = cm(p, p + 2.*one), t2 = cm(p, p); a = cd(cm(p + one, t2 + 3.*p + one), q); b = -cd(2.*t2 + 4.*p + one, q); }   // PrePer_{4,2} (af)
      else if (fam == 9) { vec2 t1 = p + one, q = cm(t1, t1); a = cd(p, q); b = cd(-2.*p - one, q); }
      else { vec2 t1 = p + one, q = cm(cm(t1, t1), cm(p, p) + 2.*p + 2.*one); a = cd(cm(p, cm(p, p) + p + one), q); b = -cd(cm(cm(p, p), 2.*p + 4.*one) + 4.*p + one, q); }   // fam 11: PrePer_{4,1}
      A_ = one; B_ = b; C_ = a; D_ = one; E_ = vec2(0.); F_ = vec2(0.);
      if (dot(b, b) < 1e-30) ok = false; else om = cd(-2.*a, b);
      vec2 w = one; bool wi = false; for (int i = 2; i < 4; i++) { if (i >= kk) break; fz(w, wi); }
      nm = nn; mk[0] = w; mi[0] = wi; if (nn >= 2) { mk[1] = w; mi[1] = wi; fz(mk[1], mi[1]); } if (nn == 3) { mk[2] = mk[1]; mi[2] = mi[1]; fz(mk[2], mi[2]); }
    }
    z0 = om;
    if (!ok || dot(om, om) > 1e30 || dot(B_, B_) > 1e30 || dot(C_, C_) > 1e30 || !(dot(om, om) >= 0.)) { o = vec4(85., 20., 20., 255.)/255.; return; }
  }
  o = vec4(fateColour(z0, z0i), 1.);
}`;
  return { fs: function () { return HEAD + MAIN; },
           vs: '#version 300 es\nin vec2 p; void main(){ gl_Position = vec4(p, 0., 1.); }',
           PERPAL: [[214, 170, 170], [170, 205, 175], [170, 185, 225], [225, 212, 160], [200, 172, 220], [160, 210, 212], [228, 190, 150], [190, 200, 140]],      // attracting-cycle tint by period 2..9 (option 'color components by period')
           DEFPAL: [[42, 120, 214], [235, 104, 52], [27, 175, 122], [237, 161, 0], [232, 123, 164], [127, 63, 191], [160, 82, 45], [0, 150, 160], [110, 110, 30]],   // 9th color = the Per_9 viewer's (E95)
           setPalette: function (gl, U, pal, flat) { var p = (pal || this.DEFPAL).concat(this.DEFPAL).slice(0, 9), a = new Float32Array(27);
             p.forEach(function (c, i) { a.set(c, 3*i); }); gl.uniform3fv(U('CAP'), a); gl.uniform1i(U('flatPal'), flat ? 1 : 0); },
           LEGEND: function (n, pal) {
             var C = (pal || this.DEFPAL).map(function (c) { return 'rgb(' + c.join(',') + ')'; }), L = [];
             for (var j = 0; j < Math.min(n, 9); j++) L.push([C[j], 'captured, phase ' + j]);
             L.push(['#555555', 'attracting fixed point'], ['#a3a3a3', 'other attracting cycle'], ['#121212', 'undecided'], ['#551414', 'degenerate / overflow']);
             return L; } };
})();
if (typeof module !== 'undefined') module.exports = GLSL;
