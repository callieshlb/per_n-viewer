// E96: a pannable / zoomable WebGL2 plane (parameter plane, torus cover, or dynamical plane) with a 2-D overlay canvas.
// View state in double: center ctr = [re, im], upp = units per CSS pixel. Drag pans, wheel / pinch zooms, a click
// (no drag) calls onPick(point). Low resolution while moving, full resolution when idle.
'use strict';
function PlaneView(host, opts) {
  var self = this;
  host.innerHTML = '';
  var gc = document.createElement('canvas'), oc = document.createElement('canvas');
  [gc, oc].forEach(function (c) { c.style.cssText = 'position:absolute;inset:0;width:100%;height:100%'; host.appendChild(c); });
  oc.style.pointerEvents = 'none'; gc.style.cursor = 'crosshair';
  var gl = gc.getContext('webgl2', { antialias: false, preserveDrawingBuffer: true });
  this.gl = gl; this.overlay = oc.getContext('2d'); this.host = host; this.canvas = gc;
  if (!gl) { host.innerHTML = '<p style="padding:20px">This page needs WebGL2.</p>'; return; }
  function sh(type, src) { var s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s)); return s; }
  var prog, buf, loc;
  function initGL() {                       // the float32 program (also after a context restore)
    prog = gl.createProgram(); gl.attachShader(prog, sh(gl.VERTEX_SHADER, GLSL.vs)); gl.attachShader(prog, sh(gl.FRAGMENT_SHADER, GLSL.fs()));
    gl.linkProgram(prog); if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(prog));
    gl.useProgram(prog);
    buf = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, buf); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW);
    loc = gl.getAttribLocation(prog, 'p'); gl.enableVertexAttribArray(loc); gl.vertexAttribPointer(loc, 2, gl.FLOAT, false, 0, 0);
  }
  initGL();
  var U = function (n) { return gl.getUniformLocation(prog, n); };
  this.U = U;
  this.ctr = (opts.ctr || [0, 0]).slice(); this.upp = opts.upp || 0.01;
  this.maxIt = opts.maxIt || 400; this.bands = true; this.plain = false; this.delta = opts.delta || 1e-3; this.tolP = 1e-5;
  this.setUniforms = opts.setUniforms || function () {};
  this.drawOverlay = opts.drawOverlay || function () {};
  this.onPick = opts.onPick || function () {};
  this.onView = opts.onView || function () {};
  // ---- df64 (runs/2026-12-13-df64 REGISTRATION v2 Item 5; js/glsl_df64.js): opt-in, float32 on a fresh load. self.df64 = requested
  // (the page toggle); active only where the pane allows it (opts.df64Allowed: not on the torus families, not in the torus 3D view)
  var DF = window.GLSLDF64 || null, dfr = null, lost = false;
  self.df64 = false; self.df64Err = null; self.tolP64 = DF ? DF.TOLP_DF64 : 1e-7;
  self.df64Allowed = opts.df64Allowed || function () { return true; };
  var dfRenderer = function () { if (!dfr && DF) dfr = new DF.Renderer(gl, loc); return dfr; };
  self.df64Avail = function () { if (!DF) return 'js/glsl_df64.js did not load'; var r = dfRenderer(); return r.ok ? null : r.error; };
  self.df64Active = function () { return !!(self.df64 && !self.tor3d && !self.cyl && self.df64Allowed() && dfr && dfr.prog); };
  self.setDf64 = function (on) { on = !!on; self.df64Err = null;
    if (on && self.df64Allowed() && !self.tor3d) { var r = dfRenderer(); if (!r || !r.ok || !r.build()) { self.df64Err = r ? r.error : 'js/glsl_df64.js did not load'; self.df64 = false; dirty = true; showPrec(); return false; } }
    self.df64 = on; dirty = true; showPrec(); return true; };
  self.precLabel = function () { var L = DF ? DF.LABELS : { f32: 'GPU, single precision (float32)' }; if (!self.df64) return L.f32; return self.df64Active() ? L.df64 : (self.cyl ? L.cylParam : self.tor3d || !self.df64Allowed() ? L.torusParam : L.f32); };
  var badge = document.createElement('div'); badge.className = 'pvprec';
  badge.style.cssText = 'position:absolute;left:6px;bottom:5px;z-index:2;font:11px/1.4 -apple-system,system-ui,sans-serif;color:#eee;background:rgba(0,0,0,.5);padding:0 6px;border-radius:3px;pointer-events:none;max-width:calc(100% - 20px)';
  host.appendChild(badge);
  function showPrec() { var t = self.precLabel(); if (badge.textContent !== t) badge.textContent = t; if (self.onPrec) self.onPrec(t); }
  self.showPrec = showPrec; showPrec();
  function minUpp() { return self.df64Active() ? DF.clampUpp(self.ctr) : 1e-7; }        // f32: the page's own limit (1e-7), unchanged
  function sphMax() { return self.df64Active() ? DF.SPH_RHO_MAX : 200*Math.min(W, H); }  // df64 sphere: 1/sphR >= 1.338e-11
  function dfClamp() { if (self.df64Active()) self.upp = Math.max(DF.clampUpp(self.ctr), self.upp); }
  self.minUpp = minUpp;
  var dpr = 1, W = 0, H = 0, dirty = true, interacting = false, idleT = null;
  function resize() { dpr = window.devicePixelRatio || 1; W = host.clientWidth; H = host.clientHeight;
    oc.width = Math.round(W*dpr); oc.height = Math.round(H*dpr); dirty = true; }
  this.resize = resize;
  if (window.ResizeObserver) new ResizeObserver(resize).observe(host); else window.addEventListener('resize', resize);
  resize();
  self.poke = function () { poke(); };
  function poke() { interacting = true; clearTimeout(idleT); idleT = setTimeout(function () { interacting = false; dirty = true; }, 220); }
  this.redraw = function () { dirty = true; };
  // ---- sphere rotation (log.md "Sphere rotation and g=0 fixes"): the view draws w = R(t), R a Möbius map in PSU(2) of the chart coordinate t
  // (the round sphere with |t| = 1 as its equator); pan / zoom stay affine in w. R = [a, b, c, d] (complex), w = (a t + b)/(c t + d), det 1.
  // Infinity: null or a point with an infinite coordinate. rot === null means the identity (the old code path, bit-identical).
  self.rot = null; self.canRotate = opts.canRotate !== false;
  var C = { mul: function (a, b) { return [a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0]]; }, add: function (a, b) { return [a[0] + b[0], a[1] + b[1]]; }, sub: function (a, b) { return [a[0] - b[0], a[1] - b[1]]; },
    div: function (a, b) { var s = Math.abs(b[0]) >= Math.abs(b[1]) ? b[0] : b[1], br = [b[0]/s, b[1]/s], an = [a[0]/s, a[1]/s], d = br[0]*br[0] + br[1]*br[1]; return [(an[0]*br[0] + an[1]*br[1])/d, (an[1]*br[0] - an[0]*br[1])/d]; },
    abs: function (a) { return Math.hypot(a[0], a[1]); }, conj: function (a) { return [a[0], -a[1]]; }, neg: function (a) { return [-a[0], -a[1]]; } };
  var isInf = function (p) { return p === null || p === undefined || p[0] === Infinity || p[0] === -Infinity || p[1] === Infinity || p[1] === -Infinity; };
  function mob(R, p) {                       // R(p); null = infinity
    if (isInf(p)) return C.abs(R[2]) === 0 ? null : C.div(R[0], R[2]);
    var nu = C.add(C.mul(R[0], p), R[1]), de = C.add(C.mul(R[2], p), R[3]);
    if (C.abs(de) === 0 || C.abs(de) < 1e-300*C.abs(nu)) return null; return C.div(nu, de); }
  function minv(R) { return [R[3], C.neg(R[1]), C.neg(R[2]), R[0]]; }
  function mcomp(A, B) { return [C.add(C.mul(A[0], B[0]), C.mul(A[1], B[2])), C.add(C.mul(A[0], B[1]), C.mul(A[1], B[3])), C.add(C.mul(A[2], B[0]), C.mul(A[3], B[2])), C.add(C.mul(A[2], B[1]), C.mul(A[3], B[3]))]; }
  function mnorm(R) { var det = C.sub(C.mul(R[0], R[3]), C.mul(R[1], R[2])), r = Math.sqrt(C.abs(det)), h = Math.atan2(det[1], det[0])/2, s = [Math.cos(-h)/r, Math.sin(-h)/r]; return R.map(function (z) { return C.mul(z, s); }); }
  function Tp(p) { return p === null ? [[0, 0], [1, 0], [1, 0], [0, 0]] : mnorm([[1, 0], C.neg(p), C.conj(p), [1, 0]]); }   // PSU(2): p -> 0 along the great circle (p = inf: w -> 1/w)
  self.mob = mob; self.minv = minv; self.mcomp = mcomp;
  self.toW = function (t) { return self.rot ? mob(self.rot, t) : (isInf(t) ? null : t); };            // chart -> view plane (null = inf)
  self.fromW = function (w) { return self.rot ? mob(minv(self.rot), w) : w; };                       // view plane -> chart (null = inf)
  self.setRot = function (R) { if (!R) { self.rot = null; dirty = true; return; } R = mnorm(R); var I = Math.abs(R[0][0] - 1) + Math.abs(R[0][1]) + C.abs(R[1]) + C.abs(R[2]) + Math.abs(R[3][0] - 1) + Math.abs(R[3][1]);
    self.rot = I === 0 ? null : R; dirty = true; if (self.onRot) self.onRot(); };
  self.rotReset = function () { var c = self.fromW(self.ctr); self.setRot(null); if (c && isFinite(c[0])) self.ctr = c.slice(); else self.ctr = [0, 0]; dirty = true; };   // keeps the chart point at the center when it is finite
  // put chart point t (null / inf allowed) at the center: R' = T_{R(t)} o R; the local scale at t is kept (upp / (1 + |R(t)|^2)); inf keeps upp
  self.rotCentre = function (t) { var w = self.toW(t), R = self.rot || [[1, 0], [0, 0], [0, 0], [1, 0]];
    var r0 = null; if (w === null && !self.rot) { var c0 = self.ctr; r0 = Math.hypot(c0[0], c0[1]) + self.upp*Math.hypot(W, H)/2; }   // inf of an unrotated view: frame the outside of the current view (|t| >= r0)
    self.setRot(mcomp(Tp(w), R)); if (w !== null) self.upp = self.upp/(1 + w[0]*w[0] + w[1]*w[1]); else if (r0) self.upp = 2/(r0*Math.max(50, Math.min(W, H))); self.ctr = [0, 0]; dirty = true; };
  self.centerOn = function (t) { if (self.cyl) { var zq = self.cylZofT(t); if (zq) self.setCz(zq); return; } if (self.tor3d) { if (t && isFinite(t[0]) && isFinite(t[1])) self.torCentre(t); return; } if (self.sph) { self.rotCentre(t); return; } var w = self.toW(t); if (w === null) { self.rotCentre(null); return; } self.ctr = w.slice(); dirty = true; };   // the view moves (no rotation) unless t is at inf of the view; 3D: rotate t to the front
  // ---- 3D S^2 view (log.md "Part (b): the 3D S² view"): orthographic sphere of radius sphRho CSS px at the pane center; sphere point S = (q, sqrt(1 - |q|^2)),
  // w = q/(1 + Z) (stereographic from the back pole: front w = 0, limb |w| = 1, back w = inf). Same rotation state R; pan off, zoom = sphRho.
  self.sph = false; self.sphRho = null; self.rotLog = null;
  var rho = function () { return self.sphRho || 0.46*Math.min(W, H); };
  self.wOfScreen = function (sx, sy, clamp) {                  // view-plane point w under a screen point (null: off the sphere)
    if (!self.sph) return [self.ctr[0] + (sx - W/2)*self.upp, self.ctr[1] - (sy - H/2)*self.upp];
    var R0 = rho(), qx = (sx - W/2)/R0, qy = (H/2 - sy)/R0, r2 = qx*qx + qy*qy;
    if (r2 > 1) { if (!clamp) return null; var r = Math.sqrt(r2); qx /= r; qy /= r; r2 = 1; }
    var Z = Math.sqrt(Math.max(0, 1 - r2)); return [qx/(1 + Z), qy/(1 + Z)]; };
  self.screenOfW = function (w) {                              // screen point of w (3D: null when on the back hemisphere)
    if (!self.sph) return [W/2 + (w[0] - self.ctr[0])/self.upp, H/2 - (w[1] - self.ctr[1])/self.upp];
    var n = w[0]*w[0] + w[1]*w[1]; if (!(n <= 1)) return null; var R0 = rho(); return [W/2 + R0*2*w[0]/(1 + n), H/2 - R0*2*w[1]/(1 + n)]; };
  self.rotDragW = function (w1, w2) {        // the sphere point at w1 moves to w2: R' = T_{w2}^-1 T_{w1} R (one update for both views)
    if (self.rotLog) self.rotLog.push([w1.slice(), w2.slice()]);
    var R = self.rot || [[1, 0], [0, 0], [0, 0], [1, 0]]; self.setRot(mcomp(minv(Tp(w2)), mcomp(Tp(w1), R))); };
  self.rotDrag = function (s1, s2) { var w1 = self.wOfScreen(s1[0], s1[1], true), w2 = self.wOfScreen(s2[0], s2[1], true); if (w1 && w2) self.rotDragW(w1, w2); };
  self.setSphere = function (on) { on = !!on; if (on === self.sph) return;
    if (on && (self.ctr[0] !== 0 || self.ctr[1] !== 0)) { var tc = self.fromW(self.ctr); self.rotCentre(tc === null ? null : tc); }   // the flat center faces the viewer
    self.sph = on; dirty = true; if (self.onSphere) self.onSphere(on); };
  // ---- 3D torus view (log.md "3D torus view for the genus-1 parameter pages"): torus of revolution R = 1, r = 1/ratio, P(θ, φ) = ((R + r cos φ) cos θ,
  // (R + r cos φ) sin θ, r sin φ); view = M·P (M ∈ SO(3), rows torM[0..2]); orthographic ray along −z through q = (pixel − center)/S. u = a W1 + b W2,
  // a = frac(θ/2π + 1/2), b = frac(β + 1/2); β = ψ/Pψ (rectangular lattice: isothermal ψ, conformal) or φ/2π (otherwise).
  self.tor = null; self.torOff = [0, 0]; self.tor3d = false; self.torM = null; self.torS = null;
  var TOR_B0 = 0.9;
  self.torEntry = function () { var c = Math.cos(TOR_B0), s = Math.sin(TOR_B0); return [[0, 1, 0], [-s, 0, c], [c, 0, s]]; };
  // Gauss reduction of a lattice basis (owner 2026-12-13): an SL2(Z) change of basis, the same lattice and the same torus C/Λ; it only changes which
  // parallelogram the 3D picture straightens, minimising the twist (quasiconformal distortion K of the affine map to the round torus).
  var cdiv = function (a, b) { var d = b[0]*b[0] + b[1]*b[1]; return [(a[0]*b[0] + a[1]*b[1])/d, (a[1]*b[0] - a[0]*b[1])/d]; };
  self.torReduce = function (W1, W2) { var a = W1.slice(), b = W2.slice(), it = 0;
    for (; it < 64; it++) { var t = cdiv(b, a), n = Math.round(t[0]); b = [b[0] - n*a[0], b[1] - n*a[1]];
      if (Math.hypot(b[0], b[1]) < Math.hypot(a[0], a[1])*(1 - 1e-12)) { var c = a; a = b; b = c; continue; } break; }
    if (a[0]*b[1] - a[1]*b[0] < 0) b = [-b[0], -b[1]];             // keep the orientation (det > 0)
    return [a, b]; };
  self.torK = function (W1, W2) { var t = cdiv(W2, W1), m = Math.hypot(t[0], t[1] - 1)/Math.hypot(t[0], t[1] + 1); return (1 + m)/(1 - m); };   // |μ| = |τ − i|/|τ + i|
  self.setTorusLattice = function (W1, W2) {             // W1, W2 complex [re, im]; non-rectangular lattices are drawn in a reduced basis
    var W1o = W1.slice(), W2o = W2.slice(), cr0 = W1[0]*W2[0] + W1[1]*W2[1];
    if (Math.abs(cr0) > 1e-12*Math.hypot(W1[0], W1[1])*Math.hypot(W2[0], W2[1])) { var rb = self.torReduce(W1, W2);   // shortest vector around the tube, the other around the ring
      W1 = rb[1]; W2 = [-rb[0][0], -rb[0][1]]; if (W1[0]*W2[1] - W1[1]*W2[0] < 0) W2 = rb[0];
      var t2 = cdiv(W2, W1); if (Math.abs(t2[0]) > 0.5 + 1e-12) { var n2 = Math.round(t2[0]); W2 = [W2[0] - n2*W1[0], W2[1] - n2*W1[1]]; } }
    var cr = W1[0]*W2[0] + W1[1]*W2[1], n1 = Math.hypot(W1[0], W1[1]), n2 = Math.hypot(W2[0], W2[1]), conf = Math.abs(cr) <= 1e-12*n1*n2;
    var ratio = Math.sqrt(1 + (n1/n2)*(n1/n2)), R = 1, r = 1/ratio, k = Math.sqrt(R*R - r*r);
    self.tor = { W1: W1.slice(), W2: W2.slice(), conf: conf, R: R, r: r, k: k, B: R + r, Ppsi: 2*Math.PI*r/k, ratio: ratio,
                 det: W1[0]*W2[1] - W1[1]*W2[0], W1o: W1o, W2o: W2o, tauO: cdiv(W2o, W1o), K: self.torK(W1, W2), Ko: self.torK(W1o, W2o), tau: (function () { var d = W1[0]*W1[0] + W1[1]*W1[1]; return [(W2[0]*W1[0] + W2[1]*W1[1])/d, (W2[1]*W1[0] - W2[0]*W1[1])/d]; })() };
    self.torM = self.torEntry(); };
  var torSc = function () { return self.torS || 0.46*Math.min(W, H)/self.tor.B; };
  self.torScale = function () { return torSc(); };
  var TWO_PI = 2*Math.PI, fracH = function (x) { return x - Math.floor(x); };
  self.torAnglesOfU = function (u) {                     // u -> (θ, φ), both in [-π, π)
    var T = self.tor, a = (u[0]*T.W2[1] - u[1]*T.W2[0])/T.det, b = (T.W1[0]*u[1] - T.W1[1]*u[0])/T.det;
    var A = fracH(a + self.torOff[0]) - 0.5, Bq = fracH(b + self.torOff[1]) - 0.5, th = TWO_PI*A, ph;
    if (T.conf) { var psi = Bq*T.Ppsi; ph = 2*Math.atan(Math.sqrt((T.R + T.r)/(T.R - T.r))*Math.tan(psi*T.k/(2*T.r))); } else ph = TWO_PI*Bq;
    return [th, ph]; };
  self.torUOfAngles = function (th, ph) {                // (θ, φ) -> u in the fundamental parallelogram {a W1 + b W2: a, b in [0, 1)}
    var T = self.tor, beta = T.conf ? (2*T.r/T.k)*Math.atan(Math.sqrt((T.R - T.r)/(T.R + T.r))*Math.tan(ph/2))/T.Ppsi : ph/TWO_PI;
    var a = fracH(th/TWO_PI + 0.5 - self.torOff[0]), b = fracH(beta + 0.5 - self.torOff[1]); return [a*T.W1[0] + b*T.W2[0], a*T.W1[1] + b*T.W2[1]]; };
  self.torPoint = function (th, ph) { var T = self.tor, rr = T.R + T.r*Math.cos(ph); return [rr*Math.cos(th), rr*Math.sin(th), T.r*Math.sin(ph)]; };
  var mv = function (M, P) { return [M[0][0]*P[0] + M[0][1]*P[1] + M[0][2]*P[2], M[1][0]*P[0] + M[1][1]*P[1] + M[1][2]*P[2], M[2][0]*P[0] + M[2][1]*P[1] + M[2][2]*P[2]]; };
  var tsdf = function (x) { var T = self.tor; return Math.hypot(Math.hypot(x[0], x[1]) - T.R, x[2]) - T.r; };
  self.torHit = function (qx, qy) {                      // first hit of the view ray through q (view units): {s, x (torus frame)} or null
    var T = self.tor, M = self.torM, B = T.B, q2 = qx*qx + qy*qy; if (!(q2 < B*B)) return null;
    var s = Math.sqrt(B*B - q2), smin = -s, bx = [qx*M[0][0] + qy*M[1][0], qx*M[0][1] + qy*M[1][1], qx*M[0][2] + qy*M[1][2]], dz = M[2];
    var x = null, d = 0, ok = false;
    for (var i = 0; i < 40000; i++) { x = [bx[0] + s*dz[0], bx[1] + s*dz[1], bx[2] + s*dz[2]]; d = tsdf(x); if (d < 1e-12*B) { ok = true; break; } s -= d; if (s < smin) return null; }
    if (!ok) return null;
    for (var j = 0; j < 3; j++) {                        // Newton polish on the distance along the ray (gradient = the unit normal)
      var rho = Math.hypot(x[0], x[1]), nn = [(rho - T.R)*x[0]/rho, (rho - T.R)*x[1]/rho, x[2]], nl = Math.hypot(nn[0], nn[1], nn[2]), dd = (nn[0]*dz[0] + nn[1]*dz[1] + nn[2]*dz[2])/nl;
      if (Math.abs(dd) < 1e-3) break; var s2 = s - tsdf(x)/dd; if (!(Math.abs(s2 - s) < 1e-6*B)) break; s = s2; x = [bx[0] + s*dz[0], bx[1] + s*dz[1], bx[2] + s*dz[2]]; }
    return { s: s, x: x }; };
  self.torNormalView = function (x) { var T = self.tor, rho = Math.hypot(x[0], x[1]), n = [(rho - T.R)*x[0]/rho, (rho - T.R)*x[1]/rho, x[2]], l = Math.hypot(n[0], n[1], n[2]); return mv(self.torM, [n[0]/l, n[1]/l, n[2]/l]); };
  self.torUOfScreen = function (sx, sy) { var S0 = torSc(), h = self.torHit((sx - W/2)/S0, (H/2 - sy)/S0); if (!h) return null; var x = h.x, rho = Math.hypot(x[0], x[1]);
    return self.torUOfAngles(Math.atan2(x[1], x[0]), Math.atan2(x[2], rho - self.tor.R)); };
  self.torScreenOfU = function (u, noVis) { var an = self.torAnglesOfU(u), P = self.torPoint(an[0], an[1]), v = mv(self.torM, P), S0 = torSc();
    if (!noVis) { var h = self.torHit(v[0], v[1]); if (!h || Math.abs(h.s - v[2]) > 1e-7*self.tor.B) return null; }
    return [W/2 + S0*v[0], H/2 - S0*v[1]]; };
  var mnormO = function (M) {                            // Gram-Schmidt on the rows
    var a = M[0], l = Math.hypot(a[0], a[1], a[2]); a = [a[0]/l, a[1]/l, a[2]/l]; var b = M[1], d = a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; b = [b[0] - d*a[0], b[1] - d*a[1], b[2] - d*a[2]]; l = Math.hypot(b[0], b[1], b[2]); b = [b[0]/l, b[1]/l, b[2]/l];
    return [a, b, [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]]; };
  self.setTorRot = function (M) { self.torM = M ? mnormO(M) : self.torEntry(); dirty = true; };
  self.torDrag = function (dx, dy) {                     // screen px; Q = rotation about the view axis (dy, dx, 0)/|d| by |d|/(S (R + r))
    var L = Math.hypot(dx, dy); if (!(L > 0)) return; var ang = L/(torSc()*self.tor.B), n = [dy/L, dx/L, 0], c = Math.cos(ang), s = Math.sin(ang), t = 1 - c;
    var Q = [[c + n[0]*n[0]*t, n[0]*n[1]*t - n[2]*s, n[0]*n[2]*t + n[1]*s], [n[1]*n[0]*t + n[2]*s, c + n[1]*n[1]*t, n[1]*n[2]*t - n[0]*s], [n[2]*n[0]*t - n[1]*s, n[2]*n[1]*t + n[0]*s, c + n[2]*n[2]*t]];
    var M = self.torM, P = [0, 1, 2].map(function (i) { return [0, 1, 2].map(function (j) { return Q[i][0]*M[0][j] + Q[i][1]*M[1][j] + Q[i][2]*M[2][j]; }); });
    self.torM = mnormO(P); dirty = true; };
  self.torCentre = function (u) {                        // rotate (minimal rotation) so that the outward normal at u faces the viewer
    var an = self.torAnglesOfU(u), nv = self.torNormalView(self.torPoint(an[0], an[1])), ax = [-nv[1], nv[0], 0], sa = Math.hypot(ax[0], ax[1]), ca = nv[2]; if (sa < 1e-15) return;
    var n = [ax[0]/sa, ax[1]/sa, 0], ang = Math.atan2(sa, ca), c = Math.cos(ang), s = Math.sin(ang), t = 1 - c;
    var Q = [[c + n[0]*n[0]*t, n[0]*n[1]*t, n[1]*s], [n[1]*n[0]*t, c + n[1]*n[1]*t, -n[0]*s], [-n[1]*s, n[0]*s, c]], M = self.torM;
    self.torM = mnormO([0, 1, 2].map(function (i) { return [0, 1, 2].map(function (j) { return Q[i][0]*M[0][j] + Q[i][1]*M[1][j] + Q[i][2]*M[2][j]; }); })); dirty = true; };
  self.torSlide = function (dx, dy) {                    // ⌘/Ctrl-drag: shift the parametrization, a (around the big circle) by dx, b (around the tube) by dy; one full turn per 2π(R+r)·S px
    var per = TWO_PI*torSc()*self.tor.B; self.torOff = [fracH(self.torOff[0] + dx/per), fracH(self.torOff[1] - dy/per)]; dirty = true; };
  self.setTorOff = function (o) { self.torOff = o ? [fracH(o[0]), fracH(o[1])] : [0, 0]; dirty = true; };
  self.setTorus = function (on) { on = !!on && !!self.tor; if (on === self.tor3d) return; self.tor3d = on; dirty = true; if (self.onTorus) self.onTorus(on); };
  var torZoom = function (f) { self.torS = Math.min(200*Math.min(W, H), Math.max(0.05*Math.min(W, H), torSc()*f)); dirty = true; };
  self.torZoom = torZoom;
  self.torUniforms = function (gl, U, GW) { gl.uniform1i(U('tor'), self.tor3d ? 1 : 0); if (!self.tor3d) return; var T = self.tor, M = self.torM;
    gl.uniform3f(U('tM0'), M[0][0], M[0][1], M[0][2]); gl.uniform3f(U('tM1'), M[1][0], M[1][1], M[1][2]); gl.uniform3f(U('tM2'), M[2][0], M[2][1], M[2][2]);
    gl.uniform2f(U('tRr'), T.R, T.r); gl.uniform1f(U('tS'), torSc()*GW/Math.max(1, W)); gl.uniform2f(U('tW1'), T.W1[0], T.W1[1]); gl.uniform2f(U('tW2'), T.W2[0], T.W2[1]);
    gl.uniform1i(U('tConf'), T.conf ? 1 : 0); gl.uniform2f(U('tOff'), self.torOff[0], self.torOff[1]); gl.uniform1f(U('tPsi'), T.Ppsi); gl.uniform1f(U('tK'), T.k); };
  var shadeCv = null;
  // ---- cylinder view (log.md "Conformal infinite-cylinder view"): a genus-0 curve with exactly 2 punctures p1, p2 is C* = C/2πiZ. M(t) = (t − p1)/(t − p2)
  // (p2 = inf: t − p1), z = log M(t). cyl = 1: flat strip, pixel -> z = cz + ((sx − W/2) − i(sy − H/2))·cupp; cyl = 2: round cylinder radius 1 in R³,
  // P(h, φ) = (h, sin φ, cos φ), view = Mc·P, orthographic ray along −z, near root, |h| <= L; z = cz + h + iφ. Then t = M^-1(exp z). The sphere rotation R is ignored.
  self.cyl = 0; self.cylM = null; self.cz = [0, 0]; self.cupp = null; self.cylMc = null; self.cylS = null; self.cylL = 4; self.cylP = null;
  var CYL_NZ = 1e-6, CYL_B0 = 0.45, wrapPi = function (y) { return y - TWO_PI*Math.round(y/TWO_PI); };
  self.cylEntry = function () { var c = Math.cos(CYL_B0), s = Math.sin(CYL_B0); return [[c, 0, s], [0, 1, 0], [-s, 0, c]]; };
  self.setCylinderData = function (p1, p2) {             // p2 null = inf
    self.cylP = [p1.slice(), p2 ? p2.slice() : null];
    self.cylM = p2 ? mnorm([[1, 0], C.neg(p1), [1, 0], C.neg(p2)]) : [[1, 0], C.neg(p1), [0, 0], [1, 0]]; self.cylMc = self.cylEntry(); };
  self.cylZofT = function (t) { if (!self.cylM || isInf(t)) { if (self.cylM && isInf(t) && self.cylP[1]) { var w0 = mob(self.cylM, null); return w0 ? [Math.log(C.abs(w0)), Math.atan2(w0[1], w0[0])] : null; } return null; }
    var w = mob(self.cylM, t); if (w === null) return null; var a = C.abs(w); if (!(a > 0) || !isFinite(a)) return null; return [Math.log(a), Math.atan2(w[1], w[0])]; };
  self.cylTofZ = function (z) { var e = Math.exp(z[0]), w = [e*Math.cos(z[1]), e*Math.sin(z[1])]; if (!isFinite(e)) return null; return mob(minv(self.cylM), w); };
  var cuppDef = function () { return TWO_PI/(0.8*Math.max(50, H)); };
  var cylUpp = function () { return self.cupp || cuppDef(); };
  var cylSc = function () { return self.cylS || Math.min(0.34*W/self.cylL, 0.3*H); };
  self.cylScale = function () { return cylSc(); }; self.cylUppNow = function () { return cylUpp(); };
  self.setCz = function (z) { self.cz = [z[0], wrapPi(z[1])]; dirty = true; };
  self.cylHit = function (qx, qy) {                      // near hit of the view ray through q (view units): {s, h, phi, P} or null (miss / beyond the ends)
    var M = self.cylMc, B = [qx*M[0][0] + qy*M[1][0], qx*M[0][1] + qy*M[1][1], qx*M[0][2] + qy*M[1][2]], D = M[2];
    var A = D[1]*D[1] + D[2]*D[2], Bq = 2*(B[1]*D[1] + B[2]*D[2]), Cq = B[1]*B[1] + B[2]*B[2] - 1; if (!(A > 1e-14)) return null;
    var disc = Bq*Bq - 4*A*Cq; if (!(disc >= 0)) return null; var sq = Math.sqrt(disc), qq = -0.5*(Bq + (Bq >= 0 ? sq : -sq)), r1 = qq/A, r2 = qq !== 0 ? Cq/qq : r1, s = Math.max(r1, r2);
    var P = [B[0] + s*D[0], B[1] + s*D[1], B[2] + s*D[2]]; if (!(Math.abs(P[0]) <= self.cylL)) return null; if (!(D[1]*P[1] + D[2]*P[2] >= CYL_NZ)) return null;   // Amendment C4-A: strictly front-facing (n_z >= 1e-6)
    return { s: s, h: P[0], phi: Math.atan2(P[1], P[2]), P: P }; };
  self.cylNormalView = function (phi) { return mv(self.cylMc, [0, Math.sin(phi), Math.cos(phi)]); };
  self.cylZOfScreen = function (sx, sy) {
    if (self.cyl === 1) { var u = cylUpp(); return [self.cz[0] + (sx - W/2)*u, self.cz[1] - (sy - H/2)*u]; }
    var S0 = cylSc(), hh = self.cylHit((sx - W/2)/S0, (H/2 - sy)/S0); if (!hh) return null; return [self.cz[0] + hh.h, self.cz[1] + hh.phi]; };
  self.cylScreenOfZ = function (z, noVis) {              // flat: the translate nearest the screen center; 3D: null unless on the visible piece
    if (self.cyl === 1) { var u = cylUpp(), y = self.cz[1] + wrapPi(z[1] - self.cz[1]); return [W/2 + (z[0] - self.cz[0])/u, H/2 - (y - self.cz[1])/u]; }
    var h = z[0] - self.cz[0], ph = wrapPi(z[1] - self.cz[1]); if (!(Math.abs(h) <= self.cylL)) return null;
    var v = mv(self.cylMc, [h, Math.sin(ph), Math.cos(ph)]), S0 = cylSc();
    if (!(self.cylMc[2][1]*Math.sin(ph) + self.cylMc[2][2]*Math.cos(ph) >= CYL_NZ)) return null;   // Amendment C4-A: the same front-facing test as cylHit
    if (!noVis) { var hit = self.cylHit(v[0], v[1]); if (!hit || Math.abs(hit.s - v[2]) > 1e-7) return null; }
    return [W/2 + S0*v[0], H/2 - S0*v[1]]; };
  self.cylScreens = function (t) {                       // flat: every visible 2πi-translate of t's z
    var z = self.cylZofT(t); if (!z || self.cyl !== 1) return []; var u = cylUpp(), out = [], x = W/2 + (z[0] - self.cz[0])/u; if (x < -10 || x > W + 10) return out;
    var k0 = Math.floor((self.cz[1] - (H/2 + 10)*u - z[1])/TWO_PI), k1 = Math.ceil((self.cz[1] + (H/2 + 10)*u - z[1])/TWO_PI);
    for (var k = k0; k <= k1; k++) { var y = H/2 - (z[1] + TWO_PI*k - self.cz[1])/u; if (y >= -10 && y <= H + 10) out.push([x, y]); } return out; };
  self.setCylMode = function (m) { m = self.cylM ? (+m || 0) : 0; if (m === self.cyl) return; self.cyl = m; dirty = true; if (self.onCyl) self.onCyl(m); };
  self.cylReset = function () { if (self.cylDefault) self.cz = self.cylDefault.slice(); self.cupp = null; self.cylS = null; self.cylMc = self.cylEntry(); dirty = true; };
  self.cylDrag = function (dx, dy) {                     // rotation about the view axis (dy, dx, 0)/|d| by |d|/(1.5 Sc)
    var L = Math.hypot(dx, dy); if (!(L > 0)) return; var ang = L/(1.5*cylSc()), n = [dy/L, dx/L, 0], c = Math.cos(ang), s = Math.sin(ang), t = 1 - c;
    var Q = [[c + n[0]*n[0]*t, n[0]*n[1]*t - n[2]*s, n[0]*n[2]*t + n[1]*s], [n[1]*n[0]*t + n[2]*s, c + n[1]*n[1]*t, n[1]*n[2]*t - n[0]*s], [n[2]*n[0]*t - n[1]*s, n[2]*n[1]*t + n[0]*s, c + n[2]*n[2]*t]];
    var M = self.cylMc; self.cylMc = mnormO([0, 1, 2].map(function (i) { return [0, 1, 2].map(function (j) { return Q[i][0]*M[0][j] + Q[i][1]*M[1][j] + Q[i][2]*M[2][j]; }); })); dirty = true; };
  self.setCylRot = function (M) { self.cylMc = M ? mnormO(M) : self.cylEntry(); dirty = true; };
  self.cylSlide = function (dx, dy) { var S0 = cylSc(); self.setCz([self.cz[0] - dx/S0, self.cz[1] + dy/S0]); };          // the surface follows the cursor (entry rotation)
  self.cylPan = function (dx, dy) { var u = cylUpp(); self.setCz([self.cz[0] - dx*u, self.cz[1] + dy*u]); };
  var cylZoom = function (f, sx, sy) {
    if (self.cyl === 2) { self.cylS = Math.min(200*Math.min(W, H), Math.max(0.05*Math.min(W, H)/self.cylL, cylSc()*f)); dirty = true; return; }
    var b = sx === undefined ? null : self.cylZOfScreen(sx, sy); self.cupp = Math.min(3*TWO_PI/Math.max(50, H), Math.max(1e-7, cylUpp()/f));
    if (b) { var a = self.cylZOfScreen(sx, sy); self.setCz([self.cz[0] + b[0] - a[0], self.cz[1] + b[1] - a[1]]); } dirty = true; };
  self.cylZoom = cylZoom;
  self.cylUniforms = function (gl, U, GW) { gl.uniform1i(U('cyl'), self.cyl); if (!self.cyl) return; var Q = minv(self.cylM), s = GW/Math.max(1, W);
    gl.uniform2f(U('cA'), Q[0][0], Q[0][1]); gl.uniform2f(U('cB'), Q[1][0], Q[1][1]); gl.uniform2f(U('cC'), Q[2][0], Q[2][1]); gl.uniform2f(U('cD'), Q[3][0], Q[3][1]);
    gl.uniform2f(U('cz'), self.cz[0], self.cz[1]); gl.uniform1f(U('cupp'), cylUpp()/s); gl.uniform1f(U('cS'), cylSc()*s); gl.uniform1f(U('cL'), self.cylL);
    var M = self.cylMc; gl.uniform3f(U('cM0'), M[0][0], M[0][1], M[0][2]); gl.uniform3f(U('cM1'), M[1][0], M[1][1], M[1][2]); gl.uniform3f(U('cM2'), M[2][0], M[2][1], M[2][2]); };
  function cylShade(g, step) {                           // depth cue on the overlay: Lambert mask + a fade over the last unit at each end (GL colors untouched)
    var nx = Math.ceil(W/step), ny = Math.ceil(H/step); if (!shadeCv) shadeCv = document.createElement('canvas'); shadeCv.width = nx; shadeCv.height = ny;
    var sc = shadeCv.getContext('2d'), im = sc.createImageData(nx, ny), Lx = -0.42, Ly = 0.52, Lz = 0.74, Ln = Math.hypot(Lx, Ly, Lz), S0 = cylSc();
    for (var j = 0; j < ny; j++) for (var i = 0; i < nx; i++) { var sx = (i + 0.5)*step, sy = (j + 0.5)*step, h = self.cylHit((sx - W/2)/S0, (H/2 - sy)/S0); if (!h) continue;
      var n = self.cylNormalView(h.phi), l = Math.max(0, (n[0]*Lx + n[1]*Ly + n[2]*Lz)/Ln), f = Math.max(0, Math.abs(h.h) - (self.cylL - 1)), a = 1 - (1 - 0.5*(1 - l))*(1 - 0.75*f), o = 4*(j*nx + i); im.data[o + 3] = Math.round(255*a); }
    sc.putImageData(im, 0, 0); g.save(); g.imageSmoothingEnabled = true; g.drawImage(shadeCv, 0, 0, nx*step, ny*step); g.restore(); }
  function torShade(g, step) {                           // depth cue on the overlay: Lambert mask (GL colors untouched)
    var nx = Math.ceil(W/step), ny = Math.ceil(H/step); if (!shadeCv) shadeCv = document.createElement('canvas'); shadeCv.width = nx; shadeCv.height = ny;
    var sc = shadeCv.getContext('2d'), im = sc.createImageData(nx, ny), Lx = -0.42, Ly = 0.52, Lz = 0.74, Ln = Math.hypot(Lx, Ly, Lz), S0 = torSc();
    for (var j = 0; j < ny; j++) for (var i = 0; i < nx; i++) { var sx = (i + 0.5)*step, sy = (j + 0.5)*step, h = self.torHit((sx - W/2)/S0, (H/2 - sy)/S0); if (!h) continue;
      var n = self.torNormalView(h.x), l = Math.max(0, (n[0]*Lx + n[1]*Ly + n[2]*Lz)/Ln), o = 4*(j*nx + i); im.data[o + 3] = Math.round(255*0.5*(1 - l)); }
    sc.putImageData(im, 0, 0); g.save(); g.imageSmoothingEnabled = true; g.drawImage(shadeCv, 0, 0, nx*step, ny*step); g.restore(); }
  this.toScreen = function (p) {
    if (self.cyl) { var zc = self.cylZofT(p); if (!zc) return [NaN, NaN]; return self.cylScreenOfZ(zc) || [NaN, NaN]; }
    if (self.tor3d) { if (!p || !isFinite(p[0]) || !isFinite(p[1])) return [NaN, NaN]; return self.torScreenOfU(p) || [NaN, NaN]; }
    if (self.sph) { var w3 = self.toW(p); if (w3 === null) return p === null ? null : [NaN, NaN]; var s3 = self.screenOfW(w3); return s3 || (p === null ? null : [NaN, NaN]); }
    if (self.rot || isInf(p)) { var w = self.toW(p); if (w === null) return p === null ? null : [Infinity, Infinity]; return [W/2 + (w[0] - self.ctr[0])/self.upp, H/2 - (w[1] - self.ctr[1])/self.upp]; }
    return [W/2 + (p[0] - self.ctr[0])/self.upp, H/2 - (p[1] - self.ctr[1])/self.upp]; };
  this.toPlane = function (sx, sy) {
    if (self.cyl) { var zp = self.cylZOfScreen(sx, sy); if (!zp) return [NaN, NaN]; var tp = self.cylTofZ(zp); return tp === null ? [Infinity, Infinity] : tp; }
    if (self.tor3d) { var u3 = self.torUOfScreen(sx, sy); return u3 || [NaN, NaN]; }
    if (self.sph) { var w3 = self.wOfScreen(sx, sy); if (!w3) return [NaN, NaN]; var t3 = self.fromW(w3); return t3 === null ? [Infinity, Infinity] : t3; }
    var w = [self.ctr[0] + (sx - W/2)*self.upp, self.ctr[1] - (sy - H/2)*self.upp]; if (!self.rot) return w; var t = mob(minv(self.rot), w); return t === null ? [Infinity, Infinity] : t; };
  // Rinv for the shader (pixel w -> chart t); identity -> rotOn 0
  self.rotUniforms = function (gl, U) { gl.uniform1i(U('rotOn'), self.rot && !self.cyl ? 1 : 0); if (self.rot && !self.cyl) { var Q = minv(self.rot); gl.uniform2f(U('rA'), Q[0][0], Q[0][1]); gl.uniform2f(U('rB'), Q[1][0], Q[1][1]); gl.uniform2f(U('rC'), Q[2][0], Q[2][1]); gl.uniform2f(U('rD'), Q[3][0], Q[3][1]); } };
  this.size = function () { return [W, H, dpr]; };
  function render() {
    var q = interacting ? 0.4 : 1, GW = Math.max(1, Math.round(W*dpr*q)), GH = Math.max(1, Math.round(H*dpr*q));
    if (gc.width !== GW || gc.height !== GH) { gc.width = GW; gc.height = GH; }
    gl.viewport(0, 0, GW, GH);
    if (self.df64Active()) { dfr.drawPage(DF.pack(df64State(GW, GH, interacting))); showPrec(); } else {
    gl.useProgram(prog);
    gl.uniform2f(U('res'), GW, GH); gl.uniform2f(U('ctr'), self.ctr[0], self.ctr[1]); gl.uniform1f(U('upp'), self.upp*W/Math.max(1, GW)*1);
    gl.uniform1i(U('maxIt'), interacting ? Math.min(self.maxIt, 150) : self.maxIt); gl.uniform1f(U('delta'), self.delta); gl.uniform1f(U('tolP'), self.tolP);
    gl.uniform1i(U('bands'), self.bands ? 1 : 0); gl.uniform1i(U('plain'), self.plain ? 1 : 0); gl.uniform1i(U('perCol'), self.perCol ? 1 : 0);
    self.rotUniforms(gl, U); gl.uniform1i(U('sph'), self.sph ? 1 : 0); if (self.sph) gl.uniform1f(U('sphR'), rho()*GW/Math.max(1, W)); if (self.tor) self.torUniforms(gl, U, GW); self.cylUniforms(gl, U, GW);
    self.setUniforms(gl, U);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    showPrec(); }
    var g = self.overlay; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H);
    if (self.sph) { var R0 = rho(), gr = g.createRadialGradient(W/2 - .35*R0, H/2 - .35*R0, .1*R0, W/2, H/2, R0);   // depth cue on the overlay only (GL colors untouched)
      gr.addColorStop(0, 'rgba(255,255,255,0.10)'); gr.addColorStop(0.7, 'rgba(0,0,0,0)'); gr.addColorStop(1, 'rgba(0,0,0,0.35)');
      g.fillStyle = gr; g.beginPath(); g.arc(W/2, H/2, R0, 0, 2*Math.PI); g.fill(); g.strokeStyle = 'rgba(255,255,255,.35)'; g.lineWidth = 1; g.stroke(); }
    if (self.tor3d) torShade(g, interacting ? 8 : 3);
    if (self.cyl === 2) cylShade(g, interacting ? 8 : 3);
    self.drawOverlay(g, W, H);
    if (rect) { g.setLineDash([5, 4]); g.strokeStyle = '#fff'; g.lineWidth = 1.5; g.strokeRect(Math.min(rect[0], rect[2]), Math.min(rect[1], rect[3]), Math.abs(rect[2] - rect[0]), Math.abs(rect[3] - rect[1]));
      g.strokeStyle = '#000'; g.lineDashOffset = 4.5; g.strokeRect(Math.min(rect[0], rect[2]), Math.min(rect[1], rect[3]), Math.abs(rect[2] - rect[0]), Math.abs(rect[3] - rect[1])); g.setLineDash([]); g.lineDashOffset = 0; }
    self.onView();
  }
  // ---- df64: the state in float64 (planeview's own values, then every uniform the page's setUniforms sets, recorded by name
  // with its float64 value; pages pass Float64Array where they would round to Float32Array when gl.isRecorder is set)
  function df64State(GW, GH, inter) {
    var v = {}, rec = { isRecorder: true, v: v };
    ['uniform1i', 'uniform1f', 'uniform1ui'].forEach(function (m) { rec[m] = function (n, x) { v[n] = x; }; });
    rec.uniform2f = function (n, x, y) { v[n] = [x, y]; }; rec.uniform3f = function (n, x, y, z) { v[n] = [x, y, z]; }; rec.uniform4f = function (n, x, y, z, w) { v[n] = [x, y, z, w]; };
    ['uniform1fv', 'uniform2fv', 'uniform3fv', 'uniform4fv', 'uniform1iv', 'uniform2iv'].forEach(function (m) { rec[m] = function (n, a) { v[n] = Array.from(a); }; });
    rec.uniformMatrix4fv = rec.uniformMatrix3fv = function () {};
    v.maxIt = inter ? Math.min(self.maxIt, 150) : self.maxIt; v.delta = self.delta; v.tolP = self.tolP64;
    v.bands = self.bands ? 1 : 0; v.plain = self.plain ? 1 : 0; v.perCol = self.perCol ? 1 : 0;
    self.setUniforms(rec, function (n) { return n; });
    return { res: [GW, GH], ctr: self.ctr.slice(), upp: self.upp*W/Math.max(1, GW), sph: self.sph ? 1 : 0, sphR: rho()*GW/Math.max(1, W),
             rot: self.rot ? minv(self.rot) : null, rec: v };
  }
  function hashCanvas() { var GW = gc.width, GH = gc.height, px = new Uint8Array(4*GW*GH); gl.bindFramebuffer(gl.FRAMEBUFFER, null); gl.readPixels(0, 0, GW, GH, gl.RGBA, gl.UNSIGNED_BYTE, px);
    var h = 0x811c9dc5; for (var i = 0; i < px.length; i++) { h ^= px[i]; h = Math.imul(h, 0x01000193) >>> 0; } return { w: GW, h: GH, fnv1a: ('00000000' + h.toString(16)).slice(-8) }; }
  // test hook (window.__rat2Df64 on each page): set views programmatically, read flat codes / debug points / the uniform echo
  self.df64Hook = function () {
    var snap = function (o) { var GW = Math.max(1, Math.round(W*dpr)), GH = Math.max(1, Math.round(H*dpr)), S = df64State(GW, GH, false); return { S: S, u: DF.pack(S, o || {}), GW: GW, GH: GH }; };
    var plainU = function (u) { var o = {}; Object.keys(u).forEach(function (k) { var x = u[k]; o[k] = (x && typeof x === 'object' && !Array.isArray(x)) ? Array.from(x) : x; }); return o; };
    var ready = function () { var r = dfRenderer(); if (!r || !r.ok || !r.build()) return r ? r.error : 'js/glsl_df64.js did not load'; return null; };
    var info = function () { var ext = gl.getExtension('WEBGL_debug_renderer_info'), r = dfr;
      return { requested: self.df64, active: self.df64Active(), allowed: self.df64Allowed() && !self.tor3d && !self.cyl, avail: self.df64Avail(), err: self.df64Err, label: self.precLabel(), badge: badge.textContent,
               renderer: ext ? gl.getParameter(ext.UNMASKED_RENDERER_WEBGL) : null, maxVec: r ? r.maxVec : null, need: r ? r.need : null, cbf: !!(r && r.cbf),
               df64sha: window.DF64 ? window.DF64.GLSL_SHA256 : null, size: self.size(), dpr: window.devicePixelRatio, minUpp: minUpp(), sphMax: sphMax(),
               view: { ctr: self.ctr.slice(), upp: self.upp, sph: self.sph, sphRho: self.sphRho, rot: self.rot, maxIt: self.maxIt, delta: self.delta, tolP: self.tolP, tolP64: self.tolP64 } }; };
    return {
      info: info,
      setDf64: function (on) { (self.onDf64Request || self.setDf64)(on); return info(); },
      pin: function (w, h) { w = w || 640; h = h || 480; var st = host.style; st.position = 'fixed'; st.left = '0px'; st.top = '0px'; st.right = 'auto'; st.bottom = 'auto'; st.inset = ''; st.width = w + 'px'; st.height = h + 'px'; st.zIndex = '50';
        resize(); return self.size(); },
      setView: function (o) { o = o || {};
        if (o.rot !== undefined) self.setRot(o.rot); if (o.sph !== undefined) { self.sph = !!o.sph; } if (o.sphRho !== undefined) self.sphRho = o.sphRho;
        if (o.ctr) self.ctr = o.ctr.slice(); if (o.upp !== undefined) self.upp = o.upp;
        ['maxIt', 'delta', 'tolP', 'tolP64', 'bands', 'perCol', 'plain'].forEach(function (k) { if (o[k] !== undefined) self[k] = o[k]; });
        interacting = false; clearTimeout(idleT); dirty = true; return info().view; },
      state: function (o) { var q = snap(o); return { S: q.S, u: plainU(q.u), GW: q.GW, GH: q.GH }; },
      flat: function (pixels, o) { var e = ready(); if (e) return { error: e }; var q = snap(o), r = dfr.readPixelsAt(pixels, q.GW, q.GH, q.u, 1);
        return r.out ? { codes: r.out.map(function (x) { return x.code; }), k: r.out.map(function (x) { return x.k; }), glError: r.glError } : r; },
      debug: function (pixels, o) { var e = ready(); if (e) return { error: e }; var q = snap(o), r = dfr.readPixelsAt(pixels, q.GW, q.GH, q.u, 2);
        return r.out ? { pts: r.out, glError: r.glError } : r; },
      echo: function (o) { var e = ready(); if (e) return { error: e }; var q = snap(o), r = dfr.readEcho(q.u); if (!r.out) return r;
        return { out: Array.from(r.out), names: r.names, src: q.u.src, packed: Array.from(DF.echoArray(q.u)), glError: r.glError }; },
      render: function () { interacting = false; render(); dirty = false; return hashCanvas(); },
      loseContext: function () { var x = gl.getExtension('WEBGL_lose_context'); if (!x) return false; x.loseContext(); setTimeout(function () { x.restoreContext(); }, 50); return true; },
      lost: function () { return lost; },
      pause: function (on) { paused = !!on; if (!paused) dirty = true; return paused; }
    };
  };
  var paused = false;                        // test hook only: no frames while paused (readbacks are offscreen)
  function loop() { if (dirty && W > 0 && H > 0 && !lost && !paused) { dirty = false; render(); } requestAnimationFrame(loop); }
  gc.addEventListener('webglcontextlost', function (e) { e.preventDefault(); lost = true; });
  gc.addEventListener('webglcontextrestored', function () { initGL(); var was = self.df64; dfr = null; if (was) self.setDf64(true); lost = false; dirty = true; showPrec(); });
  requestAnimationFrame(loop);
  var down = null, last = null, moved = 0, pts = new Map(), pinch0 = null;
  var rect = null, rotating = false;                // Shift + drag: zoom to the dragged rectangle (2026-11-11)
  gc.addEventListener('pointerdown', function (e) { pts.set(e.pointerId, [e.clientX, e.clientY]); gc.setPointerCapture(e.pointerId);
    if (pts.size === 1) { down = [e.clientX, e.clientY]; last = down; moved = 0; rotating = self.canRotate && (e.metaKey || e.ctrlKey) && !e.shiftKey; self._slide = (e.metaKey || e.ctrlKey) && !e.shiftKey; if (e.shiftKey && !self.sph && !self.tor3d && !self.cyl) { var r0 = gc.getBoundingClientRect(); rect = [e.clientX - r0.left, e.clientY - r0.top, e.clientX - r0.left, e.clientY - r0.top]; } } else { pinch0 = null; moved = 99; rect = null; } });
  gc.addEventListener('pointermove', function (e) {
    if (!pts.has(e.pointerId)) return; pts.set(e.pointerId, [e.clientX, e.clientY]);
    if (pts.size === 2) { var a = Array.from(pts.values()), d = Math.hypot(a[0][0] - a[1][0], a[0][1] - a[1][1]);
      if (pinch0) { if (self.cyl) cylZoom(d/pinch0); else if (self.tor3d) torZoom(d/pinch0); else if (self.sph) self.sphRho = Math.min(sphMax(), Math.max(0.1*Math.min(W, H), rho()*d/pinch0)); else { pushView(true); self.upp *= pinch0/d; dfClamp(); } dirty = true; poke(); } pinch0 = d; return; }
    if (!down) return;
    if (rect) { var r1 = gc.getBoundingClientRect(); rect[2] = e.clientX - r1.left; rect[3] = e.clientY - r1.top; moved = 99; dirty = true; return; }
    moved = Math.max(moved, Math.hypot(e.clientX - down[0], e.clientY - down[1]));
    if (self.cyl === 1) { self.cylPan(e.clientX - last[0], e.clientY - last[1]); last = [e.clientX, e.clientY]; poke(); return; }   // flat cylinder: drag scrolls along and around (Im z wraps)
    if (self.cyl === 2) { if (moved > 4) { if (self._slide) self.cylSlide(e.clientX - last[0], e.clientY - last[1]); else self.cylDrag(e.clientX - last[0], e.clientY - last[1]); last = [e.clientX, e.clientY]; poke(); } return; }   // 3D cylinder: drag rotates, Cmd/Ctrl-drag slides
    if (self.tor3d) { if (moved > 4) { if (self._slide) self.torSlide(e.clientX - last[0], e.clientY - last[1]); else self.torDrag(e.clientX - last[0], e.clientY - last[1]); last = [e.clientX, e.clientY]; poke(); } return; }   // ⌘/Ctrl-drag slides the surface around the torus (owner 2026-12-13)   // 3D torus: drag rotates the embedding
    if (rotating || self.sph) { if (moved > 4) { var rr = gc.getBoundingClientRect(); self.rotDrag([last[0] - rr.left, last[1] - rr.top], [e.clientX - rr.left, e.clientY - rr.top]); last = [e.clientX, e.clientY]; dirty = true; poke(); } return; }   // Cmd / Ctrl + drag: rotate the sphere
    self.ctr[0] -= (e.clientX - last[0])*self.upp; self.ctr[1] += (e.clientY - last[1])*self.upp; last = [e.clientX, e.clientY];
    dirty = true; poke(); });
  // zoom history (2026-11-13): Command / Ctrl + click undoes the last zoom or unzoom (z / x, wheel, pinch, Shift-drag box); a run of wheel / pinch events is one step
  var hist = [], lastCont = 0;
  var pushView = function (cont) { var now = Date.now(); if (cont && now - lastCont < 600) { lastCont = now; return; } if (cont) lastCont = now; hist.push([self.ctr[0], self.ctr[1], self.upp]); if (hist.length > 200) hist.shift(); };
  self.undoZoom = function () { var h = hist.pop(); if (!h) return false; self.ctr = [h[0], h[1]]; self.upp = h[2]; lastCont = 0; dirty = true; poke(); return true; };
  self.pushView = pushView;
  gc.addEventListener('pointerup', function (e) { pts.delete(e.pointerId); if (pts.size) return;
    var wasDown = down; down = null;
    if (rect) { var rw = Math.abs(rect[2] - rect[0]), rh = Math.abs(rect[3] - rect[1]), rc = rect; rect = null; dirty = true;
      if (rw <= 8 && rh <= 8 && (e.metaKey || e.ctrlKey)) { pushView(false); var zb = self.toPlane(rc[0], rc[1]); self.upp = Math.min(10, self.upp*2); var za = self.toPlane(rc[0], rc[1]); self.ctr[0] += zb[0] - za[0]; self.ctr[1] += zb[1] - za[1]; poke(); return; }   // Command + Shift + click: zoom out by 2 (2026-11-13)
      if (rw > 8 && rh > 8) { pushView(false); self.ctr = self.toPlane((rc[0] + rc[2])/2, (rc[1] + rc[3])/2); self.upp *= Math.max(rw/W, rh/H); dfClamp(); poke(); } return; }
    if (!wasDown || moved > 4) return;
    var r = gc.getBoundingClientRect();
    if (e.metaKey || e.ctrlKey) { if (!self.sph && !self.tor3d && !self.cyl) self.undoZoom(); return; }      // Command (or Ctrl) + click: undo the last zoom / unzoom; no pick
    var pk = self.toPlane(e.clientX - r.left, e.clientY - r.top); if ((self.sph || self.tor3d || self.cyl) && !(isFinite(pk[0]) || isInf(pk))) return;   // 3D: a click off the sphere picks nothing
    self.onPick(pk, [e.clientX - r.left, e.clientY - r.top]); });
  // hotkeys (2026-11-10): z = zoom in, x = zoom out, at the cursor; self.mouse = plane point under the cursor
  self.mouse = null; var lastXY = null;
  gc.addEventListener('pointermove', function (e) { var r = gc.getBoundingClientRect(); lastXY = [e.clientX - r.left, e.clientY - r.top]; self.mouse = self.toPlane(lastXY[0], lastXY[1]); });
  gc.addEventListener('pointerleave', function () { lastXY = null; self.mouse = null; });
  window.addEventListener('keydown', function (e) {
    if (!lastXY || e.target.tagName === 'INPUT' || e.target.tagName === 'SELECT' || (e.key !== 'z' && e.key !== 'x')) return;
    if (self.cyl) { cylZoom(e.key === 'z' ? 1.6 : 1/1.6, lastXY[0], lastXY[1]); poke(); return; }
    if (self.tor3d) { torZoom(e.key === 'z' ? 1.6 : 1/1.6); poke(); return; }
    if (self.sph) { self.sphRho = Math.min(sphMax(), Math.max(0.1*Math.min(W, H), rho()*(e.key === 'z' ? 1.6 : 1/1.6))); dirty = true; poke(); return; }
    pushView(false); var before = self.toPlane(lastXY[0], lastXY[1]); self.upp *= e.key === 'z' ? 1/1.6 : 1.6; self.upp = Math.min(10, Math.max(minUpp(), self.upp));
    var after = self.toPlane(lastXY[0], lastXY[1]); self.ctr[0] += before[0] - after[0]; self.ctr[1] += before[1] - after[1]; dirty = true; poke(); });
  gc.addEventListener('wheel', function (e) { e.preventDefault();
    var dY = e.deltaY*(e.deltaMode === 1 ? 33 : e.deltaMode === 2 ? 400 : 1);   // Firefox: deltaMode 1 = lines (2026-11-25, Firefox)
    if (self.cyl) { var rq = gc.getBoundingClientRect(); cylZoom(Math.exp(-dY*0.0015), e.clientX - rq.left, e.clientY - rq.top); poke(); return; }
    if (self.tor3d) { torZoom(Math.exp(-dY*0.0015)); poke(); return; }
    if (self.sph) { self.sphRho = Math.min(sphMax(), Math.max(0.1*Math.min(W, H), rho()*Math.exp(-dY*0.0015))); dirty = true; poke(); return; }
    pushView(true); var r = gc.getBoundingClientRect(), sx = e.clientX - r.left, sy = e.clientY - r.top, before = self.toPlane(sx, sy);
    self.upp = Math.min(10, Math.max(minUpp(), self.upp*Math.exp(dY*0.0015)));
    var after = self.toPlane(sx, sy); self.ctr[0] += before[0] - after[0]; self.ctr[1] += before[1] - after[1];
    dirty = true; poke(); }, { passive: false });
}
