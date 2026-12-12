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
  var prog = gl.createProgram(); gl.attachShader(prog, sh(gl.VERTEX_SHADER, GLSL.vs)); gl.attachShader(prog, sh(gl.FRAGMENT_SHADER, GLSL.fs()));
  gl.linkProgram(prog); if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(prog));
  gl.useProgram(prog);
  var buf = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, buf); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW);
  var loc = gl.getAttribLocation(prog, 'p'); gl.enableVertexAttribArray(loc); gl.vertexAttribPointer(loc, 2, gl.FLOAT, false, 0, 0);
  var U = function (n) { return gl.getUniformLocation(prog, n); };
  this.U = U;
  this.ctr = (opts.ctr || [0, 0]).slice(); this.upp = opts.upp || 0.01;
  this.maxIt = opts.maxIt || 400; this.bands = true; this.plain = false; this.delta = opts.delta || 1e-3; this.tolP = 1e-5;
  this.setUniforms = opts.setUniforms || function () {};
  this.drawOverlay = opts.drawOverlay || function () {};
  this.onPick = opts.onPick || function () {};
  this.onView = opts.onView || function () {};
  var dpr = 1, W = 0, H = 0, dirty = true, interacting = false, idleT = null;
  function resize() { dpr = window.devicePixelRatio || 1; W = host.clientWidth; H = host.clientHeight;
    oc.width = Math.round(W*dpr); oc.height = Math.round(H*dpr); dirty = true; }
  this.resize = resize;
  if (window.ResizeObserver) new ResizeObserver(resize).observe(host); else window.addEventListener('resize', resize);
  resize();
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
  self.centerOn = function (t) { if (self.sph) { self.rotCentre(t); return; } var w = self.toW(t); if (w === null) { self.rotCentre(null); return; } self.ctr = w.slice(); dirty = true; };   // the view moves (no rotation) unless t is at inf of the view; 3D: rotate t to the front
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
  this.toScreen = function (p) {
    if (self.sph) { var w3 = self.toW(p); if (w3 === null) return p === null ? null : [NaN, NaN]; var s3 = self.screenOfW(w3); return s3 || (p === null ? null : [NaN, NaN]); }
    if (self.rot || isInf(p)) { var w = self.toW(p); if (w === null) return p === null ? null : [Infinity, Infinity]; return [W/2 + (w[0] - self.ctr[0])/self.upp, H/2 - (w[1] - self.ctr[1])/self.upp]; }
    return [W/2 + (p[0] - self.ctr[0])/self.upp, H/2 - (p[1] - self.ctr[1])/self.upp]; };
  this.toPlane = function (sx, sy) {
    if (self.sph) { var w3 = self.wOfScreen(sx, sy); if (!w3) return [NaN, NaN]; var t3 = self.fromW(w3); return t3 === null ? [Infinity, Infinity] : t3; }
    var w = [self.ctr[0] + (sx - W/2)*self.upp, self.ctr[1] - (sy - H/2)*self.upp]; if (!self.rot) return w; var t = mob(minv(self.rot), w); return t === null ? [Infinity, Infinity] : t; };
  // Rinv for the shader (pixel w -> chart t); identity -> rotOn 0
  self.rotUniforms = function (gl, U) { gl.uniform1i(U('rotOn'), self.rot ? 1 : 0); if (self.rot) { var Q = minv(self.rot); gl.uniform2f(U('rA'), Q[0][0], Q[0][1]); gl.uniform2f(U('rB'), Q[1][0], Q[1][1]); gl.uniform2f(U('rC'), Q[2][0], Q[2][1]); gl.uniform2f(U('rD'), Q[3][0], Q[3][1]); } };
  this.size = function () { return [W, H, dpr]; };
  function render() {
    var q = interacting ? 0.4 : 1, GW = Math.max(1, Math.round(W*dpr*q)), GH = Math.max(1, Math.round(H*dpr*q));
    if (gc.width !== GW || gc.height !== GH) { gc.width = GW; gc.height = GH; }
    gl.viewport(0, 0, GW, GH);
    gl.uniform2f(U('res'), GW, GH); gl.uniform2f(U('ctr'), self.ctr[0], self.ctr[1]); gl.uniform1f(U('upp'), self.upp*W/Math.max(1, GW)*1);
    gl.uniform1i(U('maxIt'), interacting ? Math.min(self.maxIt, 150) : self.maxIt); gl.uniform1f(U('delta'), self.delta); gl.uniform1f(U('tolP'), self.tolP);
    gl.uniform1i(U('bands'), self.bands ? 1 : 0); gl.uniform1i(U('plain'), self.plain ? 1 : 0); gl.uniform1i(U('perCol'), self.perCol ? 1 : 0);
    self.rotUniforms(gl, U); gl.uniform1i(U('sph'), self.sph ? 1 : 0); if (self.sph) gl.uniform1f(U('sphR'), rho()*GW/Math.max(1, W));
    self.setUniforms(gl, U);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    var g = self.overlay; g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H);
    if (self.sph) { var R0 = rho(), gr = g.createRadialGradient(W/2 - .35*R0, H/2 - .35*R0, .1*R0, W/2, H/2, R0);   // depth cue on the overlay only (GL colors untouched)
      gr.addColorStop(0, 'rgba(255,255,255,0.10)'); gr.addColorStop(0.7, 'rgba(0,0,0,0)'); gr.addColorStop(1, 'rgba(0,0,0,0.35)');
      g.fillStyle = gr; g.beginPath(); g.arc(W/2, H/2, R0, 0, 2*Math.PI); g.fill(); g.strokeStyle = 'rgba(255,255,255,.35)'; g.lineWidth = 1; g.stroke(); }
    self.drawOverlay(g, W, H);
    if (rect) { g.setLineDash([5, 4]); g.strokeStyle = '#fff'; g.lineWidth = 1.5; g.strokeRect(Math.min(rect[0], rect[2]), Math.min(rect[1], rect[3]), Math.abs(rect[2] - rect[0]), Math.abs(rect[3] - rect[1]));
      g.strokeStyle = '#000'; g.lineDashOffset = 4.5; g.strokeRect(Math.min(rect[0], rect[2]), Math.min(rect[1], rect[3]), Math.abs(rect[2] - rect[0]), Math.abs(rect[3] - rect[1])); g.setLineDash([]); g.lineDashOffset = 0; }
    self.onView();
  }
  function loop() { if (dirty && W > 0 && H > 0) { dirty = false; render(); } requestAnimationFrame(loop); }
  requestAnimationFrame(loop);
  var down = null, last = null, moved = 0, pts = new Map(), pinch0 = null;
  var rect = null, rotating = false;                // Shift + drag: zoom to the dragged rectangle (2026-11-11)
  gc.addEventListener('pointerdown', function (e) { pts.set(e.pointerId, [e.clientX, e.clientY]); gc.setPointerCapture(e.pointerId);
    if (pts.size === 1) { down = [e.clientX, e.clientY]; last = down; moved = 0; rotating = self.canRotate && (e.metaKey || e.ctrlKey) && !e.shiftKey; if (e.shiftKey && !self.sph) { var r0 = gc.getBoundingClientRect(); rect = [e.clientX - r0.left, e.clientY - r0.top, e.clientX - r0.left, e.clientY - r0.top]; } } else { pinch0 = null; moved = 99; rect = null; } });
  gc.addEventListener('pointermove', function (e) {
    if (!pts.has(e.pointerId)) return; pts.set(e.pointerId, [e.clientX, e.clientY]);
    if (pts.size === 2) { var a = Array.from(pts.values()), d = Math.hypot(a[0][0] - a[1][0], a[0][1] - a[1][1]);
      if (pinch0) { if (self.sph) self.sphRho = Math.min(200*Math.min(W, H), Math.max(0.1*Math.min(W, H), rho()*d/pinch0)); else { pushView(true); self.upp *= pinch0/d; } dirty = true; poke(); } pinch0 = d; return; }
    if (!down) return;
    if (rect) { var r1 = gc.getBoundingClientRect(); rect[2] = e.clientX - r1.left; rect[3] = e.clientY - r1.top; moved = 99; dirty = true; return; }
    moved = Math.max(moved, Math.hypot(e.clientX - down[0], e.clientY - down[1]));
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
      if (rw > 8 && rh > 8) { pushView(false); self.ctr = self.toPlane((rc[0] + rc[2])/2, (rc[1] + rc[3])/2); self.upp *= Math.max(rw/W, rh/H); poke(); } return; }
    if (!wasDown || moved > 4) return;
    var r = gc.getBoundingClientRect();
    if (e.metaKey || e.ctrlKey) { if (!self.sph) self.undoZoom(); return; }      // Command (or Ctrl) + click: undo the last zoom / unzoom; no pick
    var pk = self.toPlane(e.clientX - r.left, e.clientY - r.top); if (self.sph && !(isFinite(pk[0]) || isInf(pk))) return;   // 3D: a click off the sphere picks nothing
    self.onPick(pk, [e.clientX - r.left, e.clientY - r.top]); });
  // hotkeys (2026-11-10): z = zoom in, x = zoom out, at the cursor; self.mouse = plane point under the cursor
  self.mouse = null; var lastXY = null;
  gc.addEventListener('pointermove', function (e) { var r = gc.getBoundingClientRect(); lastXY = [e.clientX - r.left, e.clientY - r.top]; self.mouse = self.toPlane(lastXY[0], lastXY[1]); });
  gc.addEventListener('pointerleave', function () { lastXY = null; self.mouse = null; });
  window.addEventListener('keydown', function (e) {
    if (!lastXY || e.target.tagName === 'INPUT' || e.target.tagName === 'SELECT' || (e.key !== 'z' && e.key !== 'x')) return;
    if (self.sph) { self.sphRho = Math.min(200*Math.min(W, H), Math.max(0.1*Math.min(W, H), rho()*(e.key === 'z' ? 1.6 : 1/1.6))); dirty = true; poke(); return; }
    pushView(false); var before = self.toPlane(lastXY[0], lastXY[1]); self.upp *= e.key === 'z' ? 1/1.6 : 1.6; self.upp = Math.min(10, Math.max(1e-7, self.upp));
    var after = self.toPlane(lastXY[0], lastXY[1]); self.ctr[0] += before[0] - after[0]; self.ctr[1] += before[1] - after[1]; dirty = true; poke(); });
  gc.addEventListener('wheel', function (e) { e.preventDefault();
    var dY = e.deltaY*(e.deltaMode === 1 ? 33 : e.deltaMode === 2 ? 400 : 1);   // Firefox: deltaMode 1 = lines (2026-11-25, Firefox)
    if (self.sph) { self.sphRho = Math.min(200*Math.min(W, H), Math.max(0.1*Math.min(W, H), rho()*Math.exp(-dY*0.0015))); dirty = true; poke(); return; }
    pushView(true); var r = gc.getBoundingClientRect(), sx = e.clientX - r.left, sy = e.clientY - r.top, before = self.toPlane(sx, sy);
    self.upp = Math.min(10, Math.max(1e-7, self.upp*Math.exp(dY*0.0015)));
    var after = self.toPlane(sx, sy); self.ctr[0] += before[0] - after[0]; self.ctr[1] += before[1] - after[1];
    dirty = true; poke(); }, { passive: false });
}
