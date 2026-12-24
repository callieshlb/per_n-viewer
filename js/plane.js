// E96: parameter pane for kind = plane (Per_1 .. Per_4) and kind = torus (Per_5). URL: plane.html?m=<model id>
'use strict';
window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'df64') window.__df64Early = d; });   // df64 state from the shell, before the pane exists
(async function () {
  const id = new URLSearchParams(location.search).get('m') || 'per1';
  const man = await fetch('models/manifest.json?v=20261222084500').then(r => r.json());
  const E = man.models.find(m => m.id === id);
  if (E.mg) PM.mergeRegister(E.family, E.mg);   // Merge_{a,b} pages (runs/2026-12-12-MERGE/pages)
  const C = await fetch(E.census + '?v=20261222084500').then(r => r.json());
  const torus = E.kind === 'torus', T5 = PM.T5;
  const $ = s => document.getElementById(s);
  $('title').innerHTML = E.title; $('nf').innerHTML = E.normal; $('about').innerHTML = E.about || '';
  document.title = E.titleText || id;
  $('legend').innerHTML = GLSL.LEGEND(E.n, E.palette).map(([c, t]) => [c, E.preper ? t.replace('captured, phase', 'attracted to the landing cycle, phase') : t]).map(([c, t]) => `<span class="sw" style="background:${c}"></span><span>${t}</span>`).join('');
  if (torus) (E.preper ? ['sml', 'sm'] : ['gnl', 'gn', 'vil', 'vi', 'sml', 'sm']).forEach(k => { $(k).style.display = ''; });
  const opt = { mk: true, ml: true, sl: false, gn: false, vi: false, sm: true, rc: false };      // sl: labels of the PrePer special points, off by default (2026-11-25)      // real circles opt-in (2026-11-10)
  if (E.real) ['rcl', 'rc'].forEach(k => { $(k).style.display = ''; });
  ['mk', 'ml', 'gn', 'vi', 'sm', 'rc'].forEach(k => { $(k).onchange = e => { opt[k] = e.target.checked; pv.redraw(); }; });
  $('pcl').innerHTML = GLSL.PERPAL.map((c, i) => `<span style="display:inline-block;min-width:13px;text-align:center;font-size:10px;background:rgb(${c.join(',')})">${i + 2}</span>`).join('');
  $('pc').onchange = e => { pv.perCol = e.target.checked; pv.redraw(); };
  // hotkeys (2026-11-10): r real circles, g G_n edges, e violet arrows, p period colors, l labels, k markers, b bands, f torus seams (was s; 's' = 3D since the torus 3D view), +/- iterates; t, i go to the dynamical pane
  const PKEY = { G: 'gl', r: 'rc', g: 'gn', e: 'vi', p: 'pc', l: 'ml', k: 'mk', w: 'bands', f: 'sm', b: 'bt' };   // b = bitransitive centers (2026-11-12; j kept), w = escape-time bands (was o, before that b); o goes to the dynamical pane (critical orbit)
  function sph3d() { const el = $('r3d'); if (!el) return false; el.checked = !el.checked; el.dispatchEvent(new Event('change')); return true; }   // 's' = 3D sphere (g = 0) / 3D torus (g = 1) on/off (owner 2026-12-12)
  function paneKey(key) {
    if (parent !== window && (/^[0-9PM?\[\]]$/.test(key) || key === 'Escape')) { parent.postMessage({ e96: 'nav', key }, '*'); return key !== 'Escape'; }   // curve navigation keys go to the shell (owner 2026-12-13)
    if (key === 's') { if (parent !== window) { parent.postMessage({ e96: 'key', key: 's' }, '*'); return true; } if (sph3d()) return true; }   // in the shell, the shell decides which pane (the one under the mouse)
    if (key === 'n') { const el = $('rcyl'); if (el) { el.value = String((+el.value + 1) % 3); el.dispatchEvent(new Event('change')); } return true; }   // cylinder off / flat / 3D (genus 0, 2 punctures)
    if ((E.preper || E.mg) && 'bgGea'.includes(key)) return true;           // Per_n-only tools are off on PrePer / Merge pages
    if (key === 'e' && $('raybox') && $('raybox').style.display !== 'none') { $('side').classList.remove('min'); $('minb').textContent = '–'; $('raybox').open = true; window.focus(); $('rayin').focus(); $('rayin').select(); return true; }   // e: external ray prompt where the ray tool exists (Per_1; owner 2026-12-13); Enter draws
    if (PKEY[key]) { const el = $(PKEY[key]); if (!el || el.style.display === 'none') return true; el.checked = !el.checked; el.dispatchEvent(new Event('change')); return true; }
    if (key === '+' || key === '=' || key === '-') { const el = $('pit'); el.value = Math.max(+el.min, Math.min(+el.max, +el.value + (key === '-' ? -1 : 1)*100)); el.dispatchEvent(new Event('input')); return true; }
    if (key === 'a') { $('side').classList.remove('min'); $('minb').textContent = '–'; window.focus(); $('bta').focus(); $('bta').select(); return true; }
    if (key === 't' || key === 'i' || key === 'o' || key === 'u' || key === 'c' || key === 'h' || key === 'j') { parent.postMessage({ e96: 'key', key }, '*'); return true; }
    return false;
  }
  window.addEventListener('keydown', e => { if (e.target.tagName === 'INPUT' && e.target.type !== 'checkbox' && e.target.type !== 'range' || e.target.tagName === 'SELECT' || e.metaKey || e.ctrlKey || e.altKey) return; if (paneKey(e.key)) e.preventDefault(); });
  window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'key' && 'rgepabGfn'.includes(d.key)) paneKey(d.key); if (d && d.e96 === 'sph3d') sph3d(); });
  window.E96TEST_btName = nm => { const b = (BT || []).find(q => q.name === nm); return b ? b.p : null; };
  window.E96TEST_bt = pk => { if (!BT || !BT.length) return null; let b = BT[0]; if (pk) b = BT.reduce((u, v) => Math.hypot(v.p[0] - pk[0], v.p[1] - pk[1]) < Math.hypot(u.p[0] - pk[0], u.p[1] - pk[1]) ? v : u); pv.centerOn(b.p); pv.redraw(); return pv.toScreen(b.p); };
  window.E96TEST_view = () => ({ ctr: pv.ctr, upp: pv.upp });
  window.E96TEST_marks = () => MARKS.filter(m => m.vein).length;
  window.E96TEST_star = () => MARKS.filter(m => !m.vein).map(m => ({ label: m.label, p: m.p }));
  window.E96TEST_chain = () => MARKS.filter(m => m.vg).map(m => [m.vg, m.vi, m.label, m.p]);
  window.E96TEST_setView = (c, u) => { pv.ctr = c.slice(); pv.upp = u; pv.redraw(); };
  window.E96TEST_webs = () => WEBL.map(w => ({ id: w.id, paths: w.paths.length, dots: w.dots.length }));
  window.E96TEST_gp = () => ({ path: GPATH, edges: (C.edges || []).filter(e => GPATH.some((L, i) => i && ((GPATH[i - 1] === e.a && L === e.b) || (GPATH[i - 1] === e.b && L === e.a)))).length });
  window.E96TEST_pern = () => ({ n: PERN.length, tuned: PERN.filter(m => m.tuned).map(m => ({ label: m.label, p: m.p, line: m.lines.find(l => /TUNING/.test(l)).slice(0, 70) })) });
  window.E96TEST_pickPuncture = i => { const m = markers.filter(q => q.kind === 'puncture')[i]; if (m) pick(m.p, m); return !!m; };
  window.E96TEST_compr = () => COMPR && COMPR.rays.length === 2 ? { apart: +Math.hypot(COMPR.rays[0].at(-1)[0] - COMPR.rays[1].at(-1)[0], COMPR.rays[0].at(-1)[1] - COMPR.rays[1].at(-1)[1]).toExponential(1), fromCenter: +Math.hypot(COMPR.rays[0].at(-1)[0] - COMPR.c[0], COMPR.rays[0].at(-1)[1] - COMPR.c[1]).toExponential(1) } : null;
  $('minb').onclick = () => { $('side').classList.toggle('min'); $('minb').textContent = $('side').classList.contains('min') ? '+' : '–'; };
  let picked = null; const MARKS = [];
  // bitransitive centers from periodic captures (REGISTRATION addendum 2026-11-10 (h)); key j
  let BT = null, BTON = false;
  const negA = a => { const m = String(a).split('/'); return `−${+m[1] - +m[0]}/${m[1]}`; };
  const btText = b => `bitransitive center (ω = a${b.slot}): periodic captures ` + b.src.map(s => `${s.f} ^ ${s.angle} = ${s.f} ^ ${negA(s.angle)} [x${s.i}, ${s.side}]`).join(';  ');   // f ^ theta (2026-11-12)
  // the three triangles of a bitransitive component (REGISTRATION addendum 2026-11-11 (j)): overlay image for the clicked center
  let TRI = null;
  function triangles(b) {
    const mapOf = p => { try { return PM.mapFrom(E.family, E.n, { p }); } catch (e) { return null; } }, R = BTRI.fill(mapOf, b.p, b.slot, { N: 281 }); if (R.fail) { TRI = null; return 'triangles: ' + R.fail; }
    const cvs = document.createElement('canvas'); cvs.width = cvs.height = R.N; const g = cvs.getContext('2d'), base = ((E.palette || GLSL.DEFPAL).concat(GLSL.DEFPAL))[(b.slot - 1) % 8], col = [base.map(v => Math.round(v + 0.45*(255 - v))), base, base.map(v => Math.round(0.55*v))];   // three shades of the component's own phase color (2026-11-11)
    // paint(hl): hl(argW in degrees [0, 360)) -> true for the highlighted part (addendum (v)); null = no highlight
    const paint = hl => { const im = g.createImageData(R.N, R.N);
      for (let iy = 0; iy < R.N; iy++) for (let ix = 0; ix < R.N; ix++) { const i = iy*R.N + ix, o = 4*((R.N - 1 - iy)*R.N + ix); if (R.st[i] !== 1) continue; const wx = R.W[2*i], wy = R.W[2*i + 1], m = Math.hypot(wx, wy), [k, t] = BTRI.tri(wx, wy);
        let c = col[k], a = 215; const d0 = Math.min(t, 1 - t), dh = Math.abs(t - 0.5), ph = m*m*m;
        if (d0*m < 0.006) { c = [255, 255, 255]; a = 255; }                              // internal rays of angle 0 (triangle sides)
        else if (dh*m < 0.004) { c = [20, 20, 20]; a = 220; }                            // internal rays of angle 1/2
        else if (Math.abs(ph - 0.5) < 0.012 || Math.abs(ph - 0.25) < 0.008 || Math.abs(ph - 0.75) < 0.012) { c = c.map(v => Math.round(0.8*v)); a = 235; }   // |Phi| = 1/4, 1/2, 3/4
        if (hl) { let ar = Math.atan2(wy, wx)*180/Math.PI; if (ar < 0) ar += 360; if (hl(ar)) { c = c.map(v => Math.min(255, Math.round(v*0.55 + 255*0.45))); a = 255; } else a = Math.round(a*0.3); }
        im.data[o] = c[0]; im.data[o + 1] = c[1]; im.data[o + 2] = c[2]; im.data[o + 3] = a; }
      g.putImageData(im, 0, 0); };
    paint(null); TRI = { cvs, x0: R.x0, y0: R.y0, size: (R.N - 1)*R.dx, b, kappa: R.kappa, dx: R.dx, mapOf, paint, ends: null }; IRAYS = [];
    return `triangles (W = Φ^(1/3)): light / medium / dark shade of the component's phase color, white lines = internal rays of angle 0, dark = angle 1/2, rings |Φ| = 1/4, 1/2, 3/4; ${R.count} grid points, sup |W| = ${R.sup.toFixed(3)}`;
  }
  // (d) boundary point of the selected bitransitive component from an internal angle and a triangle index (REGISTRATION addendum 2026-11-11 (k)); key a
  let IRAYS = [];
  function internalRay(text) {
    const out = $('btao');
    if (!TRI) { out.textContent = 'select a bitransitive center first (toggle j, click a diamond)'; return; }
    const m = String(text).trim().match(/^(\S+)(?:\s+([012]))?$/), ang = m ? PM.parseAngle(m[1] === '0' ? '0/1' : m[1] === '1' ? '1/1' : m[1]) : null; if (!ang) { out.textContent = 'enter: angle [triangle 0, 1 or 2], e.g. 1/4 2'; return; }
    const ks = m[2] !== undefined ? [+m[2]] : [0, 1, 2], b = TRI.b, lines = []; let first = null;
    for (const k of ks) { const r = BTRI.boundaryPoint(TRI.mapOf, b.p, b.slot, k, ang, { kappa: TRI.kappa, dx: TRI.dx });
      if (r.fail) { lines.push(`triangle ${k}: ${r.fail}`); continue; } r.text = m[1]; IRAYS.push(r); if (!first) first = r;
      lines.push(`triangle ${k}, angle ${m[1]}: ` + (r.exact ? `boundary point ${PM.fmt(r.point, 10)} (critical orbit lands on a repelling cycle after ${r.pp[0]} return${r.pp[0] > 1 ? 's' : ''}; |multiplier| ${r.mult.toFixed(3)}, residual ${r.res.toExponential(1)}, ${r.gap.toExponential(1)} from the ray's end)`
        : (1 - r.rho > 1e-3 ? `NO boundary point: the ray could not be continued beyond |W| = ${r.rho.toFixed(3)}; it stops at ` : `ray followed to 1 − |W| = ${(1 - r.rho).toExponential(1)}: `) + `${PM.fmt(r.end, 8)}; still moving (${r.drift === null ? '?' : r.drift.toExponential(1)} over the last decade)` + (r.pp && r.pp[0] === 0 ? '; periodic angle: exact landing point not solved' : ''))); }
    out.textContent = lines.join('\n'); pv.redraw();
    if (first) { picked = first.point; let x = null, y = null; if (torus) { const P = PM.torusXY(first.point); x = P.x; y = P.y; }
      parent.postMessage({ e96: 'param', model: id, p: first.point, x, y, label: `internal ray of the bitransitive component ω = a${b.slot} at ${PM.fmt(b.p, 5)}\n` + lines.join('\n') }, '*'); }
  }
  function drawIRays(g, W, H, offs) { for (const o of offs) for (const r of IRAYS) { g.beginPath(); r.pts.forEach((q, i) => { const s = pv.toScreen([q[1] + o[0], q[2] + o[1]]); if (i) g.lineTo(s[0], s[1]); else g.moveTo(s[0], s[1]); });
      const e = pv.toScreen([r.point[0] + o[0], r.point[1] + o[1]]); g.lineTo(e[0], e[1]); g.lineWidth = 3.5; g.strokeStyle = 'rgba(0,0,0,.8)'; g.stroke(); g.lineWidth = 1.6; g.strokeStyle = '#ffe14d'; g.stroke();
      g.beginPath(); g.arc(e[0], e[1], 5, 0, 2*Math.PI); g.fillStyle = r.exact ? '#ffe14d' : 'rgba(0,0,0,0)'; g.fill(); g.lineWidth = 2; g.strokeStyle = r.exact ? '#141414' : '#ffe14d'; g.stroke();
      g.font = '500 10px system-ui'; g.textBaseline = 'middle'; g.lineWidth = 2.5; g.strokeStyle = 'rgba(0,0,0,.85)'; const t = `△${r.k} ${r.text}`; g.strokeText(t, e[0] + 8, e[1]); g.fillStyle = '#ffe14d'; g.fillText(t, e[0] + 8, e[1]); } }
  window.E96TEST_iray = t => { internalRay(t); return IRAYS.map(r => ({ k: r.k, t: r.t, exact: r.exact, point: r.point, rho: r.rho, n: r.pts.length })); };
  $('bta').addEventListener('keydown', e => { if (e.key === 'Enter') { internalRay($('bta').value); e.preventDefault(); } else if (e.key === 'Escape') $('bta').blur(); e.stopPropagation(); });
  $('btac').onclick = () => { IRAYS = []; $('btao').textContent = ''; pv.redraw(); };
  $('bt').onchange = async e => { BTON = e.target.checked; if (!BTON) { TRI = null; IRAYS = []; }
    if (BTON && !BT) { const D = await fetch(`models/bitrans_n${E.n}.json`).then(r => r.ok ? r.json() : []).catch(() => []); { const cnt = {}; D.forEach(b => { const k = cnt[b.slot] = (cnt[b.slot] || 0) + 1; b.name = 'b' + String(b.slot).replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d]) + String(k).replace(/\d/g, d => '₀₁₂₃₄₅₆₇₈₉'[d]); }); }   /* b^j_k: j = slot (omega = a_j), k = running index within the slot, no meaning (2026-11-12) */ BT = D.filter(b => b.p);   // b_1 .. b_N: the index is the position in the table and means nothing yet (2026-11-12)
      $('btn').textContent = `${BT.length} shown` + (D.length > BT.length ? `, ${D.length - BT.length} at ∞ of this chart` : ''); }
    pv.redraw(); };
  function lattice(W, H) {           // visible lattice translates (torus)
    if (pv.tor3d) return [[0, 0]];    // 3D torus: toScreen reduces mod the lattice itself
    const a = pv.toPlane(0, H), b = pv.toPlane(W, 0), out = [];
    if (E.lat) { const L = E.lat, l0 = Math.floor(a[1]/L.W2[1]) - 1, l1 = Math.ceil(b[1]/L.W2[1]) + 1;           // general lattice (addendum (ae))
      for (let l = l0; l <= l1; l++) { const m0 = Math.floor((a[0] - l*L.W2[0])/L.W1) - 1, m1 = Math.ceil((b[0] - l*L.W2[0])/L.W1) + 1; if ((m1 - m0)*(l1 - l0) > 400) return [[0, 0]];
        for (let m = m0; m <= m1; m++) out.push([m*L.W1 + l*L.W2[0], l*L.W2[1]]); } return out; }
    const m0 = Math.floor(a[0]/T5.W1) - 1, m1 = Math.ceil(b[0]/T5.W1) + 1, l0 = Math.floor(a[1]/T5.W2) - 1, l1 = Math.ceil(b[1]/T5.W2) + 1;
    if ((m1 - m0)*(l1 - l0) > 400) return [[0, 0]];
    for (let m = m0; m <= m1; m++) for (let l = l0; l <= l1; l++) out.push([m*T5.W1, l*T5.W2]);
    return out;
  }
  const SPH = E.kind === 'plane';   // genus-0 chart pages: sphere rotation (log.md "Sphere rotation and g=0 fixes"); the puncture at inf is a marker at t = inf, visible once rotated
  const INF = [Infinity, Infinity], isInfP = q => !q || !isFinite(q[0]) || !isFinite(q[1]);
  const markers = C.centers.map(c => ({ ...c, kind: 'centre' })).concat(C.punctures.filter(p => p.p || SPH).map(p => ({ ...p, p: p.p || INF, inf: !p.p, kind: 'puncture' }))).concat((C.special || []).map(s => ({ ...s, kind: 'special' })));
  const SHAPE = { sq: '#ff9d2e', di: '#00e5ff', tri: '#c78bff', x: '#9e9e9e' };      // PrePer special points (addendum (z))
  function shapeMark(g, s, m) { const c = SHAPE[m.shape] || '#ccc', r = 5.5;
    if (m.shape === 'gr') { g.beginPath(); g.arc(s[0], s[1], r + 1.5, 0, 2*Math.PI); g.lineWidth = 4.5; g.strokeStyle = 'rgba(0,0,0,.8)'; g.stroke(); g.lineWidth = 2.5; g.strokeStyle = '#39e75f'; g.stroke();   // addendum (an): good reduction
      if (opt.ml) { g.font = '600 11.5px system-ui'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(m.label, s[0] + 10, s[1] + 1); g.fillStyle = '#7dffa0'; g.fillText(m.label, s[0] + 10, s[1] + 1); } return; }
    g.beginPath();
    if (m.shape === 'sq') g.rect(s[0] - r + 1, s[1] - r + 1, 2*r - 2, 2*r - 2); else if (m.shape === 'di') { g.moveTo(s[0], s[1] - r - 1); g.lineTo(s[0] + r + 1, s[1]); g.lineTo(s[0], s[1] + r + 1); g.lineTo(s[0] - r - 1, s[1]); g.closePath(); }
    else if (m.shape === 'tri') { g.moveTo(s[0], s[1] - r - 1); g.lineTo(s[0] + r + 1, s[1] + r); g.lineTo(s[0] - r - 1, s[1] + r); g.closePath(); } else g.arc(s[0], s[1], r - 1, 0, 2*Math.PI);
    g.fillStyle = c; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke();
    if (opt.ml && opt.sl) { g.font = '500 11px system-ui'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(m.label, s[0] + 8, s[1]); g.fillStyle = c; g.fillText(m.label, s[0] + 8, s[1]); } }
  function drawOverlay(g, W, H) {
    if (pv.tor3d) { drawOverlayTorus(g, W, H); return; }
    if (pv.cyl) { drawOverlayCyl(g, W, H); return; }
    const offs = torus ? lattice(W, H) : [[0, 0]];
    if (torus && opt.sm) {                    // seams: the fundamental rectangle's edges
      g.strokeStyle = 'rgba(255,255,255,.55)'; g.lineWidth = 1; g.setLineDash([5, 4]);
      if (E.lat) { const L = E.lat; for (const o of offs) { const c = [o, [o[0] + L.W1, o[1]], [o[0] + L.W1 + L.W2[0], o[1] + L.W2[1]], [o[0] + L.W2[0], o[1] + L.W2[1]]].map(q => pv.toScreen(q));
          g.beginPath(); g.moveTo(...c[0]); c.slice(1).forEach(q => g.lineTo(...q)); g.closePath(); g.stroke(); } } else
      for (const o of offs) { const p = pv.toScreen(o), q = pv.toScreen([o[0] + T5.W1, o[1] + T5.W2]);
        g.strokeRect(p[0], q[1], q[0] - p[0], p[1] - q[1]); }
      g.setLineDash([]);
    }
    if (E.real && opt.rc) {                   // real circles: where the normal form has real coefficients (log.md)
      const lines = [];
      if (torus && E.lat) { const a = pv.toPlane(0, H), b = pv.toPlane(0, 0), h1 = E.lat.W2[1]; for (let k = Math.floor(a[1]/h1) - 1; k <= Math.ceil(b[1]/h1) + 1; k++) lines.push(k*h1); }   // one real circle: Im u in h Z
      else if (torus) { const a = pv.toPlane(0, H), b = pv.toPlane(0, 0), h2 = T5.W2/2;
        for (let k = Math.floor(a[1]/h2) - 1; k <= Math.ceil(b[1]/h2) + 1; k++) lines.push(k*h2); }
      else if (pv.rot) {                      // rotated sphere: the image of the real line is a circle; sampled densely in the angle of t = tan(θ/2)
        g.beginPath(); let prev = null; for (let k = 0; k <= 720; k++) { const th = -Math.PI + 2*Math.PI*k/720, s = pv.toScreen(k === 0 || k === 720 ? INF : [Math.tan(th/2), 0]);
          if (!isFinite(s[0]) || (prev && Math.hypot(s[0] - prev[0], s[1] - prev[1]) > W + H)) { prev = null; continue; } if (prev) g.lineTo(s[0], s[1]); else g.moveTo(s[0], s[1]); prev = s; }
        g.strokeStyle = 'rgba(0,0,0,.75)'; g.lineWidth = 4.5; g.stroke(); g.strokeStyle = '#00e5ff'; g.lineWidth = 2.2; g.stroke(); }
      else lines.push(0);
      for (const im of lines) { const y = pv.toScreen([0, im])[1]; if (y < -5 || y > H + 5) continue;
        const comp = torus && !E.lat ? ((Math.round(im/(T5.W2/2)) % 2) + 2) % 2 : 0;           // torus: Im u = 0 and Im u = W2/2 are the two real circles
        g.beginPath(); g.moveTo(0, y); g.lineTo(W, y); g.strokeStyle = 'rgba(0,0,0,.75)'; g.lineWidth = 4.5; g.stroke();
        g.strokeStyle = ['#00e5ff', '#ffdb1a'][comp]; g.lineWidth = 2.2; g.stroke(); }
    }
    if (torus && opt.gn && C.edges && thru()) { for (const e of C.edges) for (const i of witness(e.a, e.b)) { const bp = BTP[i] && BTP[i].p, cq = cpos(e.b); if (bp && cq) seg3(g, e.P, bp, cq, '#ffffff', 2, offs); } }
    else if (torus && opt.gn && C.edges) {
      for (const o of offs) for (const e of C.edges) {
        const P = [e.P[0] + o[0], e.P[1] + o[1]], Q = [e.Q[0] + o[0], e.Q[1] + o[1]], a = pv.toScreen(P), b = pv.toScreen(Q);
        if (Math.max(a[0], b[0]) < 0 || Math.min(a[0], b[0]) > W || Math.max(a[1], b[1]) < 0 || Math.min(a[1], b[1]) > H) continue;
        g.beginPath(); g.moveTo(...a); g.lineTo(...b); g.strokeStyle = 'rgba(0,0,0,.7)'; g.lineWidth = 4; g.stroke();
        g.strokeStyle = '#ffffff'; g.lineWidth = 2; g.stroke();
      }
    }
    if ($('gl').checked && GL && thru()) {       // G^larger_n through the bitransitives: a star from every bitransitive b to the names of its captures
      for (let i = 0; i < VIA.names.length; i++) { const bp = BTP[i] && BTP[i].p; if (!bp) continue;
        for (const L of VIA.names[i]) { const cp = cpos(L); if (!cp) continue; const c = near(cp, bp);
          for (const o of torus ? offs : [[0, 0]]) { const a = pv.toScreen([bp[0] + o[0], bp[1] + o[1]]), b = pv.toScreen([c[0] + o[0], c[1] + o[1]]);
            if (Math.max(a[0], b[0]) < 0 || Math.min(a[0], b[0]) > W || Math.max(a[1], b[1]) < 0 || Math.min(a[1], b[1]) > H) continue;
            g.beginPath(); g.moveTo(...a); g.lineTo(...b); g.strokeStyle = 'rgba(0,0,0,.55)'; g.lineWidth = 3; g.stroke(); g.strokeStyle = '#ff9d2e'; g.lineWidth = 1.3; g.stroke(); } } } }
    else if ($('gl').checked && GL && GL.edges) {   // G^larger_n (orange): straight segments between center markers; torus: nearest lattice translate
      for (const o of torus ? offs : [[0, 0]]) for (const e of GL.edges) { const A = GLP[e.a], B0 = GLP[e.b]; if (!A || !B0) continue; let B = B0;
        if (torus) B = [B0[0] - T5.W1*Math.round((B0[0] - A[0])/T5.W1), B0[1] - T5.W2*Math.round((B0[1] - A[1])/T5.W2)];
        const a = pv.toScreen([A[0] + o[0], A[1] + o[1]]), b = pv.toScreen([B[0] + o[0], B[1] + o[1]]);
        if (Math.max(a[0], b[0]) < 0 || Math.min(a[0], b[0]) > W || Math.max(a[1], b[1]) < 0 || Math.min(a[1], b[1]) > H) continue;
        g.beginPath(); g.moveTo(...a); g.lineTo(...b); g.strokeStyle = 'rgba(0,0,0,.55)'; g.lineWidth = 3; g.stroke(); g.strokeStyle = '#ff9d2e'; g.lineWidth = 1.3; g.stroke(); } }
    if (GPATH.length > 1 && thru()) {             // path through the witnesses (first witness of each step)
      for (let i = 1; i < GPATH.length; i++) { const A = cpos(GPATH[i - 1]), Cq = cpos(GPATH[i]), w = witness(GPATH[i - 1], GPATH[i]), bp = w.length && BTP[w[0]] && BTP[w[0]].p; if (A && Cq && bp) seg3(g, A, bp, Cq, '#8dff3a', 3.5, torus ? offs : [[0, 0]]); } }
    else if (GPATH.length > 1) {                      // path pairs that are not G_n census edges (G^larger_n paths): straight segments between the centers (lime)
      const have = new Set((torus && C.edges ? C.edges : []).map(e => e.a + '|' + e.b)), pos = L => { const c = C.centers.find(q => String(q.label) === String(L)); return c && c.p; };
      for (let i = 1; i < GPATH.length; i++) { if (have.has(GPATH[i - 1] + '|' + GPATH[i]) || have.has(GPATH[i] + '|' + GPATH[i - 1])) continue; const A = pos(GPATH[i - 1]), B0 = pos(GPATH[i]); if (!A || !B0) continue;
        const B = torus ? [B0[0] - T5.W1*Math.round((B0[0] - A[0])/T5.W1), B0[1] - T5.W2*Math.round((B0[1] - A[1])/T5.W2)] : B0;
        for (const o of torus ? offs : [[0, 0]]) { const a = pv.toScreen([A[0] + o[0], A[1] + o[1]]), b = pv.toScreen([B[0] + o[0], B[1] + o[1]]);
          g.beginPath(); g.moveTo(...a); g.lineTo(...b); g.strokeStyle = 'rgba(0,0,0,.8)'; g.lineWidth = 6.5; g.stroke(); g.strokeStyle = '#8dff3a'; g.lineWidth = 3.5; g.stroke(); } } }
    if (torus && GPATH.length > 1 && C.edges && !thru()) {   // shortest G_n path chosen in a center's card (lime)
      const want = new Set(); for (let i = 1; i < GPATH.length; i++) { want.add(GPATH[i - 1] + '|' + GPATH[i]); want.add(GPATH[i] + '|' + GPATH[i - 1]); }
      for (const o of offs) for (const e of C.edges) { if (!want.has(e.a + '|' + e.b)) continue; const a = pv.toScreen([e.P[0] + o[0], e.P[1] + o[1]]), b = pv.toScreen([e.Q[0] + o[0], e.Q[1] + o[1]]);
        if (Math.max(a[0], b[0]) < 0 || Math.min(a[0], b[0]) > W || Math.max(a[1], b[1]) < 0 || Math.min(a[1], b[1]) > H) continue;
        g.beginPath(); g.moveTo(...a); g.lineTo(...b); g.strokeStyle = 'rgba(0,0,0,.8)'; g.lineWidth = 6.5; g.stroke(); g.strokeStyle = '#8dff3a'; g.lineWidth = 3.5; g.stroke(); } }
    if (torus && opt.vi && C.edges) {          // violet: lo -> hi with v2(hi) > v2(lo) and v2(hi) maximal among lo's neighbors (ties kept)
      const v2 = k => { k = +k; let r = 0; while (k > 0 && k % 2 === 0) { k /= 2; r++; } return r; }, MV = {};
      for (const e of C.edges) { MV[e.a] = Math.max(MV[e.a] ?? -1, v2(e.b)); MV[e.b] = Math.max(MV[e.b] ?? -1, v2(e.a)); }
      for (const o of offs) for (const e of C.edges) {
        const d = v2(e.b) - v2(e.a); if (!d) continue;
        const lo = d > 0 ? e.a : e.b, hi = d > 0 ? e.b : e.a; if (v2(hi) < MV[lo]) continue;
        let P = [e.P[0] + o[0], e.P[1] + o[1]], Q = [e.Q[0] + o[0], e.Q[1] + o[1]]; if (d < 0) [P, Q] = [Q, P];
        const a = pv.toScreen(P), b = pv.toScreen(Q);
        if (Math.max(a[0], b[0]) < 0 || Math.min(a[0], b[0]) > W || Math.max(a[1], b[1]) < 0 || Math.min(a[1], b[1]) > H) continue;
        const L = Math.hypot(b[0] - a[0], b[1] - a[1]); if (L < 1) continue;
        const ux = (b[0] - a[0])/L, uy = (b[1] - a[1])/L, tip = [b[0] - 7*ux, b[1] - 7*uy];
        g.beginPath(); g.moveTo(...a); g.lineTo(...tip); g.strokeStyle = 'rgba(0,0,0,.7)'; g.lineWidth = 5; g.stroke();
        g.strokeStyle = '#b388ff'; g.lineWidth = 2.6; g.stroke();
        g.beginPath(); g.moveTo(...tip); g.lineTo(tip[0] - 11*ux + 5*uy, tip[1] - 11*uy - 5*ux); g.lineTo(tip[0] - 11*ux - 5*uy, tip[1] - 11*uy + 5*ux); g.closePath();
        g.fillStyle = '#b388ff'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke();
      }
    }
    if (opt.mk) {
      g.font = '600 12px system-ui'; g.textBaseline = 'middle';
      for (const o of offs) for (const m of markers) {
        const s = pv.toScreen([m.p[0] + o[0], m.p[1] + o[1]]); if (s[0] < -10 || s[1] < -10 || s[0] > W + 10 || s[1] > H + 10) continue;
        if (E.mg && m.kind !== 'puncture' && !opt.om) continue;   // Merge pages (owner 2026-12-12): punctures always, other markers opt-in
        if (m.kind === 'special') { shapeMark(g, s, m); continue; }
        g.beginPath(); g.arc(s[0], s[1], 5, 0, 2*Math.PI); g.fillStyle = m.kind === 'centre' ? (E.n >= 5 && m.label === String(2**(E.n - 1)) ? '#b388ff' : '#fff') : '#e8173a'; g.fill();
        g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke();
        if (opt.ml && m.kind !== 'puncture') { g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(m.label, s[0] + 8, s[1]);   // punctures: no number in the picture (2026-11-12); the card has the data
          g.fillStyle = m.kind === 'centre' ? '#fff' : '#ffd0d8'; g.fillText(m.label, s[0] + 8, s[1]); }
      }
    }
    if (BTON && TRI && pv.rot) { const a = pv.toScreen([TRI.x0, TRI.y0 + TRI.size]), b = pv.toScreen([TRI.x0 + TRI.size, TRI.y0 + TRI.size]), c = pv.toScreen([TRI.x0, TRI.y0]), N = TRI.cvs.width;   // rotated: affine image of the (small) square
      if ([a, b, c].every(q => isFinite(q[0]))) { g.save(); g.transform((b[0] - a[0])/N, (b[1] - a[1])/N, (c[0] - a[0])/N, (c[1] - a[1])/N, a[0], a[1]); g.imageSmoothingEnabled = true; g.drawImage(TRI.cvs, 0, 0); g.restore(); } }
    else if (BTON && TRI) { for (const o of offs) { const a = pv.toScreen([TRI.x0 + o[0], TRI.y0 + TRI.size + o[1]]), q = pv.toScreen([TRI.x0 + TRI.size + o[0], TRI.y0 + o[1]]); if (q[0] < 0 || a[0] > W || q[1] < 0 || a[1] > H) continue; g.imageSmoothingEnabled = true; g.drawImage(TRI.cvs, a[0], a[1], q[0] - a[0], q[1] - a[1]); } }
    if (BTON && BT) { for (const o of offs) for (const b of BT) { const s = pv.toScreen([b.p[0] + o[0], b.p[1] + o[1]]); if (s[0] < -10 || s[1] < -10 || s[0] > W + 10 || s[1] > H + 10) continue;
        g.beginPath(); g.moveTo(s[0], s[1] - 5); g.lineTo(s[0] + 5, s[1]); g.lineTo(s[0], s[1] + 5); g.lineTo(s[0] - 5, s[1]); g.closePath(); g.fillStyle = '#00e5ff'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke();
        if (opt.ml) { const t = b.name; g.font = '500 10px system-ui'; g.textBaseline = 'middle'; g.lineWidth = 2.5; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(t, s[0] + 7, s[1]); g.fillStyle = '#9ff3ff'; g.fillText(t, s[0] + 7, s[1]); } } }
    if (BTON && IRAYS.length) drawIRays(g, W, H, offs);
    if (COMPR) { const Q = 2**COMPR.n - 1; COMPR.rays.forEach((r, i) => { g.beginPath(); r.forEach((q, j) => { const s = pv.toScreen(q); j ? g.lineTo(...s) : g.moveTo(...s); }); g.strokeStyle = 'rgba(0,0,0,.7)'; g.lineWidth = 3.5; g.stroke(); g.strokeStyle = '#6ff'; g.lineWidth = 1.6; g.stroke();
        const e = pv.toScreen(r[Math.min(r.length - 1, Math.floor(r.length*0.35))]), t = `${COMPR.ks[i]}/${Q}`; g.font = '600 11px system-ui'; g.textBaseline = 'middle'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(t, e[0] + 6, e[1]); g.fillStyle = '#9ff'; g.fillText(t, e[0] + 6, e[1]); });
      const s0 = pv.toScreen(COMPR.c); g.beginPath(); g.arc(s0[0], s0[1], 4.5, 0, 2*Math.PI); g.fillStyle = '#6ff'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke(); }
    for (const w of WEBL) for (const o of offs) {
      for (const pa of w.paths) { g.beginPath(); let prev = null; for (const q0 of pa.pts) { let q = q0;
          if (torus && prev) { const m = Math.round((prev[0] - q0[0])/T5.W1), l = Math.round((prev[1] - q0[1])/T5.W2); q = [q0[0] + m*T5.W1, q0[1] + l*T5.W2]; }      // nearest lattice translate: the chain is continuous on the torus
          const s = pv.toScreen([q[0] + o[0], q[1] + o[1]]); if (prev) g.lineTo(s[0], s[1]); else g.moveTo(s[0], s[1]); prev = q; }
        g.setLineDash(pa.dash || []); g.strokeStyle = 'rgba(0,0,0,.75)'; g.lineWidth = (pa.width || 2) + 2; g.stroke(); g.strokeStyle = pa.color; g.lineWidth = pa.width || 2; g.stroke(); g.setLineDash([]); }
      for (const d of w.dots) { const s = pv.toScreen([d.p[0] + o[0], d.p[1] + o[1]]); if (s[0] < -6 || s[1] < -6 || s[0] > W + 6 || s[1] > H + 6) continue;
        g.beginPath(); g.arc(s[0], s[1], d.r || 3, 0, 2*Math.PI); if (d.hollow) { g.fillStyle = 'rgba(0,0,0,.55)'; g.fill(); g.strokeStyle = d.color; g.lineWidth = 1.6; g.stroke(); } else { g.fillStyle = d.color; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 0.8; g.stroke(); } } }
    if (RAYS.length) drawRays(g, W, H);
    if (LR.length) drawLR(g);
    if (E.rays) drawPerN(g, W, H);
    if (E.rays && MISV.length) { g.font = '500 10px system-ui'; g.textBaseline = 'middle'; const lab = opt.ml && MISV.length <= 300;
      for (const m of MISV) { const s = pv.toScreen(m.p); if (s[0] < -6 || s[1] < -6 || s[0] > W + 6 || s[1] > H + 6) continue;
        g.beginPath(); g.arc(s[0], s[1], 3.2, 0, 2*Math.PI); g.fillStyle = '#ff9d2e'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke();
        if (lab) { g.lineWidth = 2.5; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(m.label, s[0] + 6, s[1]); g.fillStyle = '#ffd39e'; g.fillText(m.label, s[0] + 6, s[1]); } } }
    if ($('mvl') && $('mvl').checked) {                    // vein chains (2026-11-18): f ⊔ g_i -> f ⊔ g_(i+1) in arc order, last -> f ⊔ g; torus: nearest lattice translate
      const G = {}; for (const m of MARKS) if (m.vg) (G[m.vg] = G[m.vg] || []).push(m);
      for (const k in G) { const L = G[k].sort((a, b) => a.vi - b.vi), pts = []; for (const m of L) { let q = m.p.slice(); if (torus && pts.length) { const pr = pts[pts.length - 1]; q[0] -= T5.W1*Math.round((q[0] - pr[0])/T5.W1); q[1] -= T5.W2*Math.round((q[1] - pr[1])/T5.W2); } pts.push(q); }
        for (const o of torus ? lattice(W, H) : [[0, 0]]) { g.beginPath(); pts.forEach((q, i) => { const s = pv.toScreen([q[0] + o[0], q[1] + o[1]]); if (i) g.lineTo(s[0], s[1]); else g.moveTo(s[0], s[1]); });
          g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.7)'; g.stroke(); g.lineWidth = 1.4; g.strokeStyle = '#ffe600'; g.stroke(); } } }
    const VL = [];                                        // vein labels already drawn (skip overlapping ones)
    for (const mk of MARKS) for (const o of torus ? lattice(W, H) : [[0, 0]]) {        // matings (yellow)
      const s = pv.toScreen([mk.p[0] + o[0], mk.p[1] + o[1]]); if (s[0] < -10 || s[1] < -10 || s[0] > W + 10 || s[1] > H + 10) continue;
      if (mk.vein) { g.beginPath(); g.arc(s[0], s[1], 3.2, 0, 2*Math.PI); g.fillStyle = '#ffe600'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke();
        if (opt.ml && $('mvlab').checked && !VL.some(q => Math.abs(q[0] - s[0]) < 46 && Math.abs(q[1] - s[1]) < 11)) { VL.push(s); g.font = '500 10px system-ui'; g.textBaseline = 'middle'; g.lineWidth = 2.5; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(mk.label, s[0] + 6, s[1]); g.fillStyle = '#ffe600'; g.fillText(mk.label, s[0] + 6, s[1]); }
        continue; }
      g.beginPath(); for (let k = 0; k < 10; k++) { const r = k % 2 ? 3 : 7, t = -Math.PI/2 + k*Math.PI/5; g.lineTo(s[0] + r*Math.cos(t), s[1] + r*Math.sin(t)); } g.closePath();
      g.fillStyle = '#ffe600'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke();
      if (opt.ml) { g.font = '600 12px system-ui'; g.textBaseline = 'middle'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(mk.label, s[0] + 9, s[1]); g.fillStyle = '#ffe600'; g.fillText(mk.label, s[0] + 9, s[1]); }
    }
    if (HL && HL.cells.length) { const st = HL.step; g.fillStyle = 'rgba(255,255,255,.28)';                 // addendum (ah): the highlighted component
      for (const o of offs) for (const c of HL.cells) { const s = pv.toScreen([c[0] + o[0], c[1] + o[1]]); g.fillRect(s[0] - st/2, s[1] - st/2, st, st); }
      g.strokeStyle = '#fff'; g.lineWidth = 1.5; for (const o of offs) for (const e of HL.edge) { const s = pv.toScreen([e[0] + o[0], e[1] + o[1]]); g.strokeRect(s[0] - st/2, s[1] - st/2, st, st); } }
    if (picked) { const s = pv.toScreen(picked); g.strokeStyle = '#fff'; g.lineWidth = 2;
      g.beginPath(); g.moveTo(s[0] - 9, s[1]); g.lineTo(s[0] + 9, s[1]); g.moveTo(s[0], s[1] - 9); g.lineTo(s[0], s[1] + 9); g.stroke(); }
  }
  // ---- 3D torus overlay (log.md "3D torus view"): point marks on the visible side; seams and real circles as visible arcs; no straight-segment overlays
  let DRAWN = [];
  function torCurve(g, f, N, col, w, dash) {             // f(k/N) -> u; consecutive visible points joined when closer than 40 px
    g.beginPath(); let prev = null; for (let k = 0; k <= N; k++) { const s = pv.toScreen(f(k/N)); if (!isFinite(s[0]) || (prev && Math.hypot(s[0] - prev[0], s[1] - prev[1]) > 40)) { prev = isFinite(s[0]) ? s : null; if (prev) g.moveTo(s[0], s[1]); continue; }
      if (prev) g.lineTo(s[0], s[1]); else g.moveTo(s[0], s[1]); prev = s; }
    g.setLineDash(dash || []); if (w > 2) { g.strokeStyle = 'rgba(0,0,0,.75)'; g.lineWidth = w + 2.3; g.stroke(); } g.strokeStyle = col; g.lineWidth = w; g.stroke(); g.setLineDash([]); }
  function drawOverlayTorus(g, W, H) {
    const T = pv.tor, at = (a, b) => [a*T.W1[0] + b*T.W2[0], a*T.W1[1] + b*T.W2[1]], fin = s => isFinite(s[0]) && isFinite(s[1]); DRAWN = [];
    if (opt.sm) { torCurve(g, t => at(0, t), 720, 'rgba(255,255,255,.7)', 1.2, [5, 4]); torCurve(g, t => at(t, 0), 720, 'rgba(255,255,255,.7)', 1.2, [5, 4]); }   // the generating circles a = 0, b = 0
    if (E.real && opt.rc) { if (E.lat) torCurve(g, t => at(t, 0), 720, '#00e5ff', 2.2);
      else { torCurve(g, t => [t*T5.W1, 0], 720, '#00e5ff', 2.2); torCurve(g, t => [t*T5.W1, T5.W2/2], 720, '#ffdb1a', 2.2); } }
    if (opt.mk) { g.font = '600 12px system-ui'; g.textBaseline = 'middle';
      for (const m of markers) { if (E.mg && m.kind !== 'puncture' && !opt.om) continue; if (isInfP(m.p)) continue; const s = pv.toScreen(m.p); if (!fin(s)) continue;
        DRAWN.push({ label: m.label, kind: m.kind, p: m.p, s });
        if (m.kind === 'special') { shapeMark(g, s, m); continue; }
        g.beginPath(); g.arc(s[0], s[1], 5, 0, 2*Math.PI); g.fillStyle = m.kind === 'centre' ? (E.n >= 5 && m.label === String(2**(E.n - 1)) ? '#b388ff' : '#fff') : '#e8173a'; g.fill();
        g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke();
        if (opt.ml && m.kind !== 'puncture') { g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(m.label, s[0] + 8, s[1]); g.fillStyle = m.kind === 'centre' ? '#fff' : '#ffd0d8'; g.fillText(m.label, s[0] + 8, s[1]); } } }
    if (BTON && BT) for (const b of BT) { const s = pv.toScreen(b.p); if (!fin(s)) continue;
      g.beginPath(); g.moveTo(s[0], s[1] - 5); g.lineTo(s[0] + 5, s[1]); g.lineTo(s[0], s[1] + 5); g.lineTo(s[0] - 5, s[1]); g.closePath(); g.fillStyle = '#00e5ff'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke();
      if (opt.ml) { g.font = '500 10px system-ui'; g.textBaseline = 'middle'; g.lineWidth = 2.5; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(b.name, s[0] + 7, s[1]); g.fillStyle = '#9ff3ff'; g.fillText(b.name, s[0] + 7, s[1]); } }
    for (const mk of MARKS) { const s = pv.toScreen(mk.p); if (!fin(s)) continue;
      if (mk.vein) { g.beginPath(); g.arc(s[0], s[1], 3.2, 0, 2*Math.PI); g.fillStyle = '#ffe600'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke(); continue; }
      g.beginPath(); for (let k = 0; k < 10; k++) { const r = k % 2 ? 3 : 7, t = -Math.PI/2 + k*Math.PI/5; g.lineTo(s[0] + r*Math.cos(t), s[1] + r*Math.sin(t)); } g.closePath();
      g.fillStyle = '#ffe600'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke();
      if (opt.ml) { g.font = '600 12px system-ui'; g.textBaseline = 'middle'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(mk.label, s[0] + 9, s[1]); g.fillStyle = '#ffe600'; g.fillText(mk.label, s[0] + 9, s[1]); } }
    if (picked) { const s = pv.toScreen(picked); if (fin(s)) { g.strokeStyle = '#fff'; g.lineWidth = 2; g.beginPath(); g.moveTo(s[0] - 9, s[1]); g.lineTo(s[0] + 9, s[1]); g.moveTo(s[0], s[1] - 9); g.lineTo(s[0], s[1] + 9); g.stroke(); } }
  }
  // cylinder views (log.md "Conformal infinite-cylinder view"): markers at their z (flat: every visible 2πi-translate); punctures are the two ends, not drawn
  function drawOverlayCyl(g, W, H) {
    DRAWN = []; const fin = s => s && isFinite(s[0]) && isFinite(s[1]), scr = q => pv.cyl === 1 ? pv.cylScreens(q) : (s => fin(s) ? [s] : [])(pv.toScreen(q));
    const lab = (t, x, y, al) => { g.font = '600 12px system-ui'; g.textBaseline = 'middle'; const tw = g.measureText(t).width; x = al === 'left' ? Math.max(6, Math.min(x, W - tw - 6)) : Math.min(W - 6, Math.max(x, tw + 6)); y = Math.max(10, Math.min(H - 10, y)); g.textAlign = al; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(t, x, y); g.fillStyle = '#ffd0d8'; g.fillText(t, x, y); g.textAlign = 'left'; };
    const PN = E.param || 't';
    if (pv.cyl === 1) { const u = pv.cylUppNow(), cz = pv.cz; g.strokeStyle = 'rgba(255,255,255,.35)'; g.lineWidth = 1; g.setLineDash([5, 4]);   // the seam Im z = ±π (+2πk)
      for (let k = Math.floor((cz[1] - H*u - Math.PI)/(2*Math.PI)); k <= Math.ceil((cz[1] + H*u - Math.PI)/(2*Math.PI)); k++) { const y = H/2 - (Math.PI + 2*Math.PI*k - cz[1])/u; if (y < 0 || y > H) continue; g.beginPath(); g.moveTo(0, y); g.lineTo(W, y); g.stroke(); }
      g.setLineDash([]); lab(`← to puncture p₁ (${PN} = ${CYLP.s1})`, 8, H - 14, 'left'); lab(`to puncture p₂ (${PN} = ${CYLP.s2}) →`, W - 8, H - 14, 'right'); }
    else { const M = pv.cylMc, S0 = pv.cylScale(), L = pv.cylL;
      for (const [sg, nm, val] of [[-1, 'p₁', CYLP.s1], [1, 'p₂', CYLP.s2]]) { const x = W/2 + S0*sg*L*M[0][0], y = H/2 - S0*sg*L*M[1][0], dx = sg*M[0][0], dy = -sg*M[1][0], dl = Math.hypot(dx, dy) || 1;
        const lx = x + 16*dx/dl, ly = y + 16*dy/dl; if (dx >= 0) lab(`→ puncture ${nm} (${PN} = ${val})`, lx, ly, 'left'); else lab(`puncture ${nm} (${PN} = ${val}) ←`, lx, ly, 'right'); } }
    if (opt.mk) { g.font = '600 12px system-ui'; g.textBaseline = 'middle';
      for (const m of markers) { if (m.kind === 'puncture') continue; if (E.mg && !opt.om) continue; if (isInfP(m.p) && !(CYLP && CYLP.p2)) continue;
        for (const s of scr(isInfP(m.p) ? null : m.p)) { DRAWN.push({ label: m.label, kind: m.kind, p: isInfP(m.p) ? null : m.p, s });
          if (m.kind === 'special') { shapeMark(g, s, m); continue; }
          g.beginPath(); g.arc(s[0], s[1], 5, 0, 2*Math.PI); g.fillStyle = E.n >= 5 && m.label === String(2**(E.n - 1)) ? '#b388ff' : '#fff'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke();
          if (opt.ml) { g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(m.label, s[0] + 8, s[1]); g.fillStyle = '#fff'; g.fillText(m.label, s[0] + 8, s[1]); } } } }
    if (BTON && BT) for (const b of BT) for (const s of scr(b.p)) {
      g.beginPath(); g.moveTo(s[0], s[1] - 5); g.lineTo(s[0] + 5, s[1]); g.lineTo(s[0], s[1] + 5); g.lineTo(s[0] - 5, s[1]); g.closePath(); g.fillStyle = '#00e5ff'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke();
      if (opt.ml) { g.font = '500 10px system-ui'; g.textBaseline = 'middle'; g.lineWidth = 2.5; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(b.name, s[0] + 7, s[1]); g.fillStyle = '#9ff3ff'; g.fillText(b.name, s[0] + 7, s[1]); } }
    for (const mk of MARKS) for (const s of scr(mk.p)) {
      if (mk.vein) { g.beginPath(); g.arc(s[0], s[1], 3.2, 0, 2*Math.PI); g.fillStyle = '#ffe600'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke(); continue; }
      g.beginPath(); for (let k = 0; k < 10; k++) { const r = k % 2 ? 3 : 7, t = -Math.PI/2 + k*Math.PI/5; g.lineTo(s[0] + r*Math.cos(t), s[1] + r*Math.sin(t)); } g.closePath();
      g.fillStyle = '#ffe600'; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke();
      if (opt.ml) { g.font = '600 12px system-ui'; g.textBaseline = 'middle'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(mk.label, s[0] + 9, s[1]); g.fillStyle = '#ffe600'; g.fillText(mk.label, s[0] + 9, s[1]); } }
    if (picked) for (const s of scr(isInfP(picked) ? null : picked)) { g.strokeStyle = '#fff'; g.lineWidth = 2; g.beginPath(); g.moveTo(s[0] - 9, s[1]); g.lineTo(s[0] + 9, s[1]); g.moveTo(s[0], s[1] - 9); g.lineTo(s[0], s[1] + 9); g.stroke(); }
  }
  // ---- Per_1: the centers of period n (poly_info_n{n}.json from poly_info_n.py; n = 1 is c = 0)
  // Misiurewicz (k, n) (REGISTRATION addendum (ad)): data/misiurewicz_kn.json
  let MIS = null, MISV = [];
  async function setMis() { const k = +$('misk').value, n = +$('misn').value; if (!k) { MISV = []; $('miscnt').textContent = ''; pv.redraw(); return; }
    if (!MIS) MIS = await fetch('models/misiurewicz_kn.json').then(r => r.ok ? r.json() : []).catch(() => []);
    MISV = MIS.filter(q => (k < 0 || q.k === k) && (n < 0 || q.n === n)).map(q => ({ kind: 'mis', k: q.k, n: q.n, p: q.c, label: q.angles.length ? q.angles[0] : `c=${PM.fmt(q.c, 4)}`,
      title: `Misiurewicz ${q.angles.length ? q.angles[0] : ''} (k, n) = (${q.k}, ${q.n}): z^2 + c, c = ${q.cs[0]} ${q.cs[1].startsWith('-') ? '-' : '+'} ${q.cs[1].replace('-', '')}i`,
      lines: [`0 has preperiod ${q.k} and period ${q.n} under z^2 + c`, `external angles: ${q.angles.length ? q.angles.join(', ') : 'not in the table (ray period too long)'}`] }));
    $('miscnt').textContent = `${MISV.length} shown`; pv.redraw(); }
  let PERN = [], PERNn = 0;
  async function setPerN(n) {
    PERNn = n; PERN = [];
    if (n === 1) PERN = [{ p: [0, 0], ks: [0, 0], label: '0', n: 1, title: 'center of period 1: c = 0', lines: ['z^2, angle 0'] }];
    else if (n >= 2) { const D = await fetch(`poly/poly_info_n${n}.json`).then(r => r.ok ? r.json() : null).catch(() => null); if (!D) return; const Q = 2**n - 1;
      PERN = D.map(P => ({ p: [Number(P.c_str[0]), Number(P.c_str[1])], ks: P.ks, label: String(P.label), n, kind: 'centre',
        title: `center ${P.label} of period ${n} (angles ${P.ks[0]}/${Q}, ${P.ks[1]}/${Q})`,
        lines: [`z^2 + c,  c = ${P.c_str[0]} ${P.c_str[1].startsWith('-') ? '-' : '+'} ${P.c_str[1].replace('-', '')}i`, `angles ${P.ks[0]}/${Q}, ${P.ks[1]}/${Q}`,
                `kneading ${P.kneading}`, `internal address ${P.address.join(' -> ')}`].concat((P.tuning || []).map(t => { const Qd = 2**t.d - 1, Qm = 2**t.inner_period - 1;
                  return `TUNING: (${t.base_ks[0]}/${Qd}, ${t.base_ks[1]}/${Qd})${t.base_name ? ' ' + t.base_name : ''} ⊥ (${t.inner_ks[0]}/${Qm}, ${t.inner_ks[1]}/${Qm})${t.inner_name ? ' ' + t.inner_name : ''}: in the small Mandelbrot copy of the period-${t.d} center ${t.base}`; })),
        tuned: (P.tuning || []).length > 0 })); }
    pv.redraw();
  }
  let COMPR = null;
  let GPATH = [], GL = null, GLP = [], VIA = null, BTP = null;
  // edges through their shared bitransitive (2026-11-19): via{n}.json = names of every bitransitive + G_n pair -> witnesses; positions from models/bitrans_n{n}.json
  const loadVia = async () => { if (!VIA) VIA = await fetch(`models/Gn/via${E.n}.json`).then(r => r.ok ? r.json() : null).catch(() => null); if (!BTP) BTP = await fetch(`models/bitrans_n${E.n}.json`).then(r => r.ok ? r.json() : []).catch(() => []); };
  const cpos = L => { const c = C.centers.find(q => +q.label === +L); return c ? c.p : null; };
  const near = (q, ref) => torus ? [q[0] - T5.W1*Math.round((q[0] - ref[0])/T5.W1), q[1] - T5.W2*Math.round((q[1] - ref[1])/T5.W2)] : q;
  const witness = (a, b) => { if (!VIA) return []; const k = `${Math.min(a, b)}|${Math.max(a, b)}`; if (VIA.gn[k] && VIA.gn[k].length) return VIA.gn[k]; return VIA.names.map((nm, i) => nm.includes(+a) && nm.includes(+b) ? i : -1).filter(i => i >= 0); };
  const thru = () => $('gthru').checked && VIA && BTP;
  function seg3(g, A, Bq, Cq, col, w, offs) {      // A -> B -> C (B, C moved to the translate nearest the previous point)
    const B = near(Bq, A), C2 = near(Cq, B);
    for (const o of offs) { const s = [A, B, C2].map(q => pv.toScreen([q[0] + o[0], q[1] + o[1]])); g.beginPath(); g.moveTo(...s[0]); g.lineTo(...s[1]); g.lineTo(...s[2]);
      g.strokeStyle = 'rgba(0,0,0,.6)'; g.lineWidth = w + 2; g.stroke(); g.strokeStyle = col; g.lineWidth = w; g.stroke(); } }
  $('gthru').onchange = async () => { if ($('gthru').checked) await loadVia(); pv.redraw(); };
  $('gl').onchange = async () => { if ($('gthru').checked) await loadVia(); if ($('gl').checked && !GL) { GL = await fetch(`models/Gn/GL${E.n}.json`).then(r => r.ok ? r.json() : null).catch(() => null); if (GL) GLP = GL.labels.map(L => { const c = C.centers.find(q => +q.label === +L); return c ? c.p : null; }); } pv.redraw(); };
  if (E.n < 3) { ['gl', 'gll', 'gthru', 'gtl'].forEach(k => { $(k).style.display = 'none'; }); }
  if (E.n >= 3) loadVia().then(() => pv.redraw());
  window.E96TEST_thru = () => ({ via: !!VIA, bt: BTP ? BTP.length : 0, names: VIA ? VIA.names.length : 0, wit: VIA ? Object.keys(VIA.gn).length : 0 });
  window.E96TEST_gl = () => GL ? { pairs: GL.edges.length, placed: GLP.filter(Boolean).length, labels: GL.labels.length } : null;
  const WEBL = [];                                     // V_f / T'_f overlays (REGISTRATION addendum (u))
  let PERSEL = null;                                   // the selected period-n center (its labels and rays highlighted)
  function perRays(m) {                                // parameter rays of the two characteristic angles (traced once, cached)
    if (!m.rays && PERNn >= 2) { const Q = BigInt(2**PERNn - 1); m.rays = m.ks.map(k => PM.traceRay('param', { p: BigInt(k), q: Q, text: `${k}/${2**PERNn - 1}` }, null, 8, 30*8).pts); }
    return m.rays || [];
  }
  function drawPerN(g, W, H) {
    if (!PERN.length) return; const Q = 2**PERNn - 1; g.font = '600 11px system-ui'; g.textBaseline = 'middle';
    const label = (m, s, dy) => { const t = PERNn === 1 ? '0' : `${m.ks[0]}/${Q}, ${m.ks[1]}/${Q}`; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(t, s[0] + 6, s[1] + dy); g.fillStyle = '#fff'; g.fillText(t, s[0] + 6, s[1] + dy); };
    if ($('perrays').checked) for (const m of PERN) { const sel = m === PERSEL;
      for (const r of perRays(m)) { g.beginPath(); r.forEach((q, i) => { const s = pv.toScreen(q); i ? g.lineTo(...s) : g.moveTo(...s); });
        g.strokeStyle = sel ? '#ffe650' : 'rgba(255,255,255,.55)'; g.lineWidth = sel ? 2.2 : 1; g.stroke(); } }
    const placed = [];                                   // labels: no two within 14 px vertically and 90 px horizontally (staggered)
    for (const m of PERN) { if ($('pertun').checked && !m.tuned) continue; const s = pv.toScreen(m.p); if (s[0] < -10 || s[1] < -10 || s[0] > W + 10 || s[1] > H + 10) continue;
      g.beginPath(); g.arc(s[0], s[1], m === PERSEL ? 5.5 : (m.tuned ? 5 : 4), 0, 2*Math.PI); g.fillStyle = m === PERSEL ? '#ffe650' : (m.tuned ? '#ff7ad9' : '#fff'); g.fill();   // pink = a tuning (renormalizable) g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke();
      if (m === PERSEL || $('perang').checked) { let dy = 0;
        for (let tries = 0; tries < 6 && placed.some(q => Math.abs(q[0] - s[0]) < 90 && Math.abs(q[1] - (s[1] + dy)) < 14); tries++) dy += (tries % 2 ? -1 : 1)*14*(tries + 1);
        if (m === PERSEL || !placed.some(q => Math.abs(q[0] - s[0]) < 90 && Math.abs(q[1] - (s[1] + dy)) < 14)) { label(m, s, dy); placed.push([s[0], s[1] + dy]); } } }
  }
  function hitPerRay(s) {                              // a period-n center whose ray passes within 6 px of screen point s
    if (!$('perrays').checked) return null; let best = null, bd = 6;
    for (const m of PERN) for (const r of m.rays || []) for (let i = 1; i < r.length; i++) {
      const a = pv.toScreen(r[i - 1]), b = pv.toScreen(r[i]), dx = b[0] - a[0], dy = b[1] - a[1], L2 = dx*dx + dy*dy || 1;
      const t = Math.max(0, Math.min(1, ((s[0] - a[0])*dx + (s[1] - a[1])*dy)/L2)), d = Math.hypot(a[0] + t*dx - s[0], a[1] + t*dy - s[1]);
      if (d < bd) { bd = d; best = m; } }
    return best;
  }
  // ---- external rays (manifest rays: true; z^2 + c only)
  let RAYS = [];
  const RAYC = ['#ffe650', '#7cf', '#f9a', '#9f9', '#fc6', '#c9f', '#6ff', '#f66'];
  function drawRays(g, W, H) {
    RAYS.forEach((r, i) => { const col = RAYC[i % RAYC.length];
      g.beginPath(); r.pts.forEach((q, j) => { const s = pv.toScreen(q); j ? g.lineTo(...s) : g.moveTo(...s); });
      g.strokeStyle = 'rgba(0,0,0,.7)'; g.lineWidth = 3.5; g.stroke(); g.strokeStyle = col; g.lineWidth = 1.8; g.stroke();
      if (r.jump !== undefined) { const a = pv.toScreen(r.pts[r.pts.length - 1]), b = pv.toScreen(r.landing);
        g.setLineDash([3, 3]); g.beginPath(); g.moveTo(...a); g.lineTo(...b); g.stroke(); g.setLineDash([]); }
      const s = pv.toScreen(r.landing); g.beginPath(); g.arc(s[0], s[1], 4, 0, 2*Math.PI); g.fillStyle = col; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke();
      if (opt.ml) { g.font = '600 12px system-ui'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(r.a.text, s[0] + 6, s[1] - 8); g.fillStyle = col; g.fillText(r.a.text, s[0] + 6, s[1] - 8); } });
  }
  function setRays(text) {
    const angs = text.split(',').map(t => PM.parseAngle(t)).filter(Boolean);
    RAYS = angs.map(a => ({ a, ...PM.rayWithLanding('param', a, null) }));
    $('rayout').textContent = RAYS.map(r => `${r.a.text}: lands at c = ${PM.fmt(r.landing, 10)}\n  (${r.how}${r.period ? ', angle period ' + r.period : ', preperiodic angle'})`).join('\n');
    parent.postMessage({ e96: 'rays', angles: angs.map(a => a.text) }, '*'); pv.redraw();
  }
  // ---- addendum (al): rays in the landing region of PrePer_{k,1} (plane pages), ray (theta, fiber j) in zeta, zeta^d = rho, zeta ~ c/t at t = inf
  let LR = [];
  const LRC = ['#ffe650', '#7cf', '#f9a', '#9f9', '#fc6', '#c9f', '#6ff', '#f66'];
  if (E.preper && E.preper.n === 1 && E.kind === 'plane') {
    const rT = PM.lrRho(E.family, [1e4, 0]), d = Math.round(-Math.log(PM.cabs(rT))/Math.log(1e4)); $('lrbox').style.display = '';   // local degree of rho at t = inf (1, 2, 4 for k = 2, 3, 4: 2^(k-2))
    $('lrj').innerHTML = '<option value="all">all</option>' + Array.from({ length: d }, (_, j) => `<option>${j}</option>`).join('');
    $('lrnote').innerHTML = `ρ has degree d = ${d} at t = ∞: a ray is (θ, fiber j), j = 0 … ${d - 1}, i.e. the ray of angle (θ + j)/${d} in ζ, ζ<sup>${d}</sup> = ρ, ζ ≈ c/t (c the principal root of κ = lim t<sup>${d}</sup>ρ; this fixes which fiber is 0). It lands where ρ = e<sup>2πiθ</sup>: the landing fixed point is parabolic.`;
    const parseTh = t => { t = t.trim(); if (!t) return null; const m = t.match(/^(\d+)\s*\/\s*(\d+)$/); const v = m ? +m[1]/+m[2] : Number(t); return isFinite(v) ? { v: ((v % 1) + 1) % 1, text: t } : null; };
    const draw = () => { const ths = $('lra').value.split(',').map(parseTh).filter(Boolean), js = ($('lrsp').checked || $('lrj').value === 'all') ? Array.from({ length: d }, (_, j) => j) : [+$('lrj').value];
      LR = []; const out = [];
      ths.forEach((th, ti) => js.forEach(j => { const R = PM.lrRay(E.family, d, th.v, j); R.col = LRC[ti % LRC.length]; R.label = `${th.text}${d > 1 ? ' · ' + j : ''}`;
        if (R.fail) { out.push(`θ = ${th.text}, fiber ${j}: ${R.fail}`); return; } LR.push(R);
        out.push({ R, text: `θ = ${th.text}, fiber ${j}: ` + (R.puncture ? `lands on a puncture, t ≈ ${PM.fmt(R.land, 8)}` : `lands at t = ${PM.fmt(R.land, 10)}  (|ρ − e(θ)| ${R.landErr.toExponential(1)})`) }); }));
      $('lrout').innerHTML = ''; out.forEach(o => { const el = document.createElement('div'); if (typeof o === 'string') { el.textContent = o; } else { el.textContent = o.text; el.style.cursor = 'pointer'; el.title = 'show the landing map';
          el.onclick = () => { const R = o.R, M = PM.mapFrom(E.family, 1, { p: R.land }), lines = [`t = ${PM.fmt(R.land, 12)}`, `a = ${PM.fmt(M.a, 10)}   b = ${PM.fmt(M.b, 10)}`, `ρ = f′(w${E.preper.k}) = ${PM.fmt(PM.lrRho(E.family, R.land), 10)}`,
              R.puncture ? 'the ray reaches a puncture (the map degenerates)' : `parabolic: the landing fixed point w${E.preper.k} has multiplier e^(2πi·${o.text.split(',')[0].slice(4)})`, `ray: angle (θ + j)/${d} = ${((R.theta + R.j)/d).toFixed(6)} in ζ`];
            showCard(`landing point of the ray ${R.label}`, lines); if (!R.puncture) parent.postMessage({ e96: 'param', model: id, p: R.land, label: `landing point of the ray ${R.label}`, keepCard: true }, '*'); }; }
        $('lrout').appendChild(el); });
      pv.redraw(); };
    $('lrgo').onclick = draw; $('lra').onkeydown = e => { if (e.key === 'Enter') draw(); }; $('lrsp').onchange = draw; $('lrclr').onclick = () => { LR = []; $('lrout').innerHTML = ''; pv.redraw(); };
    window.E96TEST_lr = (a, sp) => { $('lra').value = a; $('lrsp').checked = !!sp; draw(); return LR.map(R => ({ label: R.label, n: R.pts.length, land: R.land, punct: !!R.puncture, pts: R.pts.filter((_, i) => i % Math.max(1, Math.floor(R.pts.length/20)) === 0) })); };
  }
  function drawLR(g) {
    for (const R of LR) { g.beginPath(); R.pts.forEach((q, j) => { const s = pv.toScreen(q); j ? g.lineTo(...s) : g.moveTo(...s); });
      g.strokeStyle = 'rgba(0,0,0,.7)'; g.lineWidth = 3.5; g.stroke(); g.strokeStyle = R.col; g.lineWidth = 1.8; g.stroke();
      const s = pv.toScreen(R.land); g.beginPath(); g.arc(s[0], s[1], 4, 0, 2*Math.PI); g.fillStyle = R.puncture ? '#e8173a' : R.col; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1; g.stroke();
      if (opt.ml) { g.font = '600 12px system-ui'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(R.label, s[0] + 6, s[1] - 8); g.fillStyle = R.col; g.fillText(R.label, s[0] + 6, s[1] - 8); } }
  }
  function showCard(title, lines, at) {
    const esc = t => String(t).replace(/&/g, '&amp;').replace(/</g, '&lt;');
    $('cardt').innerHTML = '<b>' + esc(title) + '</b>\n' + esc(lines.join('\n')) + (SPH && at ? '\n<button id="cardc" title="rotate the sphere so that this point is at the center of the view (local scale kept)">put at center</button>' : ''); $('card').style.display = 'block';
    if (SPH && at) $('cardc').onclick = () => { pv.rotCentre(isInfP(at) ? null : at); };
  }
  $('cardx').onclick = () => { $('card').style.display = 'none'; };
  // addendum (ah): the component of p (same fate type: capture phase, or attracting-cycle period), flood-filled on a screen grid in double precision
  let HL = null;
  function compHighlight(p0, again) {
    const mk = q => { try { return torus || E.kind !== 'plane' ? PM.mapFrom(E.family, E.n, { p: q }) : PM.mapFrom(E.family, E.n, { p: q }); } catch (e) { return null; } };
    const key = q => { const M = mk(q); if (!M || !M.omega) return null; const f = PM.fate(M, M.omega, 600, 1e-3, 1e-9); return f.kind === 'capture' ? 'c' + f.phase : f.kind === 'cycle' ? 'p' + f.period : null; };
    const k0 = key(p0); if (!k0) { HL = null; pv.redraw(); return; }
    const [W, H] = pv.size(), step = 3, up = pv.upp*step, s0 = pv.toScreen(p0), nx = Math.ceil(W/step), ny = Math.ceil(H/step);
    const i0 = Math.round(s0[0]/step), j0 = Math.round(s0[1]/step), seen = new Map(), cells = [], edge = [], stack = [[i0, j0]];
    const at = (i, j) => pv.toPlane(i*step, j*step);
    while (stack.length && cells.length < 60000) { const [i, j] = stack.pop(), id = i*100003 + j; if (seen.has(id) || i < 0 || j < 0 || i > nx || j > ny) continue;
      const q = at(i, j), inside = key(q) === k0; seen.set(id, inside); if (!inside) continue; cells.push(q);
      stack.push([i + 1, j], [i - 1, j], [i, j + 1], [i, j - 1]); }
    // morphological opening (erode by one cell, flood again from the jump point, grow back by one): cuts the thin bridges along the fractal
    // boundary through which the same-phase flood leaks into neighbouring components; unknown neighbors (never visited) count as outside
    const IN = (i, j) => seen.get(i*100003 + j) === true, N8 = [[1, 0], [-1, 0], [0, 1], [0, -1], [1, 1], [1, -1], [-1, 1], [-1, -1]];
    const core = new Set(); for (const [id, v] of seen) if (v) { const i = Math.floor(id/100003 + 1e-9), j = id - i*100003; if (N8.every(([u, w]) => IN(i + u, j + w))) core.add(id); }
    const keep = new Set(), st2 = core.has(i0*100003 + j0) ? [[i0, j0]] : [];
    while (st2.length) { const [i, j] = st2.pop(), id2 = i*100003 + j; if (keep.has(id2) || !core.has(id2)) continue; keep.add(id2); st2.push([i + 1, j], [i - 1, j], [i, j + 1], [i, j - 1]); }
    if (keep.size) { const fin = new Set(keep); for (const id2 of keep) { const i = Math.floor(id2/100003 + 1e-9), j = id2 - i*100003; for (const [u, w] of N8) if (IN(i + u, j + w)) fin.add((i + u)*100003 + j + w); }
      cells.length = 0; for (const id2 of fin) { const i = Math.floor(id2/100003 + 1e-9); cells.push(at(i, id2 - i*100003)); }
      for (const id2 of fin) { const i = Math.floor(id2/100003 + 1e-9), j = id2 - i*100003; if ([[1, 0], [-1, 0], [0, 1], [0, -1]].some(([u, w]) => !fin.has((i + u)*100003 + j + w))) edge.push(at(i, j)); } }
    else for (const [id, v] of seen) if (v) { const i = Math.floor(id/100003 + 1e-9), j = id - i*100003; if ([[1, 0], [-1, 0], [0, 1], [0, -1]].some(([a, b]) => seen.get((i + a)*100003 + j + b) === false)) edge.push(at(i, j)); }
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity; for (const c0 of cells) { const c = pv.rot ? (pv.toW(c0) || [NaN, NaN]) : c0; if (!isFinite(c[0])) continue; x0 = Math.min(x0, c[0]); x1 = Math.max(x1, c[0]); y0 = Math.min(y0, c[1]); y1 = Math.max(y1, c[1]); }
    const span = Math.max(x1 - x0, y1 - y0)/pv.upp;
    if (!again && !pv.sph && !pv.tor3d && cells.length && span < 60) { pv.ctr = [(x0 + x1)/2, (y0 + y1)/2]; pv.upp = Math.max(x1 - x0, y1 - y0, 4*up)/(0.4*Math.min(W, H)); return compHighlight(p0, true); }   // small: zoom in and redo once
    HL = { cells, edge, step, key: k0 }; pv.redraw();
    parent.postMessage({ e96: 'hlDone', key: k0, cells: cells.length }, '*');
  }
  window.E96TEST_hl = () => HL ? { key: HL.key, cells: HL.cells.length, edge: HL.edge.length } : null;
  window.E96TEST_hlRun = p => { compHighlight(p); return window.E96TEST_hl(); };
  function pick(p, marker) {
    if (HL && !(marker && marker.keepHL)) HL = null;
    picked = p; pv.redraw();
    let x = null, y = null;
    if (torus && !E.preper) { const P = PM.torusXY(p); x = P.x; y = P.y; }
    // 2026-11-10: no card for plain parameters (the status line below shows the map and the free critical point's fate);
    // a marker shows its census data only
    if (marker) showCard(marker.title, marker.lines, marker.p || p); else $('card').style.display = 'none';
    parent.postMessage({ e96: 'param', model: id, p, x, y, label: marker ? marker.title : null,
      marker: marker ? { kind: E.preper && marker.kind === 'centre' ? 'poly' : marker.kind, k: marker.k, mn: marker.kind === 'mis' ? marker.n : undefined, c: marker.c || (marker.kind === 'mis' ? marker.p : undefined), label: marker.label, n: marker.n, title: marker.title, lines: marker.lines,
                         ks: marker.ks || null, thetas: marker.thetas || null, pc: marker.pc || null, ab: marker.ab || null } : null }, '*');
  }
  const pv = new PlaneView($('view'), {
    ctr: E.view.ctr, upp: E.view.upp, maxIt: 600, delta: 1e-3, df64Allowed: () => !!window.GLSLDF64 && GLSLDF64.hasDf64(E.famId),   // torus families: float32 (Amendment 1)
    setUniforms: (gl, U) => { gl.uniform1i(U('fam'), E.famId); gl.uniform1i(U('sqp'), E.sqp ? 1 : 0); GLSL.setPalette(gl, U, E.palette, E.flat);
      gl.uniform1f(U('W1'), T5.W1); gl.uniform1f(U('W2'), T5.W2); gl.uniform1f(U('qn'), Math.exp(-Math.PI*T5.W2/T5.W1)); gl.uniform1f(U('e1'), 0.75);
      if (E.mg) { const G = E.mg, D = PM.MERGE[E.family], arr = gl.isRecorder ? new Float64Array(512) : new Float32Array(512), lens = [];   // df64: float64 values for the recorder
        if (G.genus === 0) { let o = 0; for (const c of [G.PA, G.QA, G.PB, G.QB]) { arr.set(c, o); o += c.length; lens.push(c.length); } }
        else { let o = 0; for (const T of [G.NA, G.DA, G.NB, G.DB]) { for (const t of T) { arr.set(t, o); o += 3; } lens.push(T.length); }
          gl.uniform1fv(U('mgL'), new Float32Array([D.L.W1, D.L.W2[0], D.L.W2[1], D.L.tau[0], D.L.tau[1], D.L.e1])); gl.uniform2f(U('mgT'), D.L.t34[0], D.L.t34[1]); }
        gl.uniform1fv(U('mgC'), arr); gl.uniform1iv(U('mgN'), new Int32Array(lens)); } },
    drawOverlay,
    onPick: (p, s) => {
      if (BTON && BT) { const [W0, H0] = pv.size(); for (const o of torus ? lattice(W0, H0) : [[0, 0]]) for (const b of BT) { const q = pv.toScreen([b.p[0] + o[0], b.p[1] + o[1]]);
          if ((pv.cyl === 1 ? pv.cylScreens(b.p) : [q]).some(q2 => Math.hypot(q2[0] - s[0], q2[1] - s[1]) < 9)) { picked = b.p; pv.redraw(); $('card').style.display = 'none'; let x = null, y = null; if (torus) { const P = PM.torusXY(b.p); x = P.x; y = P.y; }
            const tt = triangles(b); pv.redraw(); parent.postMessage({ e96: 'param', model: id, p: b.p, x, y, label: `bitransitive center (ω = a${b.slot})`, marker: { kind: 'bitrans', label: 'bt', slot: b.slot, src: b.src, title: `bitransitive center ${b.name}: ω = a${b.slot}`, lines: [tt] } }, '*'); return; } } }
      let best = null, bd = 12;
      if (opt.mk) { const [W, H] = pv.size(); for (const o of torus ? lattice(W, H) : [[0, 0]]) for (const m of markers) {
        const P = [m.p[0] + o[0], m.p[1] + o[1]]; for (const q of pv.cyl === 1 ? pv.cylScreens(P) : [pv.toScreen(P)]) { const d = Math.hypot(q[0] - s[0], q[1] - s[1]); if (d < bd) { bd = d; best = { m, o }; } } } }
      if (E.rays) for (const m of MISV) { const q = pv.toScreen(m.p), d = Math.hypot(q[0] - s[0], q[1] - s[1]); if (d < bd) { bd = d; best = { m, o: [0, 0] }; } }
      if (E.rays) for (const m of PERN) { if ($('pertun').checked && !m.tuned) continue; const q = pv.toScreen(m.p), d = Math.hypot(q[0] - s[0], q[1] - s[1]); if (d < bd) { bd = d; best = { m, o: [0, 0] }; } }
      if (E.rays && !best) { const r = hitPerRay(s); if (r) best = { m: r, o: [0, 0] }; }
      PERSEL = best && PERN.includes(best.m) ? best.m : null;
      if (best) pick([best.m.p[0] + best.o[0], best.m.p[1] + best.o[1]], best.m); else pick(p, null);
    } });
  window.PV = pv; pv.canRotate = SPH;
  { const cb = $('df64'), lab = $('df64box'), why = !window.GLSLDF64 ? 'js/glsl_df64.js did not load' : GLSLDF64.hasDf64(E.famId) ? pv.df64Avail() : null;   // df64 toggle (REGISTRATION v2 Item 5); in the shell it is the shell's toggle
    const local = on => { const ok = pv.setDf64(on); cb.checked = pv.df64; if (!ok) { cb.disabled = true; lab.title = 'df64 unavailable: ' + pv.df64Err; $('df64why').textContent = ' (unavailable)'; } pv.redraw(); };
    if (why) { cb.disabled = true; lab.title = 'df64 unavailable: ' + why; $('df64why').textContent = ' (unavailable)'; }
    pv.onPrec = t => { $('df64lab').textContent = t; }; pv.showPrec();
    pv.onDf64Request = on => { if (parent !== window) parent.postMessage({ e96: 'df64req', on: !!on }, '*'); else local(on); };
    cb.checked = false; cb.onchange = () => pv.onDf64Request(cb.checked);
    const msg = d => { if (d && d.e96 === 'df64') local(!!d.on); };
    window.addEventListener('message', ev => msg(ev.data)); if (window.__df64Early) msg(window.__df64Early);
    window.__rat2Df64 = pv.df64Hook(); }
  if (torus) pv.setTorusLattice(E.lat ? [E.lat.W1, 0] : [T5.W1, 0], E.lat ? E.lat.W2.slice() : [0, T5.W2]);
  pv.onRot = () => { if ($('rstat')) $('rstat').textContent = pv.rot ? 'rotated' : ''; };
  window.E96TEST_rot = R => { pv.setRot(R); pv.redraw(); }; window.E96TEST_sph = on => { if ($('r3d')) $('r3d').checked = !!on; pv.setSphere(on); pv.redraw(); }; window.E96TEST_rotCentre = t => { pv.rotCentre(t); pv.redraw(); };
  window.E96TEST_markers = () => markers.map(m => ({ label: m.label, kind: m.kind, inf: !!m.inf, p: isInfP(m.p) ? null : m.p, s: pv.toScreen(m.p) }));
  window.E96TEST_picked = () => picked; window.E96TEST_card = () => $('card').style.display === 'block' ? $('cardt').textContent : null;
  window.E96TEST_pick = (sx, sy) => { pv.onPick(pv.toPlane(sx, sy), [sx, sy]); return picked; };
  $('plain').onchange = e => { pv.plain = e.target.value === '1'; pv.redraw(); };
  $('bands').onchange = e => { pv.bands = e.target.checked; pv.redraw(); };
  $('pit').oninput = e => { pv.maxIt = +e.target.value; $('pitv').textContent = pv.maxIt; pv.redraw(); };
  $('del').oninput = e => { pv.delta = Math.pow(10, +e.target.value); $('delv').textContent = pv.delta.toExponential(0); pv.redraw(); };
  $('globe').onclick = () => parent.postMessage({ e96: 'globe', m: id, title: E.short }, '*');
  $('home').onclick = () => { if (torus) { pv.setTorRot(null); pv.torS = null; } pv.setRot(null); pv.ctr = E.view.ctr.slice(); pv.upp = E.view.upp; pv.redraw(); };   // also resets the sphere rotation
  // cylinder view (log.md "Conformal infinite-cylinder view"): genus-0 pages whose census has exactly 2 puncture markers (and info says 2); p1 = the first finite one
  const CYLP = (() => { if (!SPH || C.punctures.length !== 2 || !(E.info && E.info.punctures === 2)) return null; const P = C.punctures.map(q => q.p || null), i1 = P[0] ? 0 : 1, p1 = P[i1], p2 = P[1 - i1]; if (!p1) return null;
    const f6 = q => { if (!q) return '∞'; const r = v => String(+v.toPrecision(6)).replace('-', '−'); return Math.abs(q[1]) < 1e-15 ? r(q[0]) : `${r(q[0])} ${q[1] < 0 ? '−' : '+'} ${r(Math.abs(q[1]))}i`; };
    return { p1: p1.slice(), p2: p2 ? p2.slice() : null, s1: f6(p1), s2: f6(p2) }; })();
  if (CYLP) { pv.setCylinderData(CYLP.p1, CYLP.p2);
    let ts = E.view.ctr.slice(), fb = false; if (!pv.cylZofT(ts)) { ts = [ts[0], ts[1] + 0.25*pv.size()[1]*E.view.upp]; fb = true; } pv.cylDefault = pv.cylZofT(ts); if (fb) pv.cylDefault[1] = 0;   // Amendment C4-A (c): fallback center -> Im cz = 0 (real axis faces the viewer)
    pv.cz = pv.cylDefault.slice(); }
  window.E96TEST_cylp = () => CYLP;
  if (SPH) { const box = document.createElement('div'); box.style.margin = '4px 0'; box.id = 'rotbox';
    box.innerHTML = '<b>Sphere</b> <label title="draw the plane on the round sphere S² (drag rotates it; the same rotation as the flat view)"><input type="checkbox" id="r3d"> 3D (s)</label> <button id="rinf" title="rotate the sphere so that the point ∞ of this chart is at the center">∞ to center</button> <button id="rrst" title="undo all rotations (the view stays on the same point)">reset rotation</button> <span id="rstat" class="sub"></span><div class="sub">⌘-drag (Mac) or Ctrl-drag rotates the sphere (the point under the cursor follows it); a plain drag pans. Cards of punctures and markers have “put at center”.</div>';
    $('home').parentNode.parentNode.insertBefore(box, $('home').parentNode.nextSibling);
    $('rinf').onclick = () => pv.rotCentre(null); $('rrst').onclick = () => pv.rotReset(); $('r3d').onchange = e => { pv.setSphere(e.target.checked); pv.redraw(); };
    // keep the sphere view across genus-0 curves (owner 2026-12-13): 3D on/off, the rotation and the 3D zoom carry over when you switch curves; off by default; key y
    const kb = document.createElement('label'); kb.title = 'keep the sphere view (3D on/off, rotation, 3D zoom) when you switch to another genus-0 curve'; kb.style.marginLeft = '6px';
    kb.innerHTML = '<input type="checkbox" id="rkeep"> keep view across curves (y)'; $('rrst').after(kb);
    const KK = 'e96keepSphere', ss = { get() { try { return JSON.parse(sessionStorage.getItem(KK) || 'null'); } catch (e) { return null; } }, set(v) { try { sessionStorage.setItem(KK, JSON.stringify(v)); } catch (e) {} } };
    const keepSave = () => { if (!$('rkeep').checked) return; const o0 = ss.get() || {}; ss.set({ on: true, sph: !!pv.sph, rot: pv.rot, rho: pv.sphRho, cyl: CYLP ? pv.cyl : (o0.cyl || 0), cylMc: CYLP ? pv.cylMc : (o0.cylMc || null) }); };   // cylinder: saved where it exists, carried over elsewhere
    const k0 = ss.get();
    if (k0 && k0.on) { $('rkeep').checked = true; if (k0.rot) pv.setRot(k0.rot); if (k0.rho) pv.sphRho = k0.rho; if (k0.sph) { $('r3d').checked = true; pv.setSphere(true); } pv.redraw(); }
    $('rkeep').onchange = e => { if (e.target.checked) keepSave(); else ss.set({ on: false }); };
    window.addEventListener('pagehide', keepSave); setInterval(keepSave, 700);
    window.addEventListener('keydown', e => { if (e.key !== 'y' || e.metaKey || e.ctrlKey || e.altKey || (e.target.tagName === 'INPUT' && e.target.type === 'text')) return; e.preventDefault(); const el = $('rkeep'); el.checked = !el.checked; el.dispatchEvent(new Event('change')); });
    window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'key' && d.key === 'y') { const el = $('rkeep'); el.checked = !el.checked; el.dispatchEvent(new Event('change')); } });
    if (CYLP) { const PN = E.param || 't', cb = document.createElement('div'); cb.id = 'cylbox'; cb.style.marginTop = '4px';
      cb.innerHTML = `<b>Cylinder</b> <select id="rcyl" title="the curve minus its two punctures, drawn conformally as an infinite cylinder (n)"><option value="0">off</option><option value="1">flat</option><option value="2">3D</option></select> (n) <button id="crst" title="back to the default cylinder view">reset cylinder</button> <button id="cspin" title="keep sliding the surface around the cylinder; press again to stop">⟳ around</button>`
        + `<div class="sub" id="cylhon">conformal: the curve minus its 2 punctures is ℂ*, drawn as the cylinder ℂ/2πiℤ via z = log((${PN} − p₁)/(${PN} − p₂)), p₁ = ${CYLP.s1}, p₂ = ${CYLP.s2}${CYLP.p2 ? '' : ' (so z = log(' + PN + ' − p₁))'}. Re z runs along the axis, Im z around it; the flat strip and the round cylinder are both exact (angles and the flat metric are true).</div>`
        + `<div class="sub">Flat: drag scrolls along and around (Im z wraps; dashed line: the seam Im z = ±π), the wheel zooms. 3D: drag rotates, ⌘/Ctrl-drag slides along and around; a piece of length 8 is shown. The 2 punctures are NOT on the cylinder: they are its two ends (Re z → −∞ is p₁, Re z → +∞ is p₂). Markers, matings and bitransitive centers are drawn; real circles, rays, edges and webs only in the sphere views.</div>`;
      box.appendChild(cb);
      $('legend').innerHTML += `<span class="sw" style="background:#e8173a"></span><span>cylinder views: the 2 punctures are the cylinder's two ends, not points on it</span>`;
      pv.onCyl = m => { $('rcyl').value = String(m); if (m && pv.sph) { $('r3d').checked = false; pv.setSphere(false); } };
      $('rcyl').onchange = e => { pv.setCylMode(+e.target.value); pv.redraw(); };
      const r3dCh = $('r3d').onchange; $('r3d').onchange = e => { if (e.target.checked && pv.cyl) pv.setCylMode(0); r3dCh(e); };
      $('crst').onclick = () => { pv.cylReset(); pv.redraw(); };
      const spin = { on: false, t: 0 }, PER = 24000;   // auto-slide around the axis: one turn in about 24 s (as the torus buttons)
      const spinStep = ts => { if (!spin.on) { spin.t = 0; return; } if (!spin.t) spin.t = ts; if (pv.cyl && ts - spin.t >= 50) { const d = Math.min(200, ts - spin.t)/PER; pv.setCz([pv.cz[0], pv.cz[1] + 2*Math.PI*d]); pv.poke(); spin.t = ts; } requestAnimationFrame(spinStep); };
      $('cspin').onclick = () => { spin.on = !spin.on; $('cspin').style.fontWeight = spin.on ? '700' : ''; if (spin.on && pv.cyl !== 2) { $('rcyl').value = '2'; $('rcyl').dispatchEvent(new Event('change')); } if (spin.on) requestAnimationFrame(spinStep); };
      window.E96TEST_cylSpin = () => spin.on;
      if (k0 && k0.on && k0.cyl) { if (k0.cylMc) pv.setCylRot(k0.cylMc); pv.setCylMode(k0.cyl); pv.redraw(); } } }
  if (torus) { const T = pv.tor, box = document.createElement('div'); box.style.margin = '4px 0'; box.id = 'torbox';
    const tau = `τ = W₂/W₁ = ${T.tau[0] === 0 ? '' : T.tau[0].toFixed(10) + ' '}${T.tau[0] !== 0 && T.tau[1] >= 0 ? '+ ' : ''}${T.tau[1].toFixed(10)}i`;
    const honest = T.conf ? `Rectangular lattice: drawn on the round torus of revolution with R/r = √(1 + (W₁/|W₂|)²) = ${T.ratio.toFixed(10)} in its isothermal coordinates, so the 3D picture is conformal (angles are true; lengths are scaled by R + r cos φ).`
      : `picture not conformal: angles are stretched; the flat view is the conformal one. (This lattice is not rectangular, so no round torus of revolution is conformal to it.) Drawn in a reduced basis W₁′, W₂′ of the same lattice (an SL₂(ℤ) change of basis, so the same torus; only the straightened parallelogram changes): τ′ = W₂′/W₁′ = ${T.tau[0].toFixed(4)} ${T.tau[1] < 0 ? '−' : '+'} ${Math.abs(T.tau[1]).toFixed(4)}i (page basis τ = ${T.tauO[0].toFixed(4)} + ${T.tauO[1].toFixed(4)}i). Distortion of the picture K = ${T.K.toFixed(3)} (page basis ${T.Ko.toFixed(3)}); R/r = ${T.ratio.toFixed(4)}, u = (θ/2π) W₁′ + (φ/2π) W₂′. The modulus τ mod SL₂(ℤ) is the intrinsic datum; the basis is a choice.`;
    box.innerHTML = `<b>Torus</b> <label title="draw the torus as a torus of revolution in R³ (drag rotates it in space, ⌘/Ctrl-drag slides the surface around the torus, the wheel zooms)"><input type="checkbox" id="r3d"> 3D (s)</label> <button id="trst" title="back to the entry rotation and slide">reset rotation</button> <button id="tspT" title="keep sliding the surface around the tube (inward / outward); press again to stop">⟳ tube</button> <button id="tspR" title="keep sliding the surface around the big circle; press again to stop">⟳ ring</button> <span class="sub">⌘/Ctrl-drag slides around the torus</span><div class="sub" id="torhon">${honest} ${tau}.</div><div class="sub">In 3D: markers, punctures, special points, bitransitive centers, matings, seams (f) and real circles are drawn on the visible side; edges, rays and webs are shown in the flat view only.</div>`;
    $('home').parentNode.parentNode.insertBefore(box, $('home').parentNode.nextSibling);
    $('r3d').onchange = e => { pv.setTorus(e.target.checked); pv.redraw(); }; $('trst').onclick = () => { pv.setTorRot(null); pv.setTorOff(null); pv.redraw(); };
    // auto-slide (owner 2026-12-13): one full turn in about 24 s; 3D only; the two buttons can run together
    const spin = { tube: false, ring: false, t: 0 }, PER = 24000;
    const spinBtn = () => { $('tspT').style.fontWeight = spin.tube ? '700' : ''; $('tspR').style.fontWeight = spin.ring ? '700' : ''; };
    const spinStep = ts => { if (!spin.tube && !spin.ring) { spin.t = 0; return; } if (!spin.t) spin.t = ts; if (pv.tor3d && ts - spin.t >= 50) { const d = Math.min(200, ts - spin.t)/PER, o = pv.torOff; pv.setTorOff([o[0] + (spin.ring ? d : 0), o[1] + (spin.tube ? d : 0)]); pv.poke(); spin.t = ts; } requestAnimationFrame(spinStep); };
    const spinTog = k => { const was = spin.tube || spin.ring; spin[k] = !spin[k]; if (spin[k] && !pv.tor3d) { $('r3d').checked = true; $('r3d').dispatchEvent(new Event('change')); } spinBtn(); if (!was && (spin.tube || spin.ring)) requestAnimationFrame(spinStep); };
    $('tspT').onclick = () => spinTog('tube'); $('tspR').onclick = () => spinTog('ring'); }
  window.E96TEST_tor = on => { if ($('r3d')) $('r3d').checked = !!on; pv.setTorus(on); pv.redraw(); }; window.E96TEST_torRot = M => { pv.setTorRot(M); pv.redraw(); }; window.E96TEST_pv = () => pv;
  window.E96TEST_drawn = () => DRAWN;
  window.E96TEST_cyl = m => { if ($('rcyl')) { $('rcyl').value = String(m); $('rcyl').dispatchEvent(new Event('change')); } };
  window.E96TEST_cylState = () => ({ cyl: pv.cyl, cz: pv.cz.slice(), cupp: pv.cylUppNow(), S: pv.cylScale(), L: pv.cylL, Mc: pv.cylMc && pv.cylMc.map(r => r.slice()), p: CYLP, def: pv.cylDefault });
  function buildList() {
    const q = $('mfilter').value.trim().toLowerCase(), box = $('mlist'); box.innerHTML = '';
    const all = C.centers.map(c => ({ ...c, kind: 'centre' })).concat(C.punctures.map(p => ({ ...p, kind: 'puncture' }))).concat((C.special || []).map(s => ({ ...s, kind: 'special' })));
    for (const it of all) {
      const text = E.preper ? `${it.kind === 'centre' ? 'polynomial' : it.kind === 'special' ? it.label : 'puncture'}: ${it.summary || ''}` : `${it.kind === 'centre' ? 'center' : it.kind} ${it.label}: ${it.summary || ''}`; if (q && !text.toLowerCase().includes(q)) continue;
      const d = document.createElement('div'); d.textContent = text; d.title = it.lines.join('\n');
      d.onclick = () => { if (it.p) { pv.centerOn(it.p); pv.redraw(); pick(it.p, it); } else if (SPH && it.kind === 'puncture') { const m = markers.find(q => q.inf && q.label === it.label) || { ...it, p: INF, kind: 'puncture' }; pv.rotCentre(null); pick(INF, m); } else showCard(it.title, it.lines); };   // puncture at inf: rotate it to the center
      box.appendChild(d);
    }
  }
  $('mfilter').oninput = buildList; buildList();
  window.addEventListener('message', ev => { const d = ev.data;
    if (d && d.e96 === 'clearMarks') { MARKS.length = 0; pv.redraw(); return; }
    if (d && d.e96 === 'gpath') { GPATH = (d.labels || []).map(String); pv.redraw(); return; }
    if (d && d.e96 === 'btHL') {                         // highlight the part of the selected bitransitive component attached to a capture (addendum (v), experimental rule)
      if (!TRI) return; if (!d.pts || !d.pts.length) { TRI.paint(null); pv.redraw(); return; }
      if (!TRI.ends) TRI.ends = [0, 1, 2].map(k => { const r = BTRI.ray(TRI.mapOf, TRI.b.p, TRI.b.slot, k, 0, { kappa: TRI.kappa, dx: TRI.dx }); return r.fail ? null : r.end; });
      const dist = (u, v) => { let dx = u[0] - v[0], dy = u[1] - v[1]; if (torus) { dx -= T5.W1*Math.round(dx/T5.W1); dy -= T5.W2*Math.round(dy/T5.W2); } return Math.hypot(dx, dy); };
      const info = d.pts.map(q => { const ds = TRI.ends.map(e => e ? dist(q, e) : Infinity), k = ds.indexOf(Math.min(...ds)), rest = ds.filter((_, i) => i !== k); return { k, d: ds[k], next: Math.min(...rest) }; });
      const ks = [...new Set(info.map(x => x.k))]; let hl;
      if (ks.length >= 2) { const a0 = 120*ks[0], a1 = 120*ks[1], lo = ((a1 - a0 + 360) % 360) === 120 ? a0 : a1; hl = ar => ((ar - lo + 360) % 360) <= 120; }      // the triangle between the two corners
      else { const c = 120*ks[0]; hl = ar => { const dd = Math.abs(((ar - c + 540) % 360) - 180); return dd <= 60; }; }                                         // the two hexants next to the corner
      TRI.paint(hl); pv.redraw(); parent.postMessage({ e96: 'btHLdone', key: d.key, info }, '*'); return; }
    if (d && d.e96 === 'webClear') { WEBL.length = 0; pv.redraw(); return; }
    if (d && d.e96 === 'web') { const k = WEBL.findIndex(w => w.id === d.id); if (k >= 0) WEBL.splice(k, 1); WEBL.push(d); pv.redraw(); return; }
    if (d && d.e96 === 'compRays') {                     // (s) the clicked component of Per_1: its center and the two rays landing at its root
      COMPR = { c: d.c, n: d.n, ks: d.ks, rays: [] }; if (d.ks && d.n >= 2) { const Q = BigInt(2**d.n - 1); COMPR.rays = d.ks.map(k => PM.traceRay('param', { p: BigInt(k), q: Q, text: `${k}/${2**d.n - 1}` }, null, 8, 30*8).pts); }
      if (d.go) { picked = d.c; } pv.redraw(); return; }
    if (d && d.e96 === 'mark' && d.model && d.model !== id) return;                                       // addressed to the page that replaces this one
    if (d && d.e96 === 'mark' && d.p) { const k = MARKS.findIndex(q => q.label === d.label && !q.vein && !d.vein); if (k >= 0) MARKS.splice(k, 1);
      if (d.vg) { const k2 = MARKS.findIndex(q => q.vg === d.vg && q.vi === d.vi); if (k2 >= 0) MARKS.splice(k2, 1); }
      MARKS.push({ p: d.p, label: d.label, vein: !!d.vein, vg: d.vg, vi: d.vi }); if (d.go) pv.centerOn(d.p); pv.redraw();
      if (d.go) parent.postMessage({ e96: 'markDone', label: d.label, ok: true, res: 0, tag: d.tag }, '*'); return; }
    if (d && d.e96 === 'goto' && d.label !== undefined) { const m = markers.find(q => q.kind === 'centre' && q.label === String(d.label)); if (m) { pv.centerOn(m.p); pv.redraw(); pick(m.p, m); } return; }
    if (d && d.e96 === 'goto' && d.p) { pv.centerOn(d.p); pv.redraw(); pick(d.p, null); } });
  if (E.rays) { $('misk').onchange = setMis; $('misn').onchange = setMis; $('perbox').style.display = ''; $('pern').onchange = e => setPerN(+e.target.value); $('perang').onchange = () => pv.redraw(); $('perrays').onchange = () => pv.redraw(); $('pertun').onchange = () => pv.redraw();
    $('raybox').style.display = ''; $('raygo').onclick = () => setRays($('rayin').value);
    $('rayin').addEventListener('keydown', e => { if (e.key === 'Enter') setRays(e.target.value); });
    $('rayclr').onclick = () => { RAYS = []; $('rayout').textContent = ''; parent.postMessage({ e96: 'rays', angles: [] }, '*'); pv.redraw(); }; }
  if (E.preper) {                           // PrePer_{k,n} pages (addendum (z)): hide the Per_n-only tools
    for (const k of ['bt', 'bta', 'gl', 'gthru']) { const el = $(k), box = el.parentElement.classList.contains('ctrl') ? el : el.parentElement; box.style.display = 'none'; if (box.previousElementSibling) box.previousElementSibling.style.display = 'none'; }
    for (const k of ['webbox', 'btao', 'globe']) $(k).style.display = 'none';
    { const s = $('matebox').querySelector('.sub'); if (s) s.innerHTML = 'f: a polynomial of this curve by its label (an angle, e.g. ' + (C.centers[0] ? C.centers[0].label : '') + '); g: any external angle. Result: yellow star; the vein: f ⊔ g_i for the centers g_i on the arc from z² to g (addendum (ag)).'; }
    const ph = [...document.querySelectorAll('.sub')].find(d => /^Phase k/.test(d.textContent)); if (ph) ph.textContent = 'Coloured: the free critical point ω′ is attracted to the landing cycle w_k … w_(k+n−1) (a landing disc, |ρ| < 1), phase j = which point of the cycle it reaches at times ≡ −j (mod n).';
    { const lab = document.createElement('span'); lab.textContent = 'Labels of special points'; const cb = document.createElement('input'); cb.type = 'checkbox'; cb.id = 'sl'; cb.checked = false;
      cb.onchange = e => { opt.sl = e.target.checked; pv.redraw(); }; const ml = $('ml'); ml.parentNode.insertBefore(cb, ml.nextSibling); ml.parentNode.insertBefore(lab, cb); }
    $('legend').innerHTML += [['#fff', 'polynomial z² + c (Misiurewicz; ω′ fixed)'], ['#00e5ff', '◆ ρ = 0: center of a landing disc'], ['#ff9d2e', '■ ω′ in the tail of the marked orbit'], ['#c78bff', '▲ the landing cycle collapses (ρ = 1)'], ['#9e9e9e', '● chart degenerates, a map off this curve'], ['#e8173a', 'puncture']].map(([c, t]) => `<span class="sw" style="background:${c}"></span><span>${t}</span>`).join('');
  }
  $('minb').onclick();                      // panel starts collapsed (2026-11-10); + expands
  if (E.n < 2 && !E.preper) $('matebox').style.display = 'none';
  $('mvl').onchange = () => pv.redraw(); $('mvlab').onchange = () => pv.redraw();
  window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'veinLabels') { $('mvlab').checked = !!d.on; pv.redraw(); } }); window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'veinLines') { $('mvl').checked = !!d.on; pv.redraw(); } });
  $('mgo').onclick = () => parent.postMessage({ e96: 'mateReq', label: $('mf').value, angle: $('mg').value, K: $('mvn').checked ? +$('mvk').value || 0 : 0, mis: $('mvm').checked }, '*');
  $('mvk').addEventListener('keydown', e => { e.stopPropagation(); if (e.key === 'Enter') { $('mvn').checked = true; $('mgo').click(); } }); $('mvk').addEventListener('input', () => { $('mvn').checked = true; });
  $('mclr').onclick = () => { MARKS.length = 0; pv.redraw(); };
  if (E.n >= 3) { $('webbox').style.display = ''; const wgo = k => { const l = parseInt($('wf').value, 10); if (isFinite(l)) parent.postMessage({ e96: 'webReq', kind: k, label: l }, '*'); };
    $('wv').onclick = () => wgo('V'); $('wt').onclick = () => wgo('T'); $('wc').onclick = () => { WEBL.length = 0; pv.redraw(); }; $('wf').addEventListener('keydown', e => e.stopPropagation()); }
  $('adlgb').onclick = () => parent.postMessage({ e96: 'key', key: 'A' }, '*');
  $('mdlgb').onclick = () => parent.postMessage({ e96: 'key', key: 'm' }, '*'); $('cdlgb').onclick = () => parent.postMessage({ e96: 'key', key: 'c' }, '*');
  $('mg').addEventListener('keydown', e => { if (e.key === 'Enter') $('mgo').click(); });
  window.addEventListener('keydown', e => { if ((e.key === 'm' || e.key === 'v' || e.key === 'A') && e.target.tagName !== 'INPUT' && e.target.tagName !== 'SELECT') parent.postMessage({ e96: 'key', key: e.key }, '*'); });
  if (E.mg) {                               // Merge_{a,b} pages (runs/2026-12-12-MERGE/pages): no marked cycle; components colored by period
    for (const k of ['bt', 'bta', 'gl', 'gthru']) { const el = $(k); if (!el) continue; const box = el.parentElement.classList.contains('ctrl') ? el : el.parentElement; box.style.display = 'none'; if (box.previousElementSibling) box.previousElementSibling.style.display = 'none'; }
    for (const k of ['webbox', 'btao', 'globe', 'matebox']) if ($(k)) $(k).style.display = 'none';
    pv.perCol = true; $('pc').checked = true;
    opt.ml = false; $('ml').checked = false; opt.om = false;   // owner 2026-12-12: labels off, only punctures (red) by default
    { const cb = document.createElement('input'); cb.type = 'checkbox'; cb.id = 'om'; const lab = document.createElement('span'); lab.textContent = 'Centers and PCF points';
      cb.onchange = e => { opt.om = e.target.checked; pv.redraw(); }; const ml = $('ml'); ml.parentNode.insertBefore(cb, ml.nextSibling); ml.parentNode.insertBefore(lab, cb); }
    const ph = [...document.querySelectorAll('.sub')].find(d => /^Phase k/.test(d.textContent)); if (ph) ph.textContent = 'Coloured by the fate of the critical orbit (both critical orbits merge, so they share it): an attracting cycle tinted by its period; gray: attracting fixed point; dark: bifurcation locus / undecided.';
    $('legend').innerHTML += [['#e8173a', '● puncture: the map degenerates (always shown)'], ['#fff', '○ C3 / C4 (off by default): center of a component where c₁ = 0 has period 3 / 4'], ['#00e5ff', '◆ M1: the merge point is fixed'], ['#c78bff', '▲ M2: the merge point is on a 2-cycle'], ['#9e9e9e', '● limit point: a map of M₂ outside this chart']].map(([c, t]) => `<span class="sw" style="background:${c}"></span><span>${t}</span>`).join('');
    pv.redraw(); }
  window.E96READY = true;
})().catch(e => { document.body.innerHTML = '<pre style="color:#fff;padding:20px">' + e.stack + '</pre>'; console.error(e); });
