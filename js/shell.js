// E96 shell: model menu, the parameter pane (iframe, one page per manifest entry), the dynamical plane, the status line.
// Parameter panes post {e96: 'param', model, p | x, y}; the map is built here by PM.mapFrom(family, n, message).
'use strict';
(async function () {
  const $ = s => document.getElementById(s);
  const man = await fetch('models/manifest.json?v=20261222084500').then(r => r.json());
  let cur = null, M = null, sel = null, frac = 0.55, FACTS = '', PREP = null;
  // ---- layout
  function layout() { const W = $('main').clientWidth, x = Math.round(W*frac);
    $('left').style.width = x + 'px'; $('split').style.left = x + 'px'; $('right').style.left = (x + 4) + 'px'; }
  window.addEventListener('resize', layout); layout();
  { let drag = false; $('split').addEventListener('pointerdown', e => { drag = true; $('split').setPointerCapture(e.pointerId); $('frame').style.pointerEvents = 'none'; });
    $('split').addEventListener('pointermove', e => { if (!drag) return; const r = $('main').getBoundingClientRect();
      frac = Math.min(0.85, Math.max(0.15, (e.clientX - r.left)/r.width)); layout(); });
    $('split').addEventListener('pointerup', () => { drag = false; $('frame').style.pointerEvents = ''; }); }
  // ---- model menu
  // PrePer_{k,n}: one menu button opening a (k, n) grid (2026-11-25); built cells clickable, the rest show the genus from the table in the manifest
  const PPM = man.models.filter(m => m.preper), PERM = man.models.filter(m => /^per\d+$/.test(m.id));   // owner 2026-12-12: Per_n folded into the grid as k = 0
  if (PPM.length) { const b = document.createElement('button'); b.innerHTML = 'PrePer<sub>k,n</sub> ▾'; b.id = 'b_ppgrid'; b.title = 'preperiodic curves: choose (k, n)';
    const box = document.createElement('div'); box.id = 'ppgrid'; document.body.appendChild(box); const G = man.preperGenus || {};
    let h = '<div style="margin-bottom:4px"><b>PrePer<sub>k,n</sub></b>: the marked critical point has preperiod k and period n (k = 0: Per<sub>n</sub>(0)). Click a highlighted cell.</div><table><tr><th>k \\ n</th>';
    for (let n = 1; n <= 10; n++) h += `<th>${n}</th>`; h += '</tr>';
    for (let k = 0; k <= 10; k++) { h += `<tr><th>${k}</th>`;
      if (k === 1) { for (let n = 1; n <= 10; n++) h += '<td class="off" title="empty: preperiod 1 is impossible (the critical point is the only preimage of its value)">∅</td>'; h += '</tr>'; continue; }
      for (let n = 1; n <= 10; n++) { const m = k === 0 ? PERM.find(q => q.id === 'per' + n) : PPM.find(q => q.preper.k === k && q.preper.n === n), g = G[`${k},${n}`];
        h += m ? `<td class="on" data-id="${m.id}" title="open ${k === 0 ? 'Per_' + n + '(0)' : 'PrePer_{' + k + ',' + n + '}'} (genus ${m.info.genus})">g ${m.info.genus}</td>` : `<td class="off" title="not built yet${g !== undefined ? '; genus ' + g + ' (' + (man.preperGenusSource || '') + ')' : ''}">${g !== undefined ? 'g ' + g : ''}</td>`; }
      h += '</tr>'; }
    box.innerHTML = h + `</table><div style="margin-top:4px;color:#777">gray: not built yet; genus from ${man.preperGenusSource || '?'}</div>`;
    box.querySelectorAll('td.on').forEach(td => td.onclick = () => { box.style.display = 'none'; choose(td.dataset.id); });
    b.onclick = e => { const r = b.getBoundingClientRect(); box.style.left = r.left + 'px'; box.style.display = box.style.display === 'block' ? 'none' : 'block'; e.stopPropagation(); };
    document.addEventListener('click', e => { if (!box.contains(e.target) && e.target !== b) box.style.display = 'none'; });
    $('models').appendChild(b); }
  // Merge_{a,b} (runs/2026-12-12-MERGE/pages): one menu button opening an (a, b) grid; built cells clickable, the rest show genus and tier
  for (const m of man.models) if (m.mg) PM.mergeRegister(m.family, m.mg);
  const MGM = man.models.filter(m => m.merge);
  if (MGM.length) { const b = document.createElement('button'); b.innerHTML = 'Merge<sub>a,b</sub> ▾'; b.id = 'b_mggrid'; b.title = 'merge curves: f^a(c₁) = f^b(c₂), first merge; choose (a, b)';
    const PHITWIN = { '0,4': '4,0', '2,4': '4,2', '0,5': '5,0', '3,4': '4,3', '2,5': '5,2' };   // owner 2026-12-12: Phi-twin cells link to the built side (W1-W3 pass for these pairs)
    const box = document.createElement('div'); box.id = 'mggrid'; box.className = 'ppgridlike'; document.body.appendChild(box); const G = man.mergeGenus || {};
    let h = '<div style="margin-bottom:4px"><b>Merge<sub>a,b</sub></b>: the critical orbits first meet at f<sup>a</sup>(c₁) = f<sup>b</sup>(c₂) (c₁ = 0 marked, c₂ = −2a/b). Click a highlighted cell.</div><table><tr><th>a \\ b</th>';
    for (let bb = 0; bb <= 8; bb++) h += `<th>${bb}</th>`; h += '</tr>';
    for (let aa = 0; aa <= 8; aa++) { h += `<tr><th>${aa}</th>`; for (let bb = 0; bb <= 8; bb++) { const m = MGM.find(q => q.merge.a === aa && q.merge.b === bb), g = G[`${aa},${bb}`];
        if (aa + bb > 8) { h += '<td class="off"></td>'; continue; }
        if (aa === 0 && bb === 0) { h += '<td class="off" title="c₁ = c₂: empty">∅</td>'; continue; }
        if (aa === 1 && bb === 1) { h += '<td class="off" title="(1,1) is empty">∅</td>'; continue; }
        if (aa === 1 && bb >= 2) { h += `<td class="off" title="(1,${bb}) = (0,${bb - 1}): f(c₁) = f^${bb}(c₂) forces f^${bb - 1}(c₂) = c₁">=(0,${bb - 1})</td>`; continue; }
        if (bb === 1 && aa >= 2) { h += `<td class="off" title="(${aa},1) = (${aa - 1},0)">=(${aa - 1},0)</td>`; continue; }
        const tw = !m && PHITWIN[`${aa},${bb}`], tm = tw && MGM.find(q => `${q.merge.a},${q.merge.b}` === tw), phiT = `Merge_{${aa},${bb}} ≅ Merge_{${tw}}: the same curve under the exact birational involution Φ (it swaps the roles of c₁ and c₂; checked W1–W3, cells/swap_*.json)`;
        if (tw) { h += tm ? `<td class="on twin" data-id="${tm.id}" title="${phiT}; opens Merge_{${tw}} (genus ${tm.info.genus})">≅(${tw})</td>` : `<td class="off" title="${phiT}; Merge_{${tw}} is not built yet">≅(${tw})</td>`; continue; }
        h += m ? `<td class="on" data-id="${m.id}" title="open Merge_{${aa},${bb}} (genus ${m.info.genus})">g ${m.info.genus}</td>` : `<td class="off" title="not built yet${g ? '; genus ' + g.genus + ' (' + g.tier + ')' : ''}">${g ? 'g ' + g.genus : ''}</td>`; }
      h += '</tr>'; }
    box.innerHTML = h + `</table><div style="margin-top:4px;color:#777">≅(b,a): the same curve as Merge<sub>b,a</sub> under the swap involution Φ (click to open it); =(…): the same relation; gray: not built yet; genus from ${man.mergeGenusSource || '?'}</div>`;
    box.querySelectorAll('td.on').forEach(td => td.onclick = () => { box.style.display = 'none'; choose(td.dataset.id); });
    b.onclick = e => { const r = b.getBoundingClientRect(); box.style.left = r.left + 'px'; box.style.display = box.style.display === 'block' ? 'none' : 'block'; e.stopPropagation(); };
    document.addEventListener('click', e => { if (!box.contains(e.target) && e.target !== b) box.style.display = 'none'; });
    $('models').appendChild(b); }
  for (const m of man.models) {
    if (m.preper || m.merge || /^per\d+$/.test(m.id) || m.kind === 'about') continue;
    const b = document.createElement('button'); b.innerHTML = m.short; b.id = 'b_' + m.id; b.title = m.titleText || m.id;
    if (m.placeholder) { b.disabled = true; b.title = m.placeholder; } else b.onclick = () => choose(m.id);
    $('models').appendChild(b);
  }
  if ($('b_mggrid')) $('models').prepend($('b_mggrid'));   // order (owner 2026-12-12): PrePer_{k,n}, Merge_{a,b}, Sym, R^2
  if ($('b_ppgrid')) $('models').prepend($('b_ppgrid'));
  function choose(id) {
    cur = man.models.find(m => m.id === id); if (!cur) return; if (window.SITENOTE) SITENOTE.show($('left'), id);   // accuracy note of this family, if it has one (js/notes.js)
    for (const m of man.models) { const el = $('b_' + m.id); if (el) el.classList.toggle('on', m.id === id); }
    if ($('b_ppgrid')) { const isPer = /^per\d+$/.test(cur.id); $('b_ppgrid').classList.toggle('on', !!cur.preper || isPer); $('b_ppgrid').innerHTML = cur.preper ? `PrePer<sub>${cur.preper.k},${cur.preper.n}</sub> ▾` : isPer ? `PrePer<sub>0,${cur.n}</sub> ▾` : 'PrePer<sub>k,n</sub> ▾';
      document.querySelectorAll('#ppgrid td.on').forEach(td => td.classList.toggle('cur', td.dataset.id === id)); }
    if ($('b_mggrid')) { $('b_mggrid').classList.toggle('on', !!cur.merge); $('b_mggrid').innerHTML = cur.merge ? `Merge<sub>${cur.merge.a},${cur.merge.b}</sub> ▾` : 'Merge<sub>a,b</sub> ▾';
      document.querySelectorAll('#mggrid td.on:not(.twin)').forEach(td => td.classList.toggle('cur', td.dataset.id === id)); }
    document.body.classList.toggle('about', cur.kind === 'about');
    if (cur.kind === 'about') { $('kind').textContent = ''; $('frame').src = cur.page + (cur.page.includes('?') ? '&' : '?') + 'v=20261222084500'; history.replaceState(null, '', location.pathname); $('status').textContent = 'Choose a curve above.'; return; }
    const I = cur.info || {};
    $('kind').textContent = ({ plane: 'parameter plane', torus: 'flat torus', hyperbolic: 'hyperbolic model' }[cur.kind] || '') +
      ` · genus ${I.genus} · ${I.centers} ${cur.merge ? 'centers (c₁ of period 3, 4)' : 'polynomial centers'} · ${I.punctures} punctures · ${I.circles == null ? 'real circles not computed' : I.circles + ' real circle' + (I.circles === 1 ? '' : 's')}` + (I.sheets ? ` · ${I.sheets} sheets over the y-line` : '');
    hideCard(); $('dover').style.display = 'none'; $('vin').style.display = 'none'; TREEP = null;
    $('frame').src = cur.page + (cur.page.includes('?') ? '&' : '?') + 'v=20261222084500'; history.replaceState(null, '', '#' + id);
    M = null; sel = null; DRAYS = []; RAYA = []; $('dhint').style.display = ''; dv.redraw();
    FACTS = cur.merge ? `Merge_{${cur.merge.a},${cur.merge.b}}: the orbits of c₁ = 0 → ∞ → 1 → … and c₂ = −2a/b first meet at f^${cur.merge.a}(c₁) = f^${cur.merge.b}(c₂) (the step before, the two points are swapped by the involution σ).\n${cur.titleText}: genus ${I.genus}, ${I.punctures} puncture${I.punctures === 1 ? '' : 's'}, ${I.centers} centers (c₁ of period 3 or 4), ${I.mis} Misiurewicz-type points (merge point fixed or on a 2-cycle).\n${I.tiling || ''}` : (cur.preper ? `Marked orbit ω = 0 → ∞ → 1 → … lands on a ${cur.preper.n}-cycle at w${cur.preper.k}; polynomials z² + c here are Misiurewicz (0 has preperiod ${cur.preper.k}, period ${cur.preper.n}).\n` : `Polynomials z² + c are labeled by the even numerator k of their characteristic angles k/(2^n − 1).\n`) + `${cur.titleText}: genus ${I.genus}, ${I.punctures} puncture${I.punctures === 1 ? '' : 's'}, ${I.centers} polynomial center${I.centers === 1 ? '' : 's'}, ${I.circles} real circle${I.circles === 1 ? '' : 's'}${I.sheets ? ', ' + I.sheets + ' sheets over the y-line' : ''}.\n${I.tiling || ''}`;
    $('status').textContent = FACTS + `\n${cur.kind === 'hyperbolic' ? 'The model loads in the left pane (tens of MB; the first load can take a while), then click a point.' : 'Click a parameter.'}`;
  }
  // ---- dynamical plane
  const opt = { mk: true, ml: true, orb: false, orbN: 60, omode: false, ok: 20, inv: false, tree: true, jhl: false, cloud: true }; let ORB0 = null, TREE = null;
  // log.md "Sphere rotation and g=0 fixes" (J2, J3): the attracting cycle of the free critical orbit, in double precision (20000 iterates, period <= 64).
  // If it is not the marked cycle, the pane colors its basin by phase (which cycle point is reached, at times = j - t mod p) with convergence-time
  // bands, so J is the boundary of the phase regions (before: one flat gray for period >= 2, J invisible). No cycle: the orbit cloud and a status note.
  let CYC = null;
  function findCycle(M) {
    let r; try { r = PM.attractingCycle(M, M.omega, 20000, 64); } catch (e) { return null; }
    if (r.cycle) { r.isMarked = M.marked.length > 0 && r.cycle.some(c => M.marked.some(a => PM.chord(c, a) < 1e-6)); let sep = 1;
      for (let i = 0; i < r.cycle.length; i++) for (let j = i + 1; j < r.cycle.length; j++) sep = Math.min(sep, PM.chord(r.cycle[i], r.cycle[j]));
      r.th = 1e-2*sep; r.shade = !r.isMarked && r.period <= 32; }
    else { r.cloud = PM.orbit(M, M.omega, 20000).slice(2000).filter(z => z !== null); }
    return r; }
  function cycText() {
    if (!CYC) return '';
    if (CYC.cycle) return CYC.isMarked ? '' : `\nattracting cycle of the critical orbit: period ${CYC.period}, |multiplier| ${CYC.mult.toExponential(2)} (double precision, ${CYC.N} iterates)` +
      (CYC.shade ? `; its basin is colored by phase (light shades; period 1: one gray with time bands), so J is the boundary of the colored regions` : '; period > 32: not colored');
    return `\nno attracting cycle found after ${CYC.N} iterates of the critical orbit (period <= 64); Lyapunov exponent of the orbit λ ≈ ${CYC.lyap.toFixed(3)}` +
      (CYC.lyap > 0.02 ? `: the Julia set is probably the whole sphere` + (cur.merge ? ` (both critical orbits merge, so this orbit decides: an attracting or parabolic cycle would attract it)` : ` (no attracting or parabolic cycle attracts this critical orbit)`) + `; black = undecided; the yellow dots are the critical orbit (${CYC.cloud ? CYC.cloud.length : 0} points)`
        : `: λ ≈ 0, possibly a parabolic cycle or very slow convergence (raise the iterates)`) + (CYC.repelling ? `; the orbit sits on a repelling ${CYC.repelling.period}-cycle` : ''); }
  // polynomial view (2026-11-10): w = T(z), T Moebius with T(a0) = 0, T(omega) = inf, scaled so that T f T^-1 =
  // (w^2 + B)/(C w^2 + 1) (= w^2 + c at a center, where omega is fixed). T = s T0, T0(a0) = 0, T0(a1) = 1, T0(omega) = inf.
  let TV = null;     // { T: z -> w, Ti: w -> z, mat: inverse as 2x2 }
  function polyView() {
    TV = null; if (!M) return;
    if (SVIEW) { TV = makeTV(SVIEW.T, SVIEW.Ti, [1, 0]); return; }
    if (!opt.inv || cur.preper || M.marked.length < 2) return;   // Merge maps: no marked cycle
    const T0 = PM.moebius3([M.marked[0], M.marked[1], M.omega], [[0, 0], [1, 0], null]), T0i = PM.moebius3([[0, 0], [1, 0], null], [M.marked[0], M.marked[1], M.omega]);
    const g0 = w => T0(PM.fz(M, T0i(w))), b0 = g0([0, 0]), aI = g0(null), g1 = g0([1, 0]);
    let A; if (aI === null) A = PM.csub(g1, b0); else { const C = PM.cdiv(PM.csub(g1, b0), PM.csub(aI, g1)); A = PM.cmul(aI, C); }
    const s = A, si = PM.cdiv([1, 0], s);
    const T = z => { const w = T0(z); return w === null ? null : PM.cmul(s, w); }, Ti = w => T0i(w === null ? null : PM.cmul(si, w));
    TV = makeTV(T, Ti, s);
  }
  let SVIEW = null;                                    // sphere coordinate (puncture explorer), overrides the polynomial view
  function makeTV(T, Ti, s) {
    // the inverse as a matrix for the shader: images of 0, 1, inf under Ti give (mA w + mB)/(mC w + mD)
    const z0 = Ti([0, 0]), z1 = Ti([1, 0]), zi = Ti(null), hv = z => z === null ? [[1, 0], [0, 0]] : [z, [1, 0]];
    // matrix with columns (zi-vector * a, z0-vector * b), a + b normalized so that column sum gives z1
    const P = hv(zi), Q = hv(z0), R = hv(z1), det = PM.csub(PM.cmul(P[0], Q[1]), PM.cmul(P[1], Q[0]));
    const a = PM.cdiv(PM.csub(PM.cmul(R[0], Q[1]), PM.cmul(R[1], Q[0])), det), b = PM.cdiv(PM.csub(PM.cmul(P[0], R[1]), PM.cmul(P[1], R[0])), det);
    return { T, Ti, s, m: [PM.cmul(P[0], a), PM.cmul(Q[0], b), PM.cmul(P[1], a), PM.cmul(Q[1], b)] };
  }
  const J = z => !TV ? z : TV.T(z);                                                       // plane point of z
  const SC = z => { const w = z === null ? (TV ? TV.T(null) : null) : J(z); return w === null ? (dv.rot ? dv.toScreen(null) : null) : dv.toScreen(w); };   // infinity is visible once the sphere is rotated
  const dv = new PlaneView($('dyn'), {
    ctr: [0, 0], upp: 0.01, maxIt: 500, delta: 1e-3, df64Allowed: () => true,
    setUniforms: (gl, U) => {
      if (!M) { gl.uniform1i(U('fam'), 1); gl.uniform1i(U('maxIt'), 0); return; }
      gl.uniform1i(U('fam'), 0); gl.uniform1i(U('invz'), TV ? 1 : 0); if (TV) { gl.uniform2f(U('mA'), ...TV.m[0]); gl.uniform2f(U('mB'), ...TV.m[1]); gl.uniform2f(U('mC'), ...TV.m[2]); gl.uniform2f(U('mD'), ...TV.m[3]); } GLSL.setPalette(gl, U, cur && cur.palette, cur && cur.flat);
      ['A', 'B', 'C', 'D', 'E', 'F'].forEach(k => gl.uniform2f(U('u' + k), M[k][0], M[k][1]));
      const mk = gl.isRecorder ? new Float64Array(24) : new Float32Array(24), mi = new Int32Array(12);   // df64 (glsl_df64.js): the recorder takes float64 values
      M.marked.forEach((a, j) => { if (a === null) mi[j] = 1; else { mk[2*j] = a[0]; mk[2*j + 1] = a[1]; } });
      gl.uniform2fv(U('uMk'), mk); gl.uniform1iv(U('uMkI'), mi); gl.uniform1i(U('nM'), M.marked.length);
      const cy = gl.isRecorder ? new Float64Array(64) : new Float32Array(64), ci = new Int32Array(32), C = CYC && CYC.shade ? CYC.cycle : [];   // log.md "Sphere rotation and g=0 fixes" (J2): the attracting cycle of the free critical orbit
      C.forEach((a, j) => { if (a === null) ci[j] = 1; else { cy[2*j] = a[0]; cy[2*j + 1] = a[1]; } });
      gl.uniform2fv(U('uCy'), cy); gl.uniform1iv(U('uCyI'), ci); gl.uniform1i(U('nCy'), C.length); gl.uniform1f(U('thCy'), CYC && CYC.shade ? CYC.th*dv.delta/1e-3 : 0); gl.uniform1i(U('jHL'), opt.jhl ? 1 : 0);
    },
    drawOverlay: (g, W, H) => {
      if (!M) { g.fillStyle = '#111'; g.fillRect(0, 0, W, H); return; }
      if (CYC && !CYC.cycle && opt.cloud && CYC.cloud) { g.fillStyle = 'rgba(255,214,90,.55)';   // J3: no attracting cycle: the critical orbit (its points spread over J)
        for (const z of CYC.cloud) { const s = SC(z); if (s && s[0] >= 0 && s[1] >= 0 && s[0] <= W && s[1] <= H) g.fillRect(s[0] - .5, s[1] - .5, 1.2, 1.2); } }
      if (opt.orb) {
        const o = PM.orbit(M, M.omega, opt.orbN); g.strokeStyle = 'rgba(255,230,80,.75)'; g.lineWidth = 1; g.beginPath(); let on = false;
        for (const z of o) { if (z === null) { on = false; continue; } const s = SC(z); if (!s) { on = false; continue; } if (on) g.lineTo(...s); else g.moveTo(...s); on = true; }
        g.stroke(); g.fillStyle = '#ffe650';
        for (const z of o) if (z) { const s = SC(z); if (s) g.fillRect(s[0] - 1.5, s[1] - 1.5, 3, 3); }
      }
      const RC = ['#ffe650', '#7cf', '#f9a', '#9f9', '#fc6', '#c9f', '#6ff', '#f66'];
      DRAYS.forEach((r, i) => { const col = RC[i % RC.length];
        g.beginPath(); r.pts.forEach((q, j) => { const s = SC(q); if (s) (j ? g.lineTo(...s) : g.moveTo(...s)); });
        g.strokeStyle = 'rgba(0,0,0,.7)'; g.lineWidth = 3.5; g.stroke(); g.strokeStyle = col; g.lineWidth = 1.8; g.stroke();
        const s = SC(r.landing) || [-99, -99]; g.beginPath(); g.arc(s[0], s[1], 4, 0, 2*Math.PI); g.fillStyle = col; g.fill();
        g.font = '600 12px system-ui'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(r.a.text, s[0] + 6, s[1] - 8); g.fillStyle = col; g.fillText(r.a.text, s[0] + 6, s[1] - 8); });
      if (opt.omode && ORB0) {                     // orbit mode: z0 -> z1 -> ... -> zk, straight segments
        const o = PM.orbit(M, ORB0, opt.ok); g.lineWidth = 1.6; let prev = null;
        o.forEach((z, i) => { const s = SC(z); if (!s) { prev = null; return; }
          if (prev) { g.beginPath(); g.moveTo(...prev); g.lineTo(...s); g.strokeStyle = 'rgba(0,0,0,.6)'; g.lineWidth = 3.2; g.stroke(); g.strokeStyle = '#ffffff'; g.lineWidth = 1.4; g.stroke(); }
          g.beginPath(); g.arc(s[0], s[1], i === 0 ? 4.5 : 2.6, 0, 2*Math.PI); g.fillStyle = i === 0 ? '#ff3b6b' : '#ffffff'; g.fill();
          if (opt.ml && (i === 0 || i === o.length - 1 || o.length <= 12)) { g.font = '600 11px system-ui'; g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText('z' + i, s[0] + 5, s[1] - 7); g.fillStyle = '#fff'; g.fillText('z' + i, s[0] + 5, s[1] - 7); }
          prev = s; });
      }
      if (opt.tree && TREE) {                    // Hubbard tree of the clicked center, moved into this chart
        for (const arc of TREE) { g.beginPath(); let on = false, last = null;
          for (const z of arc) { const s = SC(z); if (!s || (last && Math.hypot(s[0] - last[0], s[1] - last[1]) > W)) { on = false; last = s; continue; }
            if (on) g.lineTo(...s); else g.moveTo(...s); on = true; last = s; }
          g.strokeStyle = 'rgba(0,0,0,.8)'; g.lineWidth = 4; g.stroke(); g.strokeStyle = '#ffffff'; g.lineWidth = 2; g.stroke(); }
      }
      g.font = '600 12px system-ui'; g.textBaseline = 'middle';
      const dot = (z, fill, lab) => { const s = SC(z); if (!s) return; if (s[0] < -20 || s[1] < -20 || s[0] > W + 20 || s[1] > H + 20) return;
        g.beginPath(); g.arc(s[0], s[1], 5, 0, 2*Math.PI); g.fillStyle = fill; g.fill(); g.strokeStyle = '#141414'; g.lineWidth = 1.2; g.stroke();
        if (opt.ml && lab) { g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.85)'; g.strokeText(lab, s[0] + 8, s[1]); g.fillStyle = fill; g.fillText(lab, s[0] + 8, s[1]); } };
      if (opt.mk) M.marked.forEach((a, j) => { if (a || opt.inv) dot(a, '#ffffff', cur.preper ? 'w' + (cur.preper.k + j) : 'a' + j); });
      if (opt.mk && M.tail) M.tail.forEach((a, j) => { if (a) dot(a, '#b0b0b0', 'w' + j); });
      dot(M.omega, '#ffe650', cur.preper ? 'ω′' : 'ω');
    },
    onPick: p => {
      if (!M) return; if (!isFinite(p[0]) || !isFinite(p[1])) p = null; p = TV ? (TV.Ti(p) || [1e300, 0]) : (p || [1e300, 0]); if (opt.omode) { ORB0 = p; dv.redraw(); }
      const f = PM.fate(M, p, dv.maxIt, dv.delta, 1e-7);
      $('status').textContent = statusText() + `\nclicked z = ${PM.fmt(p)}: ${cur.preper ? PM.fateText(f).replace('captured by the marked cycle', 'attracted to the landing cycle') : PM.fateText(f)}`;
    } });
  function fit() {
    if (!M) return; if (SVIEW) { const [W0, H0] = dv.size(); dv.ctr = [0, 0]; dv.upp = 7/Math.max(50, Math.min(W0, H0)); dv.redraw(); return; }
    if (!M) return; const pts = M.marked.concat([M.omega, [0, 0]], M.marked.length ? [] : [[1, 0]], CYC && CYC.cycle ? CYC.cycle : []).map(J).map(a => a && dv.rot ? dv.toW(a) : a).filter(a => a && PM.cabs(a) < 1e3);   // Merge: no marked cycle, so 0, 1 and the attracting cycle set the window
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const z of pts) { x0 = Math.min(x0, z[0]); x1 = Math.max(x1, z[0]); y0 = Math.min(y0, z[1]); y1 = Math.max(y1, z[1]); }
    const [W, H] = dv.size(), span = Math.max(x1 - x0, y1 - y0, 1.5)*1.8;
    dv.ctr = [(x0 + x1)/2, (y0 + y1)/2]; dv.upp = span/Math.max(50, Math.min(W, H)); dv.redraw();
  }
  function ppRho(M) { let r = [1, 0]; for (const z of M.marked) { if (!z) return [NaN, NaN]; const z2 = PM.cmul(z, z), d = PM.csub(PM.cdiv([-M.b[0], -M.b[1]], z2), PM.cdiv([2*M.a[0], 2*M.a[1]], PM.cmul(z2, z))); r = PM.cmul(r, d); } return r; }   // landing multiplier, f'(z) = -b/z^2 - 2a/z^3
  function statusText() {
    if (!M) return '';
    const par = cur.kind === 'slice' ? `a = ${PM.fmt(M.a, 12)}   b = ${PM.fmt(M.b, 12)}` + (sel.slice ? `   (on ${sel.slice.per ? 'Per_' + sel.slice.n + '(0)' : 'PrePer_{' + sel.slice.k + ',' + sel.slice.n + '}'}: marked = ${sel.slice.per ? 'the periodic orbit of ω' : 'the landing cycle'})` : (M.sliceNote ? `\n${M.sliceNote}` : '')) : (cur.preper || cur.merge) && cur.kind === 'hyperbolic' && sel.x && sel.y ? `chart y = ${PM.fmt(sel.y)}   x = ${PM.fmt(sel.x)}   a = ${PM.fmt(M.a)}   b = ${PM.fmt(M.b)}` : (cur.kind !== 'plane') && sel.x && sel.y ? `x = a${M.n - 1} = ${PM.fmt(sel.x)}   y = a3 = ${PM.fmt(sel.y)}${sel.p ? '   (' + cur.param + ' = ' + PM.fmt(sel.p) + ')' : ''}` : `${cur.param} = ${PM.fmt(sel.p)}`;
    const f = PM.fate(M, M.omega, dv.maxIt, dv.delta, 1e-7);
    let comp = '';
    if (f.kind === 'capture' && cur.preper) comp = `in a landing disc: the free critical point ω′ is attracted to the landing cycle w${cur.preper.k} … (phase ${f.phase})`;
    PREP = null;
    if (cur.family === 'sym') comp = f.kind === 'capture' ? `the critical points ±1 are attracted to the fixed point ∞ (time ${f.t}); as in PrePer_{2,1} at t = k², the landing region` : f.kind === 'cycle' ? `the critical points ±1 are attracted to a cycle of period ${f.period} (by the symmetry z ↦ −z, −1 follows the orbit of 1 up to sign)` : 'undecided: bifurcation locus (or beyond the iteration count)';
    else if (f.kind === 'capture' && !cur.preper && cur.kind !== 'hyperbolic' && sel.p) { const C = PM.captureCentre(cur.family, cur.n, sel.p, f);
      if (C && C.preperiod >= 2 && man.models.some(q => q.id === `pp${C.preperiod}${cur.n}`)) PREP = { k: C.preperiod, n: cur.n, center: C.center };   // addendum (ab) (3)
      comp = C ? `capture component: at its center (${cur.param} = ${PM.fmt(C.center, 6)}) ${C.preperiod === 0 ? 'the free critical point IS a' + C.j : 'the free critical point lands on a' + C.j + ' after ' + C.preperiod + ' step' + (C.preperiod === 1 ? '' : 's')}: preperiod ${C.preperiod}, period ${cur.n} (phase ${C.phase})`
               : `captured (phase ${f.phase}); center not found by Newton from here`; }
    else if (f.kind === 'capture' && !cur.preper) comp = `captured by the marked cycle (phase ${f.phase})`;
    if (f.kind === 'capture' && cur.family === 'quad') comp = 'escapes to ∞ (outside the Mandelbrot set)';
    else if (f.kind === 'cycle') comp = f.period === 1 ? 'hyperbolic component with an attracting fixed point (polynomial-like: the free critical point is attracted to a fixed point)' : `hyperbolic component of period ${f.period} (the free critical point is attracted to a ${f.period}-cycle)`;
    else if (f.kind !== 'capture') comp = 'undecided: bifurcation locus (or beyond the iteration count)';
    if (cur.merge) comp = CYC && CYC.cycle ? `the merged critical orbit (c₁ = 0 and c₂ = −2a/b) is attracted to a ${CYC.period}-cycle` : 'the merged critical orbit is not attracted to any cycle found (see below)';   // (captures keep their text above: this else used to overwrite them)
    if (cur.merge) PREP = null;
    VIEWM = cur.merge ? 0 : (cur.family === 'sym' || cur.family === 'slice') ? 0 : cur.preper ? (f.kind === 'cycle' && f.period <= 9 ? f.period : f.kind === 'capture' && cur.n <= 9 ? cur.n : 0) : (f.kind === 'cycle' && f.period <= 9 ? f.period : 0);   // addendum (ab) (2)   // 9: Per_9 wired in 2026-11-12
    $('vin').style.display = VIEWM || PREP ? '' : 'none';
    if (PREP) $('vin').textContent = `View this center in PrePer_{${PREP.k},${PREP.n}} (the other critical point marked)  (v)`;
    else if (VIEWM && cur.preper) $('vin').textContent = `View this component's center in Per_${VIEWM} (the other critical point marked)  (v)`;
    else if (VIEWM) $('vin').textContent = VIEWM === cur.n ? `View the involution image in Per_${VIEWM}  (v)` : `View this component's center in Per_${VIEWM}  (v)`;
    return `${cur.titleText}${sel.label ? '  ·  ' + sel.label : ''}   ${par}\n` +
      `f(z) = ((${PM.fmt(M.A, 5)}) z² + (${PM.fmt(M.B, 5)}) z + (${PM.fmt(M.C, 5)})) / ((${PM.fmt(M.D, 5)}) z² + (${PM.fmt(M.E, 5)}) z + (${PM.fmt(M.F, 5)}))\n` +
      (cur.preper ? `landing cycle: ${M.marked.map((a, j) => 'w' + (cur.preper.k + j) + ' = ' + PM.fmt(a, 5)).join(',  ')}   (closes to ${PM.closure(M).toExponential(1)});  ρ = ${PM.fmt(ppRho(M), 5)}`
        + `\ntail: ${M.tail.map((a, j) => 'w' + j + ' = ' + PM.fmt(a, 5)).join(',  ')}\n`
      : cur.merge ? `marked cycle: none (Merge_{${cur.merge.a},${cur.merge.b}}: no critical point is marked periodic)\n` : `marked cycle: ${M.marked.map((a, j) => 'a' + j + ' = ' + PM.fmt(a, 5)).join(',  ')}   (closes to ${PM.closure(M).toExponential(1)})\n`) +
      (sel.amb ? `NOTE: two sheets of the curve are close here (nearest / second-nearest root distance from the chart value = ${sel.amb.toFixed(2)}); the sheet shown is the nearest one and may not be the one of the picture.\n` : '') +
      (sel.raw ? `NOTE: x here is the disk viewer's own chart value, not re-solved on the curve (the re-solve did not converge, or moved x by more than the guard allows); the map may not be on the curve at all: check "closes to" above.\n` : '') +
      `free critical point ${cur.preper ? 'ω′' : 'ω'} = ${PM.fmt(M.omega, 6)}: ${comp}   |   iterates ${dv.maxIt}, δ ${dv.delta.toExponential(0)}` + cycText();
  }
  // ---- Per_1: the clicked hyperbolic component (REGISTRATION addendum 2026-11-12 (s)): its center, the two parameter rays landing at its root, and a
  // button to its center with Hubbard tree and polynomial card. Angles: poly_info (period <= 9) or the tables poly/centres_p{10..14}.json.
  let COMP = null; const CENT = {};
  function loadCen(m) { if (m < 10 || m > 14) return Promise.resolve(null); if (!CENT[m]) CENT[m] = fetch(`poly/centres_p${m}.json`).then(r => r.ok ? r.json() : null).catch(() => null); return CENT[m]; }
  async function compInfo() {
    $('cen').style.display = 'none'; COMP = null; if (!M || !cur || cur.family !== 'quad' || !sel.p) return;
    const Mc = M, f = PM.fate(M, M.omega, dv.maxIt, dv.delta, 1e-7); if (f.kind !== 'cycle') return; const m = f.period;
    const C = PM.cycleCentre('quad', 1, { p: sel.p }, m);
    if (!C || !C.p) { $('status').textContent += `\ncomponent of period ${m}: center not found from here (click nearer its middle)`; return; }
    const c0 = C.p, Q = 2**m - 1; let ent = null, why = '';
    if (m === 1) ent = { ks: [0, 0], label: 0, c: [0, 0] };
    else if (m <= 9) { const D = await loadPoly(m); if (D) { let bd = Infinity; for (const P of D) { const d = Math.hypot(P.c[0] - c0[0], P.c[1] - c0[1]); if (d < bd) { bd = d; ent = P; } } if (!(bd < 1e-8)) { ent = null; why = `no tabulated center within 1e-8 (nearest ${bd.toExponential(1)})`; } } else why = 'table not available'; }
    else if (m <= 14) { const T = await loadCen(m); if (T) { let bd = Infinity, bi = -1; for (let i = 0; i < T.length; i += 4) { const d = Math.hypot(T[i + 2] - c0[0], T[i + 3] - c0[1]); if (d < bd) { bd = d; bi = i; } }
        if (bd < 1e-8) ent = { ks: [T[bi], T[bi + 1]], label: T[bi] % 2 === 0 ? T[bi] : T[bi + 1], c: [T[bi + 2], T[bi + 3]] }; else why = `no tabulated center within 1e-8 (nearest ${bd.toExponential(1)})`; } else why = 'table not available'; }
    else why = 'angles are tabulated up to period 14 only';
    if (M !== Mc) return;
    let t = `\ncomponent of period ${m}: center c = ${PM.fmt(c0, 12)}`;
    if (ent && m >= 2) { t += `; parameter rays landing at its root: ${ent.ks[0]}/${Q} and ${ent.ks[1]}/${Q}`; try { t += `\n  angled internal address: ${ADDR.fmt(ent.address && ent.angled ? { address: ent.address, angled: ent.angled } : ADDR.of(m, ent.ks[0]))}`; } catch (e) {}
      for (const u of ent.tuning || []) { const Qd = 2**u.d - 1, Qm = 2**u.inner_period - 1; t += `\n  tuning: (${u.base_ks[0]}/${Qd}, ${u.base_ks[1]}/${Qd})${u.base_name ? ' ' + u.base_name : ''} ⊥ (${u.inner_ks[0]}/${Qm}, ${u.inner_ks[1]}/${Qm})${u.inner_name ? ' ' + u.inner_name : ''}`; } }
    else if (m >= 2) t += `; root rays: ${why}`;
    $('status').textContent += t; COMP = { m, c: c0, ent };
    try { $('frame').contentWindow.postMessage({ e96: 'compRays', n: m, ks: ent && m >= 2 ? ent.ks : null, c: c0 }, '*'); } catch (e) {}
    $('cen').textContent = `Go to this component's center${m >= 2 && m <= 9 && ent ? ': Hubbard tree and polynomial card' : ''}  (h)`; $('cen').style.display = '';
  }
  function goCenter() {
    if (!COMP) return; const { m, c, ent } = COMP, Q = 2**m - 1; let marker = null;
    if (ent && m >= 2) marker = { kind: 'centre', label: String(ent.label), n: m, ks: ent.ks, title: `center ${ent.label} of period ${m} (angles ${ent.ks[0]}/${Q}, ${ent.ks[1]}/${Q})`,
      lines: [`z^2 + c,  c = ${ent.c_str ? ent.c_str[0] + (ent.c_str[1].startsWith('-') ? ' - ' : ' + ') + ent.c_str[1].replace('-', '') + 'i' : PM.fmt(c, 14)}`, `angles ${ent.ks[0]}/${Q}, ${ent.ks[1]}/${Q}`]
        .concat(ent.kneading ? [`kneading ${ent.kneading}`, `internal address ${ent.address.join(' -> ')}`] : [])
        .concat([(e => `core entropy h = ${e.h.toFixed(6)} = log ${e.lambda.toFixed(6)}`)(ENT.core(ent.ks[0], Q))])
        .concat((ent.tuning || []).map(u => `TUNING: (${u.base_ks[0]}/${2**u.d - 1}, ${u.base_ks[1]}/${2**u.d - 1})${u.base_name ? ' ' + u.base_name : ''} ⊥ (${u.inner_ks[0]}/${2**u.inner_period - 1}, ${u.inner_ks[1]}/${2**u.inner_period - 1})${u.inner_name ? ' ' + u.inner_name : ''}`)) };
    handleParam({ e96: 'param', p: c, marker, label: `center of the period-${m} component` });
    try { $('frame').contentWindow.postMessage({ e96: 'compRays', n: m, ks: ent && m >= 2 ? ent.ks : null, c, go: true }, '*'); } catch (e) {}
  }
  $('cen').onclick = goCenter;
  window.E96TEST_M = () => M && { marked: M.marked, omega: M.omega, scale: M.scale, A: M.A, D: M.D, E: M.E, maxIt: dv.maxIt, delta: dv.delta, fate: PM.fate(M, M.omega, dv.maxIt, dv.delta, 1e-7) };
  window.E96TEST_coef = () => M && { A: M.A, B: M.B, C: M.C, D: M.D, E: M.E, F: M.F, a: M.a, b: M.b, model: cur && cur.id };   // MERGE addendum X test hook
  window.E96TEST_tree = () => TREE ? (TREE.arcs ? TREE.arcs.length : (TREE.length !== undefined ? TREE.length : 'set')) : 0;
  window.addEventListener('keydown', e => { if (e.key === 'h' && COMP && e.target.tagName !== 'INPUT' && e.target.tagName !== 'SELECT' && !e.metaKey && !e.ctrlKey) { e.preventDefault(); goCenter(); } });
  window.addEventListener('message', ev => { if (ev.data && ev.data.e96 === 'key' && ev.data.key === 'h') goCenter(); });
  // ---- "View in Per_m" (REGISTRATION addendum 2026-11-10 (c)): the center of the clicked component, as a point of Per_m (m = period of omega's cycle)
  let VIEWM = 0, VSEND = null;
  function viewPrePer() {         // addendum (ab) (3): Per_n capture center -> PrePer_{k,n} (marking swapped)
    const P = PREP, from = cur.titleText, Mc = PM.mapFrom(cur.family, cur.n, { p: P.center }), R = Mc && PM.remarkAB(Mc), id = `pp${P.k}${P.n}`;
    if (!R) { $('status').textContent += '\nView in PrePer: re-marking failed'; return; }
    const p = PM.ppParam(id, R.a, R.b); if (!p || !isFinite(p[0] + p[1])) { $('status').textContent += '\nView in PrePer: the point is at ∞ of that chart'; return; }
    const label = `≅ ${from.replace('(0)', '')} capture center`; choose(id);
    handleParam({ e96: 'param', label, keepCard: true, p }); $('status').textContent += `\nThe same rational map: the capture center clicked in ${from} (there: ${PM.fmt(P.center, 8)}), now with the free critical point marked (a = ${PM.fmt(R.a, 8)}, b = ${PM.fmt(R.b, 8)}).`;
    clearInterval(VSEND && VSEND.t); let tries = 0;
    const post = () => { tries++; if (tries > 150) { clearInterval(VSEND.t); VSEND = null; return; } try { $('frame').contentWindow.postMessage({ e96: 'mark', label, go: true, p, model: id }, '*'); } catch (e) {} };
    VSEND = { label, t: setInterval(post, 1200) }; post();
  }
  // (a, b) in the site chart (marked critical point 0 -> inf -> 1) -> the point of a PrePer page (moved from the slice handler, addendum (ak); MERGE addendum X)
  function placePP(id, tgt, a, b) { let msg = null, note = '';
      if (tgt.kind === 'plane') { const p = PM.ppParam(id, a, b); if (p && isFinite(p[0] + p[1])) msg = { p }; }
      else if (id === 'pp33') { const s = PM.cadd(a, b), v = PM.csub(PM.cscale(PM.cmul(s, a), 2), PM.cadd(PM.cadd(PM.cscale(PM.cmul(s, s), 2), PM.cscale(s, 5)), [2, 0])), L = PM.pp33Locate(s, v); if (L) msg = { p: L.u }; }
      else if (id === 'pp52') { const s = PM.cdiv(PM.cadd(b, [1, 0]), a), s1 = PM.cadd(s, [1, 0]), q = PM.cmul(PM.cmul(s1, PM.cadd(PM.cscale(s, 3), [2, 0])), PM.cadd(PM.cadd(PM.cscale(PM.cmul(s, s), 2), PM.cscale(s, 2)), [1, 0])),
          num = PM.cadd(PM.cadd(PM.cadd(PM.cscale(PM.cmul(PM.cmul(s, s), s), 7), PM.cscale(PM.cmul(s, s), 9)), PM.cscale(s, 5)), [1, 0]), v = PM.cdiv(PM.csub(PM.cscale(PM.cmul(a, q), 2), num), s1), L = PM.pp52Locate(s, v); if (L) msg = { p: L.u }; }
      else if (tgt.kind === 'hyperbolic') { const s = PM.cadd(a, b), s1 = PM.cadd(s, [1, 0]); let y = s, x = null;
        if (id === 'pp24') x = PM.cmul(PM.cmul(s1, s1), a); else if (id === 'pp25') x = PM.cmul(PM.cmul(PM.cmul(s, s1), s1), a); else if (id === 'pp34') x = PM.cmul(PM.cmul(s, PM.cadd(PM.cadd(PM.cscale(PM.cmul(s, s), 2), PM.cscale(s, 4)), [1, 0])), a);
        else if (id === 'pp43') x = PM.cmul(PM.cmul(s, s1), a); else if (id === 'pp62') { y = PM.cdiv([1, 0], PM.csub(s, [1.5, 0])); const y2 = PM.cmul(y, y), y6 = PM.cmul(PM.cmul(y2, y2), y2), q = PM.cadd(PM.cadd(PM.cmul(s, s), PM.cscale(s, 4)), [1, 0]); x = PM.cscale(PM.cmul(PM.cmul(PM.cmul(PM.cmul(PM.cmul(s, s1), s1), q), a), y6), 64); } else if (id === 'pp61') { y = PM.cdiv([1, 0], PM.csub(s, [1.5, 0])); const y2 = PM.cmul(y, y), y6 = PM.cmul(PM.cmul(y2, y2), y2), s2 = PM.cmul(s1, s1); x = PM.cscale(PM.cmul(PM.cmul(PM.cmul(s, PM.cmul(s2, s2)), a), y6), 64); } else if (id === 'pp51') { y = PM.cdiv([1, 0], PM.csub(s, [1, 0])); const y2 = PM.cmul(y, y); x = PM.cmul(PM.cmul(PM.cmul(PM.cmul(s, s1), s1), a), PM.cmul(y2, y2)); }
        if (x) { msg = { x, y, ab: [a, b] }; note = ' (the disk page shows the map; locating it in the disk is not available on these pages yet)'; } } 
    return { msg, note }; }
  // ---- MERGE addendum X: "Also on …" on marker cards: the same PCF map on every other curve page (Per_n, PrePer_{k,n}, Merge_{a,b})
  function targetMsg(t) {          // -> { msg, note } on page t.id, or { msg: null, note: why }
    const tgt = man.models.find(m => m.id === t.id); if (!tgt) return { msg: null, note: 'no page' };
    if (t.kind === 'per') { const T = PM.transfer(t.Mt, t.n); if (!T) return { msg: null, note: 'transfer failed' };
      if (tgt.kind === 'plane') return { msg: T.p ? { p: T.p } : null, note: '' }; if (tgt.kind === 'torus') { const L = PM.torusLocate(T.x, T.y); return { msg: L ? { p: L.u } : null, note: '' }; }
      return { msg: { x: T.x, y: T.y }, note: '' }; }
    if (t.kind === 'pp') return placePP(t.id, tgt, t.ab[0], t.ab[1]);
    if (tgt.kind === 'hyperbolic' && t.box) return { msg: null, note: 'a lower merge relation also holds here (not decided on disk pages)' };
    return PM.mergePlace(t.id, tgt.kind, t.ab[0], t.ab[1]); }
  function targetName(t) { const tgt = man.models.find(m => m.id === t.id); return tgt ? tgt.titleText : t.id; }
  function goToPage(id, label, msg, note, from) {
    const tgt = man.models.find(m => m.id === id); choose(id); handleParam(Object.assign({ e96: 'param', label, keepCard: true }, msg)); $('status').textContent += `\n${from}` + (note || '');
    clearInterval(VSEND && VSEND.t); let tries = 0; if (tgt && tgt.kind === 'hyperbolic' && tgt.merge) { VSEND = null; return; }   // Merge disk pages take no 'mark'
    const post = () => { tries++; if (tries > 150) { clearInterval(VSEND.t); VSEND = null; return; } try { $('frame').contentWindow.postMessage(Object.assign({ e96: 'mark', label, go: true, model: id }, msg), '*'); } catch (e) {} };
    VSEND = { label, t: setInterval(post, 1200) }; post(); }
  function addAlso(mk) {
    if (!cur || mk.kind === 'puncture' || /^limit point/.test(mk.title || '')) return;
    let Mm = null; try { Mm = mk.ab && cur.merge ? PM.mapFrom(cur.family, cur.n, { p: mk.p, ab: mk.ab }) : mk.p ? PM.mapFrom(cur.kind === 'hyperbolic' && !cur.preper && !cur.merge ? 'cor' : cur.family, cur.n, { p: mk.p }) : M; } catch (e) { Mm = null; }
    if (!Mm) return; let T = []; try { T = PM.crossTargets(Mm, man.models, cur.id); } catch (e) { T = []; } if (!T.length) return;
    const row = document.createElement('div'); row.style.cssText = 'width:100%;margin-top:4px'; row.className = 'alsoon'; row.textContent = 'Also on: '; const miss = [];
    const done = {}; for (const t of T) { if (done[t.id]) continue; let R = null; try { R = targetMsg(t); } catch (e) { R = { msg: null, note: e.message }; } const nm = targetName(t);
      if (!R.msg || (R.msg.p && !isFinite(R.msg.p[0] + R.msg.p[1]))) { miss.push(`${nm}: ${R.note || (R.msg ? 'at ∞ of that chart' : 'not placed')}`); continue; } done[t.id] = 1; miss.splice(0, miss.length, ...miss.filter(x => !x.startsWith(nm + ':')));
      const b = document.createElement('button'); b.className = 'sm'; b.textContent = nm; b.title = `the same rational map on ${nm}` + (t.kind === 'mg' && t.o ? ' (the two critical points swap roles)' : '');
      b.onclick = () => goToPage(t.id, `≅ ${cur.titleText} ${mk.label || ''}`.trim(), R.msg, R.note, `The same rational map as ${mk.title} on ${cur.titleText}.`); row.appendChild(b); }
    if (miss.length) { const sp = document.createElement('div'); sp.className = 'sub'; sp.textContent = 'not offered: ' + miss.join('; '); row.appendChild(sp); }
    if (row.querySelector('button') || miss.length) { $('dcb').appendChild(row); $('dcard').style.display = 'block'; } }
  // ---- addendum (ak): "Open in …" from the real slice: the clicked real map (a, b) on the curve's own page
  window.addEventListener('message', ev => { const d = ev.data; if (!d || d.e96 !== 'slicego') return; const a = [d.a, 0], b = [d.b, 0], tgt = man.models.find(m => m.id === d.id); if (!tgt) return;
    const label = `≅ ℝ² slice point a = ${d.a.toPrecision(8)}, b = ${d.b.toPrecision(8)}`; let msg = null, note = '';
    if (!d.per) { const R = /^mg/.test(d.id) ? PM.mergePlace(d.id, tgt.kind, a, b) : placePP(d.id, tgt, a, b); msg = R.msg; note = R.note || ''; }
    else {   // Per_n: the periodic critical point omega = 0 becomes the marked one (PM.transfer, as "View in Per_m")
      const Mt = { n: d.n, A: [1, 0], B: b, C: a, D: [1, 0], E: [0, 0], F: [0, 0], a, b, omega: [0, 0], marked: [PM.cdiv(PM.cscale(a, -2), b)] }, T = PM.transfer(Mt, d.n);
      if (T) msg = tgt.kind === 'plane' ? { p: T.p } : tgt.kind === 'torus' ? (L => L ? { p: L.u } : null)(PM.torusLocate(T.x, T.y)) : { x: T.x, y: T.y }; }
    if (!msg) { $('status').textContent += `\nOpen in ${tgt.titleText}: this point could not be placed in that page's chart`; return; }
    choose(d.id); handleParam(Object.assign({ e96: 'param', label, keepCard: true }, msg)); $('status').textContent += `\nThe real map clicked on the ℝ² slice (a = ${d.a}, b = ${d.b}).` + note;
    clearInterval(VSEND && VSEND.t); let tries = 0;
    const post = () => { tries++; if (tries > 150) { clearInterval(VSEND.t); VSEND = null; return; } try { $('frame').contentWindow.postMessage(Object.assign({ e96: 'mark', label, go: true, model: d.id }, msg), '*'); } catch (e) {} };
    VSEND = { label, t: setInterval(post, 1200) }; post(); });
  // PrePer pages: transfer's a0 must be the old marked critical point omega = w_0 (the tail's first point), not the landing-cycle point
  function viewM() {
    if (PREP && cur && !cur.preper) { viewPrePer(); return; }
    if (!M || !VIEWM || !cur) return; const m = VIEWM, n0 = cur.n, from = cur.titleText, hyp = cur.kind === 'hyperbolic', fromPre = !!cur.preper;
    const C = PM.cycleCentre(hyp ? 'cor' : cur.family, n0, hyp ? { x: sel.x, y: sel.y } : { p: sel.p }, m);
    if (!C) { $('status').textContent += `\nView in Per_${m}: the center of this component was not found from here (click nearer its middle).`; return; }
    const T = PM.transfer(fromPre ? Object.assign({}, C.M, { marked: [C.M.tail[0]].concat(C.M.marked.slice(1)) }) : C.M, m); if (!T) { $('status').textContent += `\nView in Per_${m}: transfer failed.`; return; }
    const label = `≅ ${from.replace('(0)', '')}${sel.label ? ' ' + sel.label : ''}`;
    if (T.n !== n0 || fromPre) choose('per' + T.n);
    let msg;
    if (cur.kind === 'plane') msg = { p: T.p };
    else if (cur.kind === 'torus') { const L = PM.torusLocate(T.x, T.y); if (!L) { $('status').textContent += '\ntorus point not found'; return; } msg = { p: L.u }; }
    else msg = { x: T.x, y: T.y };
    const note = `${m === n0 && !fromPre ? 'Involution image' : 'The same rational map'}: center of the component clicked in ${from}` +
      (C.p ? ` (there: ${PM.fmt(C.p, 8)})` : ` (there: x = ${PM.fmt(C.x, 8)}, y = ${PM.fmt(C.y, 8)})`) + `, now with the other critical cycle marked.`;
    handleParam(Object.assign({ e96: 'param', label, keepCard: true }, msg)); $('status').textContent += '\n' + note;
    clearInterval(VSEND && VSEND.t); let tries = 0;
    const post = () => { tries++; if (tries > 150) { clearInterval(VSEND.t); VSEND = null; return; }
      try { $('frame').contentWindow.postMessage(Object.assign({ e96: 'mark', label, go: true, model: cur.id }, msg), '*'); } catch (e) {} };
    VSEND = { label, t: setInterval(post, 1200) }; post();
  }
  window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'markDone' && VSEND && d.label === VSEND.label) { clearInterval(VSEND.t); VSEND = null;
    if (!d.ok) $('status').textContent += `\nnot located in the disk (best chart residual ${d.res != null ? d.res.toExponential(1) : '?'})`; } });
  // hotkeys for the toggles (2026-11-10). Dynamical pane (focus here): t tree, i polynomial view, b bands, l labels, k marked cycle, +/- iterates.
  // Parameter-pane toggles typed here are forwarded to the pane: r real circles, g G_n edges, e violet arrows, p period colors.
  const DKEY = { t: 'dtree', i: 'dinv', o: 'dorb', w: 'dbands', l: 'dml', k: 'dmk', j: 'djhl' };   // j = Highlight J_f (owner 2026-12-12; j was an alias of b in the parameter pane)   // o = critical orbit, w = escape-time bands (2026-11-13; o was bands)
  function dynKey(key) {
    if (DKEY[key]) { const el = $(DKEY[key]); el.checked = !el.checked; el.dispatchEvent(new Event('change')); return true; }
    if (key === '+' || key === '=' || key === '-') { const el = $('dit'); el.value = Math.max(+el.min, Math.min(+el.max, +el.value + (key === '-' ? -1 : 1)*100)); el.dispatchEvent(new Event('input')); return true; }
    return false;
  }
  window.addEventListener('keydown', e => { if (e.target.tagName === 'INPUT' && e.target.type !== 'checkbox' && e.target.type !== 'range' || e.target.tagName === 'SELECT' || e.metaKey || e.ctrlKey || e.altKey) return;
    if (dynKey(e.key)) { e.preventDefault(); return; }
    if ('rgepabGfyn'.includes(e.key) && e.key.length === 1) { try { $('frame').contentWindow.postMessage({ e96: 'key', key: e.key }, '*'); } catch (err) {} } });
  let overDyn = false; $('right').addEventListener('mouseenter', () => { overDyn = true; }); $('right').addEventListener('mouseleave', () => { overDyn = false; });
  function key3d() { if (overDyn) { const el = $('dr3d'); el.checked = !el.checked; el.dispatchEvent(new Event('change')); } else { try { $('frame').contentWindow.postMessage({ e96: 'sph3d' }, '*'); } catch (err) {} } }   // 's': 3D sphere on/off for the pane under the mouse (owner 2026-12-12)
  window.addEventListener('keydown', e => { if (e.key === 's' && !(e.target.tagName === 'INPUT' && e.target.type !== 'checkbox' && e.target.type !== 'range') && e.target.tagName !== 'SELECT' && !e.metaKey && !e.ctrlKey && !e.altKey) { e.preventDefault(); key3d(); } });
  window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'key' && (d.key === 't' || d.key === 'i' || d.key === 'o' || d.key === 'j')) dynKey(d.key); if (d && d.e96 === 'key' && d.key === 's') key3d(); });
  $('vin').onclick = viewM;
  window.addEventListener('keydown', e => { if (e.key === 'v' && e.target.tagName !== 'INPUT' && e.target.tagName !== 'SELECT') { e.preventDefault(); viewM(); } });
  // curve navigation hotkeys (owner 2026-12-13): 1..9 -> Per_n; P k n -> PrePer_{k,n}; M a b -> Merge_{a,b}; [ ] previous / next curve in the family; ? hotkey list
  const navHint = document.createElement('div'); navHint.id = 'navhint';
  navHint.style.cssText = 'position:absolute;left:50%;top:44px;transform:translateX(-50%);z-index:30;background:rgba(43,43,43,.92);color:#fff;font:13px system-ui;padding:3px 10px;border-radius:5px;display:none;pointer-events:none';
  document.body.appendChild(navHint); let navBuf = null, navT = null;
  const navShow = (t, ms) => { navHint.innerHTML = t; navHint.style.display = 'block'; clearTimeout(navT); navT = setTimeout(() => { navHint.style.display = 'none'; navBuf = null; }, ms || 4000); };
  const navBuilt = id => man.models.some(m => m.id === id && !m.placeholder);
  function navGo(id, label) { if (navBuilt(id)) { navHint.style.display = 'none'; clearTimeout(navT); if (location.hash.slice(1) !== id) location.hash = id; else if (!cur || cur.id !== id) choose(id); } else navShow(label + ': not built yet', 1800); }
  const kn = m => m.preper ? [m.preper.k, m.preper.n] : [0, m.n];
  function navFam(m) { if (!m) return null; if (m.merge) return MGM.slice().sort((x, y) => x.merge.a - y.merge.a || x.merge.b - y.merge.b);
    if (m.preper || /^per\d+$/.test(m.id)) return PERM.concat(PPM).sort((x, y) => kn(x)[0] - kn(y)[0] || kn(x)[1] - kn(y)[1]); return null; }
  function navMerge(a, b) { const lab = `Merge<sub>${a},${b}</sub>`;
    if (a === 1 && b >= 1) return navGo(`mg0_${b - 1}`, lab); if (b === 1 && a >= 1) return navGo(`mg${a - 1}_0`, lab);   // (1,b) = (0,b-1), (a,1) = (a-1,0)
    if (!navBuilt(`mg${a}_${b}`) && navBuilt(`mg${b}_${a}`)) { navGo(`mg${b}_${a}`, lab); navShow(`${lab} ≅ Merge<sub>${b},${a}</sub> (the swap Φ)`, 1800); return; }
    navGo(`mg${a}_${b}`, lab); }
  const HELP = `<b>Hotkeys</b> <span style="color:#aaa">(? or Esc closes)</span><table style="margin-top:4px;border-collapse:collapse">` + [
    ['1 … 9', 'Per<sub>n</sub>(0)'], ['P k n', 'PrePer<sub>k,n</sub> (P 0 n = Per<sub>n</sub>)'], ['M a b', 'Merge<sub>a,b</sub> (a swap twin opens its live twin)'], ['[ &nbsp; ]', 'previous / next curve in this family'],
    ['s', '3D sphere / torus, pane under the mouse'], ['y', 'keep the sphere view (3D, rotation, zoom) when switching genus-0 curves'], ['n', 'cylinder off / flat / 3D (genus-0 curves with exactly 2 punctures: the conformal cylinder ℂ/2πiℤ)'], ['⌘ / Ctrl-drag', 'rotate the sphere (genus 0); slide the surface around the 3D torus (genus 1)'], ['z x, wheel', 'zoom'], ['+ −', 'iterates'],
    ['r g G e p l k w f b a', 'parameter pane: real circles, G<sub>n</sub>, G<sup>larger</sup>, arrows, period colors, labels, markers, bands, torus seams, bitransitive, internal ray'],
    ['t i o w l k j', 'dynamical pane: tree, inverse, critical orbit, bands, labels, marked cycle, Highlight J<sub>f</sub>'], ['e (Per<sub>1</sub>)', 'external ray: type angles, Enter draws'], ['h v m', 'center, view, mating']]
    .map(([k, d]) => `<tr><td style="padding:1px 10px 1px 0;white-space:nowrap;font-family:ui-monospace,Menlo,monospace">${k}</td><td>${d}</td></tr>`).join('') + `</table><div id="df64credit" style="margin-top:8px;color:#777">The df64 (about 46-bit) arithmetic is borrowed from the FractalStream team's usage, under the <a href="js/LICENSE-fractalstream" target="_blank" rel="noopener">BSD-3-Clause licence</a>.</div>`;
  const navHelp = document.createElement('div'); navHelp.id = 'navhelp'; navHelp.innerHTML = HELP;
  navHelp.style.cssText = 'position:absolute;left:50%;top:50%;transform:translate(-50%,-50%);z-index:40;background:rgba(255,255,255,.98);border:1px solid #bbb;border-radius:8px;padding:10px 14px;font:13px/1.5 system-ui;box-shadow:0 4px 18px rgba(0,0,0,.3);display:none;max-width:min(560px,92vw);max-height:85vh;overflow:auto';
  document.body.appendChild(navHelp); navHelp.onclick = () => { navHelp.style.display = 'none'; };
  function navKey(key) {
    if (key === 'Escape') { const was = navBuf || navHelp.style.display === 'block'; navBuf = null; navHint.style.display = 'none'; navHelp.style.display = 'none'; return !!was; }
    if (key === '?') { navHelp.style.display = navHelp.style.display === 'block' ? 'none' : 'block'; return true; }
    if (navBuf) { if (!/^[0-9]$/.test(key)) { navBuf = null; navHint.style.display = 'none'; return false; }
      navBuf.d.push(+key); const [x, y] = navBuf.d, P = navBuf.t === 'P';
      if (navBuf.d.length === 1) { navShow(P ? `PrePer<sub>${x},_</sub>` : `Merge<sub>${x},_</sub>`); return true; }
      navBuf = null; if (P) { if (x === 0) navGo('per' + y, `Per<sub>${y}</sub>`); else navGo(`pp${x}${y}`, `PrePer<sub>${x},${y}</sub>`); } else navMerge(x, y); return true; }
    if (key === 'P' || key === 'M') { navBuf = { t: key, d: [] }; navShow(key === 'P' ? 'PrePer<sub>_,_</sub>' : 'Merge<sub>_,_</sub>'); return true; }
    if (/^[1-9]$/.test(key)) { navGo('per' + key, `Per<sub>${key}</sub>`); return true; }
    if (key === '[' || key === ']') { const L = navFam(cur); if (!L || !L.length) return true; const i = L.findIndex(m => m.id === cur.id), j = (i + (key === ']' ? 1 : -1) + L.length) % L.length; navGo(L[j].id, L[j].short || L[j].id); return true; }
    return false; }
  window.addEventListener('keydown', e => { if (e.target.tagName === 'INPUT' && e.target.type !== 'checkbox' && e.target.type !== 'range' || e.target.tagName === 'SELECT' || e.target.tagName === 'TEXTAREA' || e.metaKey || e.ctrlKey || e.altKey) return;
    if (navKey(e.key)) { e.preventDefault(); e.stopImmediatePropagation(); } }, true);
  window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'nav') navKey(d.key); });
  window.E96TEST_nav = navKey;
  window.addEventListener('message', ev => { if (ev.data && ev.data.e96 === 'key' && ev.data.key === 'v') viewM(); });
  window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'globe' && /^per[1-5]$/.test(d.m)) overlay(`${d.title || d.m}(0) in 3D`, [['3D', `globe.html?m=${d.m}`]]); });
  let RAYA = [], DRAYS = [];
  function dynRays() { DRAYS = (M && cur && cur.family === 'quad') ? RAYA.map(t => { const a = PM.parseAngle(t); return { a, ...PM.rayWithLanding('dyn', a, M.C) }; }) : []; }
  window.addEventListener('message', ev => {
    const d0 = ev.data; if (d0 && d0.e96 === 'rays') { RAYA = d0.angles || []; dynRays(); dv.redraw(); return; }
    if (d0 && d0.e96 === 'param' && cur) handleParam(d0);
  });
  // sigma_1, sigma_2 of a map M (conjugacy invariants): fixed-point multipliers mu_i, sigma_1 = sum, sigma_2 = sum of pairs. Site chart (a, b): closed form.
  function sigmaOf(m) {
    if (m.a && m.b && cabsJ(m.A) === 1 && cabsJ(m.D) === 1 && cabsJ(m.E) === 0 && cabsJ(m.F) === 0) { const a = m.a, b = m.b, a2 = PM.cmul(a, a), ab = PM.cmul(a, b), b2 = PM.cmul(b, b), b3 = PM.cmul(b2, b);
      return [PM.cdiv(PM.cscale(PM.cadd(PM.csub(PM.cscale(a2, 6), b3), PM.cscale(ab, 4)), -1), a2), PM.cdiv(PM.csub(PM.cadd(PM.cadd(PM.cscale(a2, 12), PM.cscale(ab, 10)), PM.cscale(a, 4)), PM.cadd(PM.cscale(b3, 2), b2)), a2)]; }
    let u;
    if (!(cabsJ(m.D) > 1e-14*(cabsJ(m.A) + cabsJ(m.E)))) {   // D = 0: inf is fixed, multiplier E/A; the finite fixed points solve (E - A) z^2 + (F - B) z - C = 0
      const q2 = PM.csub(m.E, m.A), q1 = PM.csub(m.F, m.B), q0 = PM.cscale(m.C, -1); if (!(cabsJ(q2) > 0) || !(cabsJ(m.A) > 0)) return null;
      const r = PM.csqrt(PM.csub(PM.cmul(q1, q1), PM.cscale(PM.cmul(q2, q0), 4))), z = [PM.cdiv(PM.cadd(PM.cscale(q1, -1), r), PM.cscale(q2, 2)), PM.cdiv(PM.csub(PM.cscale(q1, -1), r), PM.cscale(q2, 2))];
      const der = w => { const N = PM.cadd(PM.cadd(PM.cmul(m.A, PM.cmul(w, w)), PM.cmul(m.B, w)), m.C), Dn = PM.cadd(PM.cadd(PM.cmul(m.D, PM.cmul(w, w)), PM.cmul(m.E, w)), m.F),
        Np = PM.cadd(PM.cscale(PM.cmul(m.A, w), 2), m.B), Dp = PM.cadd(PM.cscale(PM.cmul(m.D, w), 2), m.E); return PM.cdiv(PM.csub(PM.cmul(Np, Dn), PM.cmul(N, Dp)), PM.cmul(Dn, Dn)); };
      u = [der(z[0]), der(z[1]), PM.cdiv(m.E, m.A)]; }
    else { const I = PM.punctureInfo(Object.assign({}, m, { marked: m.marked || [] })); if (!I.fixed || I.fixed.some(f => !f.mult)) return null; u = I.fixed.map(f => f.mult); }
    return [PM.cadd(PM.cadd(u[0], u[1]), u[2]), PM.cadd(PM.cadd(PM.cmul(u[0], u[1]), PM.cmul(u[0], u[2])), PM.cmul(u[1], u[2]))]; }
  // limit-point card text -> the limit map's sigma and its fixed-point multipliers (roots of x^3 - s1 x^2 + s2 x - (s1 - 2))
  function limitText(mk) {
    const L = (mk.lines || []).join(' '), m = L.match(/→ \(([^)]*)\), \(([^)]*)\)/); if (!m) return (mk.lines || []).join('; ');
    const pc = t => { const r = t.replace(/\s/g, '').match(/^([+-]?[\d.e+-]*?)([+-][\d.e+-]*)j$/); return r ? [Number(r[1] || 0), Number(r[2])] : [Number(t), 0]; };
    const s1 = pc(m[1]), s2 = pc(m[2]), c = [PM.cscale(PM.csub(s1, [2, 0]), -1), s2, PM.cscale(s1, -1), [1, 0]];
    let z = [[0.4, 0.9], [-0.7, 0.3], [0.5, -0.8]];
    for (let it = 0; it < 500; it++) for (let k = 0; k < 3; k++) { const x = z[k], pv = PM.cadd(PM.cmul(PM.cadd(PM.cmul(PM.cadd(x, c[2]), x), c[1]), x), c[0]); let den = [1, 0];
      for (let j = 0; j < 3; j++) if (j !== k) den = PM.cmul(den, PM.csub(x, z[j])); if (cabsJ(den) > 0) z[k] = PM.csub(x, PM.cdiv(pv, den)); }
    return `The limit map: σ₁ = ${PM.fmt(s1, 6)}, σ₂ = ${PM.fmt(s2, 6)}; fixed-point multipliers ≈ ${z.map(w => { const t = 1e-4*(1 + cabsJ(w)), r = Math.abs(w[0]) < t ? 0 : w[0], i = Math.abs(w[1]) < t ? 0 : w[1]; return i === 0 ? (+r.toPrecision(4)).toString() : PM.fmt([r, i], 4); }).join(', ')} (roots of x³ − σ₁x² + σ₂x − (σ₁ − 2))`; }
  function cabsJ(z) { return z ? Math.hypot(z[0], z[1]) : NaN; }
  // plane / torus pages: sigma at the clicked chart point displaced by 1e-2 and 1e-3 (three directions each). Double precision loses sigma at smaller
  // displacements near a limit point (A, B -> inf, cancellation in the closed form), so the test is growth: a puncture's sigma grows at least ~10x
  // from 1e-2 to 1e-3 (pole order >= 1); a limit point's does not. bounded: max|sigma|(1e-3) < 2 max|sigma|(1e-2) + 10.
  function limitProbe(fam, q) {
    if (!q.p || !isFinite(q.p[0] + q.p[1])) return null; const S = {};
    for (const e of [1e-2, 1e-3]) { S[e] = []; for (const th of [0.3, 2.4, 4.5]) { let mm = null; try { mm = PM.mapFrom(fam, cur.n, { p: [q.p[0] + e*Math.cos(th), q.p[1] + e*Math.sin(th)] }); } catch (err) {}
      const s = mm && sigmaOf(mm); if (!s || !isFinite(s[0][0] + s[0][1] + s[1][0] + s[1][1])) return null; S[e].push(s); } }
    const mx = e => Math.max(...S[e].map(s => Math.max(cabsJ(s[0]), cabsJ(s[1])))), big = mx(1e-3), b2 = mx(1e-2);
    const avg = k => PM.cscale(S[1e-3].reduce((acc, s) => PM.cadd(acc, s[k]), [0, 0]), 1/3);
    return { bounded: big < 2*b2 + 10, s1: avg(0), s2: avg(1), big, b2 }; }
  function handleParam(d) {
    const q = { p: d.p, x: d.x, y: d.y, ab: d.ab || (cur && cur.merge && d.marker && d.marker.ab) || undefined, slice: d.slice };   // Merge markers carry their exact (a, b): at a base point of the chart (e.g. the (3,3) M1 places) the formula is 0/0
    const fam = cur.kind === 'hyperbolic' && !cur.preper && !cur.merge ? 'cor' : cur.family;   // Merge hyperbolic pages (MERGE Phase 2) post (a, b) for their own family
    let m = null; try { m = PM.mapFrom(fam, cur.n, q); } catch (e) { m = null; }   // e.g. the puncture at inf of a rotated chart
    const finite = m && [m.A, m.B, m.C, m.D, m.E, m.F].concat(m.omega === null && cur.merge ? [] : [m.omega]).every(z => z && isFinite(z[0]) && isFinite(z[1]));   // Merge: b = 0 puts c2 = -2a/b at inf (a real map; was a TypeError)
    if (!finite) { const mkd = parseMarker(d), isLim = mkd && /^limit point/.test(mkd.title || ''), isPunct = mkd && mkd.kind === 'puncture';
      const LP = isLim || isPunct ? null : limitProbe(fam, q);   // MERGE (owner 2026-12-12): a chart degeneration with bounded sigma_1, sigma_2 is a limit point, not a puncture
      $('status').textContent = isLim ? `${cur.titleText}: this chart degenerates here, but the map does not (a limit point, not a puncture). ${limitText(mkd)}; the dynamical plane keeps the previous map`
        : isPunct ? `${cur.titleText}: puncture: σ₁ or σ₂ has a pole here (the conjugacy class leaves M₂); the dynamical plane keeps the previous map`
        : LP && LP.bounded ? `${cur.titleText}: this chart degenerates here, but the map does not: σ₁, σ₂ ≈ ${PM.fmt(LP.s1, 3)}, ${PM.fmt(LP.s2, 3)} nearby (bounded; the marker card has the exact limit). A genuine map of M₂ that this chart cannot write (a limit point, not a puncture); the dynamical plane keeps the previous map`
        : LP ? `${cur.titleText}: the map degenerates at this point (puncture: σ₁ or σ₂ is unbounded, max |σ| grows from ${LP.b2.toExponential(1)} to ${LP.big.toExponential(1)} between distance 1e-2 and 1e-3); the dynamical plane keeps the previous map`
        : `${cur.titleText}: this chart degenerates at this point (a puncture, or a limit point where the map leaves the chart: see the marker cards); the dynamical plane keeps the previous map`;
      const mk0 = parseMarker(d); if (mk0) showMarker(mk0); TREE = null; dv.redraw(); return; }
    SVIEW = null; if (SPHR) { SPHR = null; $('sphl').textContent = 'new map: press find (u) again'; }
    M = m; CYC = findCycle(M); sel = { slice: d.slice || null, p: d.p || null, x: d.x || (m.x || null), y: d.y || (m.y || null), label: d.label, raw: !!d.raw, amb: d.amb || 0 };
    if (cur.family === 'quad' || cur.family === 'per2') { sel.x = null; sel.y = null; }
    $('dhint').style.display = 'none'; dynRays(); polyView(); fit(); $('status').textContent = statusText(); ORB0 = null;
    TREE = null; const mk = parseMarker(d); if (mk) { showMarker(mk); if (mk.kind === 'centre') showTree(mk); } else if (!d.keepCard) hideCard();
    if (!mk || mk.kind !== 'centre') setTimeout(followTree, 30);
    if (cur.family === 'quad' && !mk) compInfo(); else { $('cen').style.display = 'none'; COMP = null; }
  }
  window.SHELL = { get M() { return M; }, get sel() { return sel; }, dv, choose, viewM, handleParam };
  // ---- df64 toggle (runs/2026-12-13-df64 REGISTRATION v2 Item 5): one page toggle, float32 on a fresh load; it sets the dynamical
  // pane here and the parameter pane in the frame (which keeps float32 on the torus families, with its own label)
  { const cb = $('df64'), lab = $('df64box'), why = dv.df64Avail();
    const sendFrame = () => { try { $('frame').contentWindow.postMessage({ e96: 'df64', on: cb.checked }, '*'); } catch (e) {} };
    const apply = on => { const ok = dv.setDf64(on); cb.checked = dv.df64; if (!ok) { cb.disabled = true; lab.title = 'df64 unavailable: ' + dv.df64Err; $('df64why').textContent = ' (unavailable)'; } sendFrame(); dv.redraw(); };
    if (why) { cb.disabled = true; lab.title = 'df64 unavailable: ' + why; $('df64why').textContent = ' (unavailable)'; }
    cb.checked = false; cb.onchange = () => apply(cb.checked);
    dv.onDf64Request = on => { if (!cb.disabled) { cb.checked = !!on; apply(!!on); } };
    window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'df64req') dv.onDf64Request(d.on); });
    $('frame').addEventListener('load', sendFrame);
    window.__rat2Df64 = dv.df64Hook(); }
  // ---- controls
  $('dit').oninput = e => { dv.maxIt = +e.target.value; $('ditv').textContent = dv.maxIt; dv.redraw(); if (M) $('status').textContent = statusText(); };
  $('ddel').oninput = e => { dv.delta = Math.pow(10, +e.target.value); $('ddelv').textContent = dv.delta.toExponential(0); dv.redraw(); };
  $('dmk').onchange = e => { opt.mk = e.target.checked; dv.redraw(); };
  $('dml').onchange = e => { opt.ml = e.target.checked; dv.redraw(); };
  $('dorb').onchange = e => { opt.orb = e.target.checked; dv.redraw(); };
  $('dorbn').oninput = e => { opt.orbN = Math.max(1, Math.min(2000, +e.target.value || 1)); dv.redraw(); };
  $('dhome').onclick = fit;
  $('djhl').onchange = e => { opt.jhl = e.target.checked; dv.redraw(); }; $('dcloud').onchange = e => { opt.cloud = e.target.checked; dv.redraw(); };
  $('drinf').onclick = () => { dv.rotCentre(null); }; $('dr3d').onchange = e => { dv.setSphere(e.target.checked); dv.redraw(); }; $('drrst').onclick = () => { dv.rotReset(); fit(); };
  // f of a mating: a label (even numerator k), or either characteristic angle p/q of a period-n center (2026-11-10)
  async function resolveF(text, n) {
    const D = n >= 2 ? await loadPoly(n) : null; if (!D) return null; const t = String(text).trim(), Q = 2**n - 1; let P = null, m;
    if (!/^\d+$/.test(t) && (m = PM.parseAngle(t))) { const kb = m.p*BigInt(Q); if (kb % m.q === 0n) { const k = Number(kb/m.q); P = D.find(q => q.ks.includes(k)); } }   /* p/q or binary */
    else if (/^\d+$/.test(t)) P = D.find(q => String(q.label) === t) || D.find(q => q.ks.includes(+t));
    return P || null;
  }
  async function mateFromText(ft, gt, K, useMis) {
    if (!cur) return; const n = cur.n;
    if (cur.preper) {          // addendum (ag): f = a polynomial of this PrePer curve, by its label or any of its angles
      const C = await fetch(cur.census).then(r => r.json()), t = String(ft).trim(), q = PM.parseAngle(t);
      const P = C.centers.find(c => c.label === t) || (q && C.centers.find(c => (c.lines.find(l => l.startsWith('external angles')) || '').replace(/^.*: /, '').split(', ').some(s => { const r = PM.parseAngle(s.trim()); return r && r.p*q.q === q.p*r.q; })));
      if (!P) { $('status').textContent = `Mating: "${ft}" is not a polynomial of ${cur.titleText} (give its label, e.g. ${C.centers[0].label})`; return; }
      let vtxt = ''; VG = null; if (K > 0) vtxt = await doVein(P.c, n, P.label, gt, K, useMis !== false);
      doMate(P.c, n, P.label, gt, null); VG = null; if (vtxt) $('status').textContent += '\n' + vtxt; return; }
    if (n < 2) { $('status').textContent = 'Mating: choose Per_n with n ≥ 2 (in Per_1, z² ⊔ g = g).'; return; }
    const P = await resolveF(ft, n);
    if (!P) { $('status').textContent = `Mating: "${ft}" is not a period-${n} center (give its label k, or either angle k/${2**n - 1})`; return; }
    const cf = [Number(P.c_str[0]), Number(P.c_str[1])]; let vtxt = '';
    VG = null; if (K > 0) vtxt = await doVein(cf, n, P.label, gt, K, useMis !== false);
    doMate(cf, n, P.label, gt, null); VG = null;
    if (vtxt) { const o = MATEOUT && MATEOUT.out; if (MATEOUT) MATEOUT.base += '\n' + vtxt; $('status').textContent += '\n' + vtxt; }
  }
  // mating vein (REGISTRATION addendum 2026-11-10 (b), M7): f ⊔ g_i for the centers g_i (period ≤ 8) on the arc from 0 to g
  let MISTAB = null, VG = null;
  async function doVein(cf, n, lab, text, K, useMis) {
    const a = PM.parseAngle(text); if (!a) return '';
    const polys = {}; for (let m = 2; m <= 8; m++) polys[m] = await loadPoly(m);
    if (useMis && !MISTAB) MISTAB = await fetch('models/misiurewicz.json').then(r => r.ok ? r.json() : []).catch(() => []);
    const mis = useMis ? MISTAB : null;
    let V = [], P = 8; for (const Pt of [8, 10, 12, 14, 16, 18, 20]) { P = Pt; V = MATE.veinList(a, polys, K, Pt, mis); if (V.length >= K) break; }       // periods up to 20 (linear-time Lavaurs + spider), M9, M10
    const W = $('frame').contentWindow; let ok = 0; const obs = [];
    VG = { id: `${lab}^${a.text}`, end: V.length + 1 }; let vi = 0;     // chain order (2026-11-18): V is sorted by wake width, i.e. along the arc from z² to g
    for (const v of V) { vi++; const cg = MATE.centerOf(v), nm = v.mis ? v.name : `${v.k0}/${v.Q}`; if (!cg) { obs.push(nm + ' (center not found)'); continue; }
      const m = MATE.mate(cf, cg, cur.preper ? { preper: true } : {}); if (!m.ok) { obs.push(nm); continue; }
      const ch = cur.preper ? MATE.toChartPP(m, cur.family) : MATE.toChart(m); if (!ch) continue; let msg;
      if (cur.kind === 'plane' || cur.preper) msg = { p: ch.p };
      else if (cur.kind === 'torus') { const L = PM.torusLocate(ch.x, ch.y); if (!L) { obs.push(nm + ' (not located)'); continue; } msg = { p: L.u }; }
      else msg = { x: ch.x, y: ch.y };
      W.postMessage(Object.assign({ e96: 'mark', label: nm, vein: true, quiet: true, vg: VG.id, vi }, msg), '*'); ok++; }
    const nm_ = V.filter(v => v.mis).length;
    return `vein of ${a.text}: ${V.length} points on the arc from z² to g (${V.length - nm_} centers of period ≤ ${P}${useMis ? `, ${nm_} Misiurewicz points with preperiod + period ≤ ${Math.min(P, 12)}` : ''}; asked K = ${K}${V.length < K ? `; there are no more up to period 20${useMis ? ' / preperiod + period 12' : ''}` : ''}): ${ok} mated (small yellow dots, labeled by the lower angle of g_i; an even denominator means preperiodic)` +
      (obs.length ? `; ${obs.length} obstructed or not placed: ${obs.slice(0, 12).join(', ')}${obs.length > 12 ? ', …' : ''}` : '');
  }
  function keyM() {                                   // 'm': mating prompt: f angle, g angle, Enter
    const dl = $('mdlg'); dl.style.display = 'block'; $('mdn').textContent = cur ? cur.n : 'n';
    const cardLab = (document.querySelector('#dct b') || {}).textContent || '', m = cardLab.match(/^cent(?:er|re) (\d+)/);
    $('mdf').value = ''; $('mdg').value = ''; $('mdf').placeholder = m ? m[1] + ' (this card)' : 'angle or label'; $('mdf').dataset.def = m ? m[1] : '';
    $('mdf').focus();          // always: type f, Tab (or Enter), type g, Enter (2026-11-10)
  }
  $('mdf').addEventListener('keydown', e => { if (e.key === 'Enter') { $('mdg').focus(); $('mdg').select(); } });
  $('mdlab').onchange = e => { try { $('frame').contentWindow.postMessage({ e96: 'veinLabels', on: e.target.checked }, '*'); } catch (err) {} };
  $('mdl').onchange = e => { try { $('frame').contentWindow.postMessage({ e96: 'veinLines', on: e.target.checked }, '*'); } catch (err) {} };
  $('mdg').addEventListener('keydown', e => { if (e.key === 'Enter') { try { $('frame').contentWindow.postMessage({ e96: 'veinLines', on: $('mdl').checked }, '*'); } catch (err) {} $('mdlg').style.display = 'none'; mateFromText($('mdf').value.trim() || $('mdf').dataset.def || '', $('mdg').value, $('mdv').checked ? Math.max(0, Math.min(400, +$('mdk').value || 0)) : 0, $('mdm').checked); } });
  $('mdk').addEventListener('keydown', e => { if (e.key === 'Enter') { $('mdg').focus(); } });
  $('mdc').onclick = () => { $('frame').contentWindow.postMessage({ e96: 'clearMarks' }, '*'); };
  $('mdlg').addEventListener('keydown', e => { if (e.key === 'Escape') $('mdlg').style.display = 'none'; });
  $('mdx').onclick = () => { $('mdlg').style.display = 'none'; };
  window.addEventListener('keydown', e => { if (e.key === 'm' && e.target.tagName !== 'INPUT' && e.target.tagName !== 'SELECT') { e.preventDefault(); keyM(); } });
  // find components by (angled) internal address (2026-11-18): periods 2..9 from the polynomial tables, 10..14 from the center tables;
  // addresses filtered by the kneading sequence (ADDR.kneadAddr), angles by wakes (ADDR.of); both checked against the stored addresses of periods 2..9 (tests/aia_check.out)
  let ADJOB = 0;
  function keyA() { $('adlg').style.display = 'block'; $('adin').focus(); $('adin').select(); }
  $('adx').onclick = () => { $('adlg').style.display = 'none'; ADJOB++; };
  $('adin').addEventListener('keydown', e => { e.stopPropagation(); if (e.key === 'Enter') findAddr(); else if (e.key === 'Escape') $('adx').onclick(); });
  $('adgo').onclick = () => findAddr();
  window.addEventListener('keydown', e => { if (e.key === 'A' && e.target.tagName !== 'INPUT' && e.target.tagName !== 'SELECT') { e.preventDefault(); keyA(); } });
  window.addEventListener('message', ev => { if (ev.data && ev.data.e96 === 'key' && ev.data.key === 'A') { window.focus(); keyA(); } });
  function showInPer1(c, label) { choose('per1'); let k = 0; const t = setInterval(() => { if (++k > 10) { clearInterval(t); return; } try { $('frame').contentWindow.postMessage({ e96: 'mark', label, p: c, go: true }, '*'); } catch (e) {} }, 900); }
  async function findAddr() {
    const job = ++ADJOB, q = ADDR.parse($('adin').value), out = $('adout'), list = $('adlist'); list.innerHTML = '';
    if (!q) { out.textContent = 'Could not read the address: give increasing periods starting at 1, e.g. 1 3 6 (angles p/q may follow a period).'; return; }
    const n = q.address[q.address.length - 1]; if (n > 14 || n < 2) { out.textContent = `Period ${n}: available for periods 2 to 14.`; return; }
    out.textContent = 'searching…'; const Q = 2**n - 1, key = q.address.join(' '), cand = [];
    if (n <= 9) { const D = await loadPoly(n); for (const P of D || []) if (P.address.join(' ') === key) cand.push({ ks: P.ks, label: P.label, c: [Number(P.c_str[0]), Number(P.c_str[1])], A: { address: P.address, angled: P.angled } }); }
    else { const T = await loadCen(n); if (T) for (let i = 0; i < T.length; i += 4) if (ADDR.kneadAddr(n, T[i]).join(' ') === key) cand.push({ ks: [T[i], T[i + 1]], label: T[i] % 2 === 0 ? T[i] : T[i + 1], c: [T[i + 2], T[i + 3]], A: null }); }
    const hits = [];
    for (let i = 0; i < cand.length; i++) { if (job !== ADJOB) return; const C = cand[i]; if (!C.A) C.A = ADDR.of(n, C.ks[0]);
      if (q.angles.every((a, j) => !a || (C.A.angled[j] && C.A.angled[j][0]*a[1] === a[0]*C.A.angled[j][1] && C.A.angled[j][1] === a[1]))) hits.push(C);
      if (i % 200 === 199) { out.textContent = `searching… ${i + 1} of ${cand.length}`; await new Promise(r => setTimeout(r, 0)); } }
    if (job !== ADJOB) return;
    out.textContent = `${hits.length} hyperbolic component${hits.length === 1 ? '' : 's'} of period ${n} with internal address ${q.address.join(' → ')}` + (q.angles.some(Boolean) ? ' and the given angles' : '') + ` (${cand.length} with this address before the angles).` + (hits.length > 300 ? ' First 300 shown.' : '') + ' Click a row for its card (periods ≤ 9) or to see it in Per_1.';
    hits.sort((a, b) => a.ks[0] - b.ks[0]).slice(0, 300).forEach(C => { const r = document.createElement('div'); r.style.cssText = 'padding:2px 3px;border-bottom:1px solid #eee';
      r.innerHTML = `<b>${C.label}</b> (${C.ks[0]}/${Q}, ${C.ks[1]}/${Q}): ${ADDR.fmt(C.A).replace(/&/g, '&amp;').replace(/</g, '&lt;')} `;
      const btn = (t, f) => { const b = document.createElement('button'); b.className = 'sm'; b.textContent = t; b.style.marginLeft = '4px'; b.onclick = f; r.appendChild(b); };
      if (n <= 9) btn('card', () => overlay(`Per_${n}: polynomial ${C.label}`, [[`${C.label}/${Q}`, `poly/index.html#n=${n}&label=${C.label}`]]));
      btn('in Per_1', () => { $('adlg').style.display = 'none'; showInPer1(C.c, `${C.label}/${Q} (period ${n})`); });
      if (n <= 9) btn(`in Per_${n}`, () => { $('adlg').style.display = 'none'; viewIn(n, C.label); });
      list.appendChild(r); });
    window.E96ADDR = { n, cand: cand.length, hits: hits.map(C => [C.label, ADDR.fmt(C.A)]) };
  }
  window.addEventListener('message', ev => { if (ev.data && ev.data.e96 === 'key' && ev.data.key === 'm') { window.focus(); keyM(); } });
  window.addEventListener('message', ev => {                       // mating box in a model's side panel
    const d = ev.data; if (!d || d.e96 !== 'mateReq' || !cur) return; mateFromText(d.label, d.angle, Math.max(0, Math.min(400, +d.K || 0)), d.mis !== false);
  });
  window.addEventListener('keydown', e => {          // 'o': orbit of the point under the cursor (dynamical plane)
    if (e.target.tagName === 'INPUT' || !M || e.key !== 'o' || !dv.mouse) return;
    ORB0 = TV ? (TV.Ti(dv.mouse) || [1e300, 0]) : dv.mouse; opt.omode = true; $('omode').checked = true; dv.redraw(); });
  $('dbands').onchange = e => { dv.bands = e.target.checked; dv.redraw(); };
  $('dinv').onchange = e => { opt.inv = e.target.checked; polyView(); fit(); };
  $('dtree').onchange = e => { opt.tree = e.target.checked; dv.redraw(); };
  $('omode').onchange = e => { opt.omode = e.target.checked; if (!opt.omode) ORB0 = null; dv.redraw(); };
  $('ok').oninput = e => { opt.ok = +e.target.value; $('okv').textContent = opt.ok; dv.redraw(); };
  // ---- marker card in the dynamical window: census data, polynomial card (Hubbard tree, rays), Thurston obstruction
  function hideCard() { $('dcard').style.display = 'none'; }
  $('dcx').onclick = hideCard;
  $('dovx').onclick = () => { $('dover').style.display = 'none'; $('dovf').src = 'about:blank'; };
  // Minimize (2026-11-13): hide only the card's text panel and keep its picture (pages with #side, i.e. the polynomial card); other pages shrink to the bar as before
  let DOVMIN = false;
  const dovApply = () => { let doc = null, w = null; try { w = $('dovf').contentWindow; doc = w.document; } catch (e) {} const side = doc && doc.getElementById('side');
    if (side) { $('dover').classList.remove('min'); doc.body.classList.toggle('noside', DOVMIN); try { w.dispatchEvent(new Event('resize')); } catch (e) {} } else $('dover').classList.toggle('min', DOVMIN);
    $('dovm').textContent = DOVMIN ? (side ? 'Show text' : 'Restore') : 'Minimise'; $('dovm').title = side ? 'hide / show the text panel of the card; the picture stays' : 'shrink to this bar; the card stays open'; };
  $('dovm').onclick = () => { DOVMIN = !DOVMIN; dovApply(); }; $('dovf').addEventListener('load', dovApply);
  $('dcm').onclick = () => { const m = $('dcard').classList.toggle('min'); $('dcm').textContent = m ? '+' : '–'; };
  function overlay(title, tabs) {
    $('dovt').textContent = title; $('dovtabs').innerHTML = '';
    tabs.forEach((t, i) => { const b = document.createElement('button'); b.className = 'sm'; b.textContent = t[0];
      b.onclick = () => { $('dovf').src = t[1]; [...$('dovtabs').children].forEach(x => x.style.fontWeight = ''); b.style.fontWeight = '700'; };
      $('dovtabs').appendChild(b); if (i === 0) b.onclick(); });
    DOVMIN = false; $('dover').classList.remove('min'); $('dovm').textContent = 'Minimise'; $('dover').style.display = 'block';
  }
  function parseMarker(d) {        // structured (plane / torus pages) or the hyperbolic viewers' info text
    if (d.marker) return d.p && !d.marker.p ? Object.assign({ p: d.p }, d.marker) : d.marker;
    if (!d.info) return null;
    const L = d.info.split('\n'), t = L[0].trim(), m = t.match(/^(center|center|puncture) (\S+)/);
    if (!m) return null;
    const mk = { kind: m[1] === 'puncture' ? 'puncture' : 'centre', label: m[2], title: t, lines: L.slice(1) };   // titles may say center or center
    if (m[1] === 'puncture') { const sh = d.info.match(/shared by (?:\d+ )?cent(?:re|er)(?:s|\(s\))?: ([^\n]+)/); mk.labels = sh ? [...sh[1].matchAll(/(?:^|, )(\d+)/g)].map(x => +x[1]) : []; }
    return mk;
  }
  const POLY = {};
  function loadPoly(n) { if (n > 9) return Promise.resolve(null);   /* polynomial cards exist for periods 2..9 */
    if (!POLY[n]) POLY[n] = fetch(`poly/poly_info_n${n}.json`).then(r => r.ok ? r.json() : null).catch(() => null); return POLY[n]; }
  async function showTree(mk) {                 // the center's Hubbard tree (polynomial coordinates, E92/E96 poly_info), via psi:
    TREE = null; const n = mk.n || cur.n, Mc = M; if (n < 2 || !Mc) return;     // 0 -> a0, c -> a1, inf -> omega (Moebius)
    const lab = mk.ks ? (mk.ks.find(k => k % 2 === 0) ?? mk.ks[0]) : +mk.label, D = await loadPoly(n); if (!D || M !== Mc) return;
    const P = D.find(q => q.label === lab); if (!P) return;
    const pc = [Number(P.c_str[0]), Number(P.c_str[1])], psi = cur.family === 'quad' ? (q => q) : PM.moebius3([[0, 0], pc, null], [Mc.marked[0], Mc.marked[1], Mc.omega]);
    let err = 0, z = [0, 0]; if (cur.family !== 'quad') for (let k = 0; k < n; k++) { err = Math.max(err, PM.chord(psi(z), Mc.marked[k])); z = PM.cadd(PM.cmul(z, z), pc); }
    TREE = P.tree.map(arc => arc.map(q => psi(q))); TREEERR = err; dv.redraw();
    TREEP = { model: cur.id, n, lab, P, c0: pc, arcsW: P.tree, mpos: null };
    $('status').textContent = statusText() + `\nHubbard tree of polynomial ${lab} (white), moved into this chart: max chordal |psi(P^k(0)) - a_k| = ${err.toExponential(1)}`;
  }
  // ---- captures (REGISTRATION addendum 2026-11-10 (g)); 'c': f ^ theta
  function keyC() { if (!cur) return; $('cdlg').style.display = 'block'; $('cdn').textContent = cur.n; $('cdf').value = ''; $('cdg').value = '';
    const cardLab = (document.querySelector('#dct b') || {}).textContent || '', m = cardLab.match(/^cent(?:er|re) (\d+)/); $('cdf').placeholder = m ? m[1] + ' (this card)' : 'angle or label'; $('cdf').dataset.def = m ? m[1] : ''; $('cdf').focus(); }
  async function doCapture(ft, gt, choice) {
    const n = cur.n, st = t => { $('status').textContent = t; };
    if (n < 2) { st('Capture: choose Per_n with n ≥ 2.'); return; }
    const P = await resolveF(ft, n); if (!P) { st(`Capture: "${ft}" is not a period-${n} center (give its label k, or either angle k/${2**n - 1})`); return; }
    const a = PM.parseAngle(gt); if (!a) { st('Capture: enter the angle θ as p/q or binary, e.g. 3/7 or (011)'); return; }
    const cf = [Number(P.c_str[0]), Number(P.c_str[1])], m = CAP.capture(cf, n, a, { choice: Math.max(0, (choice || 1) - 1) }), label = `${P.label} ^ ${a.text}`;
    const cl = m.comps ? `\nFatou components at the landing point of the ray ${a.text} (z = ${PM.fmt(m.landing, 6)}): ` + m.comps.map((v, i) => `#${i + 1}: center ${PM.fmt(v.x, 5)}${v.cycIndex >= 0 ? ' = x' + (v.cycIndex === 0 ? n : v.cycIndex) + ' (periodic)' : ', reaches the cycle after ' + v.t + ' step' + (v.t === 1 ? '' : 's')}`).join(';  ') : '';
    if (!m.ok) { st(`${label}: no capture: ${m.why}${m.iters !== undefined ? ' at pullback ' + m.iters : ''}` + cl); return; }
    const ch = MATE.toChart(m), kind = m.typeII ? `bitransitive (the free critical point sits on the marked cycle in place of x${m.predicted.slot})` : `capture (type C): the free critical point reaches the marked cycle after ${m.predicted.t} steps`;
    const base = `${label}: ${kind}; ${m.iters} pullbacks, residual ${m.residual.toExponential(1)}` + cl;
    let msg;
    if (cur.kind === 'plane') { if (!ch.p || !isFinite(ch.p[0] + ch.p[1])) { st(base + `\nThis map is at ∞ of the Per_${n} chart shown here, so it cannot be marked in the plane.`); return; } msg = { p: ch.p }; }
    else if (cur.kind === 'torus') { const L = PM.torusLocate(ch.x, ch.y); if (!L) { st(base + '\ntorus point not found'); return; } msg = { p: L.u }; }
    else msg = { x: ch.x, y: ch.y };
    $('frame').contentWindow.postMessage(Object.assign({ e96: 'mark', label, go: cur.kind !== 'hyperbolic' }, msg), '*');
    handleParam(Object.assign({ e96: 'param', label, keepCard: true }, msg));
    st(base + (cur.kind === 'hyperbolic' ? ' (locating it in the disk…)' : ' (yellow star)')); if (cur.kind === 'hyperbolic') MATEOUT = { out: { set textContent(t) { $('status').textContent = t; } }, base, label };
  }
  // (a) captures requested by a click in the polynomial card (REGISTRATION addendum 2026-11-11 (i))
  const PEND = new Map();                               // label -> interval: marks waiting for the pane (after a model switch)
  function placeMark(n, ch, label) {                    // returns a short text; switches to Per_n if needed
    if (!cur || cur.n !== n) choose('per' + n);
    let msg; if (cur.kind === 'plane') { if (!ch.p || !isFinite(ch.p[0] + ch.p[1])) return 'at ∞ of the Per_' + n + ' chart (not drawn)'; msg = { p: ch.p }; }
    else if (cur.kind === 'torus') { const L = PM.torusLocate(ch.x, ch.y); if (!L) return 'torus point not found'; msg = { p: L.u }; } else msg = { x: ch.x, y: ch.y };
    handleParam(Object.assign({ e96: 'param', label, keepCard: true }, msg)); clearInterval(PEND.get(label)); let tries = 0;
    const post = () => { if (++tries > 150) { clearInterval(PEND.get(label)); PEND.delete(label); return; } try { $('frame').contentWindow.postMessage(Object.assign({ e96: 'mark', label, go: true }, msg), '*'); } catch (e) {} };
    PEND.set(label, setInterval(post, 1200)); post(); return 'yellow star';
  }
  window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'markDone' && PEND.has(d.label)) { clearInterval(PEND.get(d.label)); PEND.delete(d.label);
    if (!d.ok) $('status').textContent += `\n${d.label}: not located in the disk (best chart residual ${d.res != null ? d.res.toExponential(1) : '?'})`; } });
  window.addEventListener('message', async ev => { const d = ev.data; if (!d || d.e96 !== 'capReq') return;
    const n = d.n, D = await loadPoly(n), P = D && D.find(q => String(q.label) === String(d.label)); if (!P) return; const c = [Number(P.c_str[0]), Number(P.c_str[1])], lines = [];
    const kindOf = m => m.typeII ? `bitransitive (ω in place of x${m.predicted.slot})` : `capture, ω reaches the cycle after ${m.predicted.t} steps`;
    if (d.angle) { const a = PM.parseAngle(d.angle); if (d.comp === 1) { $('status').textContent = `${P.label} ^ ${d.angle}: this ray lands at the root of U1, the critical value component of f itself: no capture`; return; }
      const m = CAP.capture(c, n, a, { wantCyc: d.comp % n }), label = `${P.label} ^ ${d.angle}`;
      if (!m.ok) { $('status').textContent = `${label} (ray at the root of U${d.comp}): no capture: ${m.why}`; return; }
      const where = placeMark(n, MATE.toChart(m), label); $('status').textContent = `${label} (ray at the root of U${d.comp}): ${kindOf(m)}; ${m.iters} pullbacks, residual ${m.residual.toExponential(1)}; ${where}`; return; }
    const V = CAP.componentOf(c, n, d.point), zt = PM.fmt(d.point, 5); if (!V) { $('status').textContent = `Polynomial ${P.label}: the point ${zt} is not in a bounded Fatou component (click inside one, or on a ray)`; return; }
    const vname = V.cycIndex >= 0 ? `U${V.cycIndex === 0 ? n : V.cycIndex} (periodic)` : `the component with center ${PM.fmt(V.x, 5)} (reaches the cycle after ${V.t} step${V.t === 1 ? '' : 's'})`;
    if (V.cycIndex === 1) { $('status').textContent = `Polynomial ${P.label}: ${zt} is in U1, the critical value component of f itself: no capture`; return; }
    const R = CAP.rootRays(c, n, P.ks, V); if (R.why) { $('status').textContent = `Polynomial ${P.label}, ${vname}: ${R.why}`; return; }
    const res = {}; for (const side of ['minus', 'plus']) { const m = CAP.capture(c, n, R[side], { wantCenter: V.x }); res[side] = m.ok ? { m, ch: MATE.toChart(m) } : { why: m.why }; }
    const keyOf = r => r.ch.x && n >= 5 ? [r.ch.x, r.ch.y] : [r.ch.p], same = res.minus.ch && res.plus.ch && keyOf(res.minus).every((v, i) => PM.chord(v, keyOf(res.plus)[i]) < 1e-7);
    const head = `Polynomial ${P.label}, click at ${zt}: ${vname}; its root rays are ${R.minus.text} (−) and ${R.plus.text} (+).`;
    if (same) { const label = `${P.label} ^ ${R.minus.text}`, where = placeMark(n, res.minus.ch, label); $('status').textContent = `${head}\nBoth sides give the same map: ${kindOf(res.minus.m)}; residual ${res.minus.m.residual.toExponential(1)}; ${where} "${label}"`; return; }
    for (const side of ['minus', 'plus']) { const r = res[side], sg = side === 'minus' ? '−' : '+'; if (!r.ch) { lines.push(`side ${sg} (${R[side].text}): no capture: ${r.why}`); continue; }
      const label = `${P.label} ^ ${R[side].text}`, where = placeMark(n, r.ch, label); lines.push(`side ${sg}: ${kindOf(r.m)}; residual ${r.m.residual.toExponential(1)}; ${where} "${label}"`); }
    $('status').textContent = head + '\n' + lines.join('\n');
  });
  $('cdf').addEventListener('keydown', e => { if (e.key === 'Enter') $('cdg').focus(); });
  $('cdg').addEventListener('keydown', e => { if (e.key === 'Enter') { $('cdlg').style.display = 'none'; doCapture($('cdf').value.trim() || $('cdf').dataset.def || '', $('cdg').value, +$('cdc').value); } });
  $('cdlg').addEventListener('keydown', e => { if (e.key === 'Escape') $('cdlg').style.display = 'none'; });
  $('cdx').onclick = () => { $('cdlg').style.display = 'none'; };
  window.addEventListener('keydown', e => { if (e.key === 'c' && !e.metaKey && !e.ctrlKey && e.target.tagName !== 'INPUT' && e.target.tagName !== 'SELECT') { e.preventDefault(); keyC(); } });
  window.addEventListener('message', ev => { if (ev.data && ev.data.e96 === 'key' && ev.data.key === 'c') { window.focus(); keyC(); } });
  // ---- puncture explorer, part 1 (REGISTRATION addendum 2026-11-10 (f)): spheres of the marked configuration at the selected map
  let SPHR = null;
  function spheres() {
    const box = $('sphl'); SVIEW = null; if (!M) { box.textContent = 'click a parameter first (near a puncture)'; return; }
    const eps = Math.pow(10, +$('sphe').value), R = SPH.analyze(M, eps); SPHR = R; box.innerHTML = '';
    const add = (txt, fn, title) => { const d = document.createElement('div'); if (fn) { const b = document.createElement('button'); b.className = 'sm'; b.textContent = 'view'; b.title = title || ''; b.onclick = fn; d.appendChild(b); d.appendChild(document.createTextNode(' ')); }
      d.appendChild(document.createTextNode(txt)); box.appendChild(d); };
    if (!R.compatible) { add(`no tree at ε = ${eps.toExponential(0)}: the ${R.necks.length} necks cross (try a smaller ε)`); polyView(); fit(); return; }
    add(`${R.spheres.length} sphere${R.spheres.length === 1 ? '' : 's'} at ε = ${eps.toExponential(0)} (points: ${R.labels.join(', ')})`);
    add('whole plane (chart coordinate)', () => { SVIEW = null; polyView(); fit(); });
    SPH.summary(R).split('\n').forEach((line, s) => add(line, () => { SVIEW = R.spheres[s]; polyView(); fit(); }, 'the dynamical plane in the coordinate of this sphere: its largest direction at ∞, two others at −1 and 1'));
    add('→ is the sphere containing the images of three points from different directions; "inconsistent" = different choices give different spheres.');
    polyView(); fit();
  }
  $('sphb').onclick = spheres;
  $('sphe').oninput = e => { $('sphev').textContent = Math.pow(10, +e.target.value).toExponential(0); if (SPHR) spheres(); };
  window.addEventListener('keydown', e => { if (e.key === 'u' && e.target.tagName !== 'INPUT' && e.target.tagName !== 'SELECT') { $('dside').classList.remove('min'); spheres(); } });
  window.addEventListener('message', ev => { if (ev.data && ev.data.e96 === 'key' && ev.data.key === 'u') { $('dside').classList.remove('min'); spheres(); } });
  // ---- Hubbard tree off-center (REGISTRATION addendum 2026-11-10 (e)): the tree of the last polynomial, continued to the selected map
  let TREEP = null, TREEJOB = 0;
  async function followTree() {
    if (!M || !cur || cur.n < 2 || cur.family === 'quad' || cur.preper || !opt.tree) return; const Mc = M, job = ++TREEJOB, n = cur.n, hyp = cur.kind === 'hyperbolic';
    const f = PM.fate(Mc, Mc.omega, 2000, 1e-6, 1e-9); let note = '';
    if (f.kind === 'cycle' && f.period === 1) {                     // inside a polynomial component: whose?
      const C = PM.cycleCentre(hyp ? 'cor' : cur.family, n, hyp ? { x: sel.x, y: sel.y } : { p: sel.p }, 1), T = C && PM.transfer(C.M, 1), D = await loadPoly(n);
      if (job !== TREEJOB || M !== Mc) return;
      const P = T && D && D.find(q => PM.cabs(PM.csub([Number(q.c_str[0]), Number(q.c_str[1])], T.p)) < 1e-6);
      if (P && (!TREEP || TREEP.P !== P || TREEP.model !== cur.id)) TREEP = { model: cur.id, n, lab: P.label, P, c0: [Number(P.c_str[0]), Number(P.c_str[1])], arcsW: P.tree, mpos: null };
    }
    if (!TREEP || TREEP.model !== cur.id) return;
    const orb0 = () => { const o = [[0, 0]]; for (let k = 1; k < n; k++) o.push(PM.cadd(PM.cmul(o[k - 1], o[k - 1]), TREEP.c0)); return o; };
    let R = HT.deform(Mc, TREEP.c0, TREEP.arcsW, { mpos: TREEP.mpos || orb0(), res: 400, maxSteps: 70 }), from = 'continued from the previous tree';
    if (R.why && TREEP.arcsW !== TREEP.P.tree) { const R2 = HT.deform(Mc, TREEP.c0, TREEP.P.tree, { mpos: orb0(), res: 400, maxSteps: 70 }); if (!R2.why) { R = R2; from = 'restarted from the center\'s tree'; } }
    if (M !== Mc || job !== TREEJOB) return;
    if (!R.why) { TREEP.arcsW = R.arcs; TREEP.mpos = R.mpos; }
    TREE = (R.why && R.steps === 0) ? null : R.arcs.map(arc => arc.map(q => R.F.psi(q))); dv.redraw();
    note = R.why ? `Hubbard tree of polynomial ${TREEP.lab}: the pullback stops here after ${R.steps} step${R.steps === 1 ? '' : 's'}: ${R.why}` + (TREE ? ' (last tree shown)' : '')
      : `Hubbard tree of polynomial ${TREEP.lab} (white) for THIS map: regulated hull of the marked cycle by pullback, ${from}; ${R.steps} steps, last movement ${(R.defect/R.h).toFixed(2)} node spacings${R.defect > 0.5*R.h ? ' (NOT yet settled: the drawn tree is approximate; click again nearby to continue it)' : ''}, branch degrees [${R.shape}]`;
    $('status').textContent = statusText() + '\n' + note;
  }
  let TREEERR = null;
  const GN = {};
  function loadG(n) { if (n > 9) return Promise.resolve(null);
    if (!GN[n]) GN[n] = fetch(`models/Gn/G${n}.json`).then(r => r.ok ? r.json() : null).catch(() => null); return GN[n]; }
  // ---- V_f and T'_f (beta; REGISTRATION addendum 2026-11-12 (u)); computed here (web.js), drawn by the parameter pane
  const WEBPAL = [[42, 120, 214], [235, 104, 52], [27, 175, 122], [237, 161, 0], [232, 123, 164], [127, 63, 191], [160, 82, 45], [0, 150, 160], [110, 110, 30]];
  async function webShow(kind, lab) {
    const n = cur.n, D = await loadPoly(n), P = D && D.find(q => q.label === lab); if (!P) { $('status').textContent += `\n${kind}_f: no polynomial data for ${lab}`; return; }
    $('status').textContent += `\n${kind === 'V' ? 'V_f' : 'T′_f'} of center ${lab}: computing…`; await new Promise(r => setTimeout(r, 30));
    const hyp = cur.kind === 'hyperbolic', toP = q => { if (hyp) return q.x && q.y && isFinite(q.x[0] + q.x[1] + q.y[0] + q.y[1]) ? { x: q.x, y: q.y } : null; if (q.p) return q.p; if (cur.kind === 'torus' && q.x && q.y) { const L = PM.torusLocate(q.x, q.y); return L ? L.u : null; } return null; }, rgb = c => `rgb(${c.join(',')})`;   // disk models: (x, y), located by the viewer
    const pal = (cur.palette || WEBPAL).concat(WEBPAL), msg = { e96: 'web', id: kind + lab, paths: [], dots: [] }; let txt = '';
    if (kind === 'V') { const tab = await fetch(`models/bitrans_n${n}.json`).then(r => r.ok ? r.json() : []).catch(() => []), polys = {}; for (let m = 2; m <= 8; m++) polys[m] = await loadPoly(m);
      if (!MISTAB) MISTAB = await fetch('models/misiurewicz.json').then(r => r.ok ? r.json() : []).catch(() => []);
      const V = WEBS.buildV(P, n, tab, polys, MISTAB, 10);
      for (const e of V.paths) { const pts = e.pts.map(toP).filter(Boolean); if (pts.length < 2) continue; msg.paths.push({ pts, color: rgb(pal[e.comp % 9]), width: 2.2, dash: e.side === '-' ? [6, 4] : null });
        e.pts.forEach(q => { const u = toP(q); if (u && !q.capture) msg.dots.push({ p: u, color: rgb(pal[e.comp % 9]), r: q.end ? 4 : 2.5 }); }); }
      txt = `V_f of center ${lab}: ${V.stats.edges} edges (one per periodic capture and side; dashed = side −, solid = side +; color = the captured component x_i), ${V.stats.veinPts} vein matings; end mating f ⊔ g(1 − θ) obstructed for ${V.stats.obstructedEnd} edge(s) (those go straight from f to the capture's center)`; }
    else { const T = WEBS.buildT(P, n, {}), by = {};
      for (const d of T.dots) { const u = toP(d); if (!u) continue; const col = d.part === 'ring' ? rgb(pal[((d.comp === 0 ? n : d.comp) - 1) % 9]) : '#ffffff'; msg.dots.push({ p: u, color: col, hollow: d.periodic, r: d.part === 'ring' ? 3.2 : 2.6, title: d.th });
        if (d.part === 'ring') (by[d.comp] = by[d.comp] || []).push({ t: d.t, u }); }
      for (const k in by) { by[k].sort((a, b) => a.t - b.t); msg.paths.push({ pts: by[k].map(q => q.u), color: rgb(pal[((+k === 0 ? n : +k) - 1) % 9]), width: 1.1 }); }
      const st = T.stats; txt = `T′_f of center ${lab}: ${st.placed} points placed (ring angles ${st.ring}, tree angles ${st.tree}); pruned in the critical-value sector ${st.pruned}; not placed: ${st.identified} glued matings (not handled yet), ${st.obstructed} obstructed (α rays). Colored dots: boundary of the periodic Fatou component x_i, joined in the order of the internal angle; white: tree points; hollow: periodic angle (center of the mating component as stand-in).`; }
    $('status').textContent = $('status').textContent.replace(/\n[^\n]*computing…$/, '') + '\n' + txt;
    if (hyp) txt += '\n(disk model: each point is being located in the disk; the count placed follows)';
    $('status').textContent = $('status').textContent.replace(/\n\(disk model:[^\n]*$/, '') + (hyp ? '\n(disk model: each point is being located in the disk; the count placed follows)' : '');
    $('frame').contentWindow.postMessage(msg, '*');
  }
  window.E96TEST_web = webShow;
  window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'webDone') $('status').textContent = $('status').textContent.replace(/\n\(disk model:[^\n]*$/, '') + `\n${d.id}: located in the disk ${d.ok} of ${d.n} points (${d.ms} ms)`; });
  window.addEventListener('message', ev => { const d = ev.data; if (d && d.e96 === 'webReq' && cur) webShow(d.kind, +d.label); });
  const GLN = {}; function loadGL(n) { if (n < 3 || n > 9) return Promise.resolve(null); if (!GLN[n]) GLN[n] = fetch(`models/Gn/GL${n}.json`).then(r => r.ok ? r.json() : null).catch(() => null); return GLN[n]; }
  async function gPath(n, from, to, larger) {            // shortest path between two centers of G_n or G^larger_n (labels), or null
    const G = larger ? await loadGL(n) : await loadG(n); if (!G) return null; const L = G.labels, s = L.indexOf(from), t = L.indexOf(to); if (s < 0 || t < 0) return null;
    const adj = L.map(() => new Set()); for (const e of G.edges) if (e.b !== null && e.b >= 0 && e.a !== e.b) { adj[e.a].add(e.b); adj[e.b].add(e.a); }
    const prev = L.map(() => -2), q = [s]; prev[s] = -1; for (let h = 0; h < q.length && prev[t] === -2; h++) for (const w of adj[q[h]]) if (prev[w] === -2) { prev[w] = q[h]; q.push(w); }
    if (prev[t] === -2) return null; const out = []; for (let v = t; v !== -1; v = prev[v]) out.push(L[v]); return out.reverse();
  }
  window.E96TEST_gpath = gPath;
  window.E96TEST_gpathL = (n, a, b) => gPath(n, a, b, true);
  async function evenPath(n, lab) {              // shortest path in G_n with strictly more factors of 2 at each step, to 2^(n-1)
    const G = await loadG(n); if (!G) return null; const L = G.labels, v2 = k => { let v = 0; while (k > 0 && k % 2 === 0) { k /= 2; v++; } return v; };
    const adj = L.map(() => new Set()); for (const e of G.edges) if (e.b !== null && e.b >= 0) { adj[e.a].add(e.b); adj[e.b].add(e.a); }
    const s = L.indexOf(lab), t = L.indexOf(2**(n - 1)); if (s < 0 || t < 0) return null;
    const prev = new Map([[s, -1]]), q = [s];
    while (q.length) { const i = q.shift(); if (i === t) break; for (const j of adj[i]) if (!prev.has(j) && v2(L[j]) > v2(L[i])) { prev.set(j, i); q.push(j); } }
    if (!prev.has(t)) return []; const path = []; for (let i = t; i !== -1; i = prev.get(i)) path.unshift(L[i]); return path;
  }
  function parseC(mk) {                         // the polynomial c of a center card (census lines 'c = re +/- im i')
    if (mk.pc) return mk.pc.map(Number);
    const t = (mk.lines || []).join('\n').match(/c = ([-+]?[\d.eE-]+) ([+-]) ([\d.eE-]+)i/); return t ? [Number(t[1]), (t[2] === '-' ? -1 : 1)*Number(t[3])] : null;
  }
  // ---- mating calculator (mating.js; REGISTRATION addendum 2026-11-10, checks M1-M5 in log.md)
  function doMate(cf, n, lab, text, out) {
    out = out || { set textContent(t) { $('status').textContent = t; } };
    const a = PM.parseAngle(text); if (!a || !cf) { out.textContent = 'enter an angle p/q or binary, e.g. 3/7 or (011)'; return; }
    const g = MATE.pcfFromAngle(a), m = MATE.mate(cf, g.c, cur.preper ? { preper: true } : {}), gname = `g = ${g.kind === 'centre' ? 'center' : g.kind} of angle ${a.text} (c = ${PM.fmt(g.c, 6)})`;
    if (g.kind === 'misiurewicz' && g.moved > 0.05) { out.textContent = `g not found: the parameter ray of ${a.text} did not land well enough (Newton moved ${g.moved.toExponential(1)} from the ray's end)`; return; }
    if (!m.ok) { out.textContent = `not converged: ${m.why} (${gname})`; return; }
    const ch = cur.preper ? MATE.toChartPP(m, cur.family) : MATE.toChart(m), label = `${lab} ⊔ ${a.text}`;
    if (cur.preper && !ch) { out.textContent = `${label}: converged, but the result is at ∞ of this chart`; return; }
    if (!ch || (!cur.preper && cur.n !== n)) { out.textContent = `f ⊔ g lies in Per_${n}; open Per_${n} to place it (coming next)`; return; }
    let msg;
    if (cur.kind === 'plane' || cur.preper) msg = { p: ch.p };
    else if (cur.kind === 'torus') { const L = PM.torusLocate(ch.x, ch.y); if (!L) { out.textContent = 'torus point not found'; return; } msg = { p: L.u }; }
    else msg = { x: ch.x, y: ch.y };
    $('frame').contentWindow.postMessage(Object.assign({ e96: 'mark', label }, msg, VG ? { vg: VG.id, vi: VG.end } : {}), '*');
    handleParam(Object.assign({ e96: 'param', label, keepCard: true }, msg));
    const base = `${label}: converged in ${m.iters} steps, residual ${m.residual.toExponential(1)}; ${gname}`;
    out.textContent = base + (cur.kind === 'hyperbolic' ? ' (locating it in the disk…)' : ' (yellow marker)');
    if (cur.kind === 'hyperbolic') MATEOUT = { out, base, label };
  }
  let MATEOUT = null;
  window.addEventListener('message', ev => {         // the hyperbolic viewer's answer to 'mark' (chart inversion, M6)
    const d = ev.data; if (!d || d.e96 !== 'markDone') return;
    if (!d.ok && (!MATEOUT || d.label !== MATEOUT.label)) { $('status').textContent += `\nvein point ${d.label}: not located in the disk (chart residual ${d.res != null ? d.res.toExponential(1) : '?'})`; return; }
    if (!MATEOUT || d.label !== MATEOUT.label) return;
    MATEOUT.out.textContent = MATEOUT.base + (d.ok ? ` (yellow star in the disk; chart residual ${d.res.toExponential(1)})`
      : ` (not located in the disk${d.res != null ? ': best chart residual ' + d.res.toExponential(1) : ''})`);
    MATEOUT = null;
  });
  // jump to the polynomial with label lab in Per_n (retries until the model has loaded and answers with its card)
  let GOTO = null;
  function viewIn(n, lab) {
    choose('per' + n); clearInterval(GOTO && GOTO.t); let tries = 0;
    GOTO = { lab: String(lab), t: setInterval(() => { tries++; if (tries > 120) { clearInterval(GOTO.t); GOTO = null; return; }
      try { $('frame').contentWindow.postMessage({ e96: 'goto', label: lab }, '*'); } catch (e) {} }, 1500) };
  }
  // puncture card (REGISTRATION addendum 2026-11-12 (t)): what happens to the marked cycle near the puncture. Plane / torus models: the maps at the
  // puncture's chart point displaced by 1e-3 and 1e-5; disk models: the map at the census loop point (the marker's own x, y).
  // addendum (y): active rescaling limit of each center sharing the puncture (2026-11-15)
  async function rescaleLines(mk, n) {
    let labs = mk.labels || (mk.thetas ? mk.thetas.filter(k => k % 2 === 0) : []); if (!labs.length && mk.thetas) labs = mk.thetas; if (!labs.length || n < 2 || n > 9) return;
    const D = await loadPoly(n); if (!D) return; const out = [], Q = 2**n - 1, key = mk.title;
    for (const L of labs) { const P = D.find(q => String(q.label) === String(L)) || D.find(q => q.ks.includes(+L)); if (!P) { out.push(`  ${L}: no polynomial data`); continue; }
      const [p, q] = P.limb, a = P.ks.map(k => RESC.active(n, k, p, q)), A = a[0], R = A.rabbit, RQ = 2**q - 1, rab = R ? `R_${p}/${q} = (${R[0]}/${RQ}, ${R[1]}/${RQ})` : `R_${p}/${q}`;
      if (A.kind === 'tuned' && A.m === 1) out.push(`  f = ${P.label}: the rabbit ${rab} itself (g = z²): active rescaling limit z² ⊔ C, in Per_1(1) ∩ Per_1(0); rescaling period q = ${q}`);
      else if (A.kind === 'tuned') { const m = A.m, mq = 2**m - 1, inner = a.map(x => x.inner).sort((x, y) => x - y); let G = null; try { const Dm = await loadPoly(m); G = Dm && Dm.find(g => g.ks.includes(inner[0])); } catch (e) {}
        out.push(`  f = ${P.label} = ${rab} ⊥ g, g = ${G ? 'center ' + G.label + ' of period ' + m : 'the period-' + m + ' center'} (angles ${inner.map(k => k + '/' + mq).join(', ')}): active rescaling limit g ⊔ C, in Per_1(1) ∩ Per_${m}(0); rescaling period q = ${q}`); }
      else if (A.kind === 'dyadic') out.push(`  f = ${P.label}: in the decoration of ${rab} at the dyadic t = ${A.l}/${2**A.k}: active rescaling limit t ⊔ C, t = the Misiurewicz polynomial of angle ${A.l}/${2**A.k} (critical orbit reaches β after ${A.k} step${A.k === 1 ? '' : 's'}${A.l === 1 && A.k === 1 ? '; t = z² − 2' : ''}), in Per_1(1) ∩ PrePer_{${A.k},1} [this label is E96's reading]; rescaling period q = ${q}`);
      else out.push(`  f = ${P.label}: not decided (${A.kind}${A.why ? ': ' + A.why : ''})`); }
    if (!$('dct').innerHTML.includes(String(key).replace(/&/g, '&amp;').replace(/</g, '&lt;').slice(0, 30))) return;      // another card was opened meanwhile
    const el = document.createElement('div'); el.id = 'resc'; el.style.cssText = 'white-space:pre-wrap;margin-top:4px';
    el.textContent = 'Active rescaling limit (what survives in the sphere of the critical value; C = cauliflower z² + 1/4), from the angles of each center sharing the puncture:\n' + out.join('\n'); $('dct').appendChild(el); window.E96RESC = out;
  }
  function punctLines(mk) {
    const out = [], maps = [];
    try {
      if (cur.kind === 'hyperbolic') { if (M) maps.push(['at the census loop point (next to the puncture)', M]); }
      else if (mk.p) for (const e of [1e-3, 1e-5]) { let Mx = null; try { Mx = PM.mapFrom(cur.family, cur.n, { p: [mk.p[0] + e*Math.cos(0.7), mk.p[1] + e*Math.sin(0.7)] }); } catch (err) {} if (Mx && isFinite(Mx.omega[0] + Mx.omega[1])) maps.push([`at distance ${e} from the puncture (chart coordinate)`, Mx]); }
      for (const [nm, Mx] of maps) { const I = PM.punctureInfo(Mx);
        out.push(`— ${nm}:`);
        out.push(I.clusters.length ? '  marked points that have nearly collided: ' + I.clusters.map((c, i) => '{' + c.map(k => 'a' + k).join(', ') + '} (diameter ' + I.diam[i].toExponential(1) + ')').join(', ') + (I.minOther !== null ? `; all other marked distances ≥ ${I.minOther.toExponential(1)}` : '')
                                 : `  no marked points have collided (smallest marked distance ${I.minOther !== null ? I.minOther.toExponential(1) : '?'})`);
        out.push(`  free critical point ω: nearest marked point a${I.omega.i} at ${I.omega.d.toExponential(1)}; its value f(ω): nearest a${I.value.i} at ${I.value.d.toExponential(1)}   (a0 = marked critical point, a1 = marked critical value; distances are chordal)`);
        if (I.fixed) out.push('  fixed points: ' + I.fixed.map(f => `z = ${PM.fmt(f.z, 4)}, multiplier ${f.mult ? PM.fmt(f.mult, 4) + ' (|·| = ' + PM.cabs(f.mult).toExponential(2) + ')' : '?'}`).join(';  ')); }
    } catch (e) { out.push('(puncture data not computed: ' + e.message + ')'); }
    return out;
  }
  // bitransitive card (REGISTRATION addendum 2026-11-12 (v)): the captures f ^ theta of the clicked component; a click highlights the attached part
  const negA = a => { const m = String(a).split('/'); return `−${+m[1] - +m[0]}/${m[1]}`; };      // theta = -(q - p)/q mod 1 (2026-11-12: show both)
  function btCard(mk) {
    const esc = t => String(t).replace(/&/g, '&amp;').replace(/</g, '&lt;'), src = mk.src || [], n = cur.n;
    $('dct').innerHTML = '<b>' + esc(mk.title) + '</b>\n' + esc(`${src.length} periodic capture${src.length === 1 ? '' : 's'} f ^ θ land here (f = polynomial label, θ = the capture's ray, also written as −(1 − θ); [component, side]):\n` + src.map(s => `  ${s.f} ^ ${s.angle} = ${s.f} ^ ${negA(s.angle)}   [x${s.i}, ${s.side}]`).join('\n') + '\n' + mk.lines.join('\n'));
    // addendum (x): core entropies of f and of g = the period-n polynomial of angle 1 - theta; name = the capture minimising (min, max, label, theta)
    (async () => { const D = await loadPoly(n), Q = 2**n - 1, r9 = v => Math.round(v*1e9), rows = src.map(s => { const aq = String(s.angle).split('/').map(Number), num = Math.round(aq[0]*Q/aq[1]), gk = Q - num, G = D && D.find(q => q.ks.indexOf(gk) >= 0), F = D && D.find(q => String(q.label) === String(s.f));
        const hf = F ? ENT.core(F.ks[0], Q).h : NaN, hg = ENT.core(gk, Q).h; return { s, g: G ? G.label : `(${gk}/${Q})`, hf, hg, key: [r9(Math.min(hf, hg)), r9(Math.max(hf, hg)), +s.f, num] }; });
      if (rows.some(r => !isFinite(r.hf))) return; const cmp = (a, b) => { for (let i = 0; i < 4; i++) if (a.key[i] !== b.key[i]) return a.key[i] - b.key[i]; return 0; }, best = rows.slice().sort(cmp)[0];
      const ties = new Set(rows.filter(r => r.key[0] === best.key[0] && r.key[1] === best.key[1]).map(r => [String(r.s.f), String(r.g)].sort().join('|'))).size,   /* distinct unordered pairs {f, g}: f ^ g and g ^ f are one name */ lowF = best.hf <= best.hg, nm = `${lowF ? best.s.f : best.g} ^ [${lowF ? best.g : best.s.f}]   (polynomial labels, lower entropy first; as a capture: ${best.s.f} ^ ${best.s.angle})`;
      const el = document.createElement('div'); el.style.cssText = 'white-space:pre-wrap;font-size:12px;margin-top:4px';
      el.textContent = `Name by lowest core entropy: ${nm}\n  rule: minimize min(h(f), h(g)), then max(h(f), h(g)), then the label of f, then θ` + (ties > 1 ? `; the entropy minimum is shared by ${ties} different pairs {f, g}, so the choice among them is only by label` : '; the pair {f, g} with the entropy minimum is unique') +
        `\nCore entropies (g = polynomial of angle 1 − θ; f ^ θ = f ^ g = g ^ f as unmarked maps):\n` + rows.map(r => `  ${r.s.f} ^ ${r.s.angle}:  h(f = ${r.s.f}) = ${r.hf.toFixed(6)},  h(g = ${r.g}) = ${r.hg.toFixed(6)}`).join('\n');
      { const names = [...new Set(rows.map(r => { const aq = String(r.s.angle).split('/').map(Number), k = Math.round(aq[0]*Q/aq[1]), G2 = D.find(q => q.ks.indexOf(k) >= 0); return G2 ? +G2.label : NaN; }).filter(isFinite))].sort((a, b) => a - b), prs = []; for (let i = 0; i < names.length; i++) for (let j = i + 1; j < names.length; j++) prs.push(names[i] + '–' + names[j]);
        el.textContent += `\nG^larger_${n} edges from this map: ${prs.length ? prs.join(', ') : 'none'}   (each capture f ^ θ is named by g = the center with angle θ, as in G_${n}; any two names of the same map are joined)`; window.E96BTGL = prs; }
      $('dct').appendChild(el); window.E96BTNAME = { name: nm, ties, rows: rows.map(r => [r.s.f, r.s.angle, r.g, r.hf, r.hg]) }; })();
    const B = $('dcb'); B.innerHTML = ''; const note = document.createElement('div'); note.style.cssText = 'width:100%;font-size:11px;color:#555;margin:2px 0';
    note.textContent = 'Highlight (experimental rule): each capture is attached to the corner of the component nearest to its mating f ⊔ g(1 − θ); − and + of one (f, x_i) at two corners: the triangle between them; otherwise the two hexants at that corner.'; B.appendChild(note);
    const res = document.createElement('div'); res.style.cssText = 'width:100%;font-size:11px;margin-top:3px;white-space:pre-wrap';
    const btn = (txt, fn) => { const b = document.createElement('button'); b.className = 'sm'; b.textContent = txt; b.onclick = fn; B.appendChild(b); };
    const run = async (label, entries) => { res.textContent = 'computing…'; const D = await loadPoly(n), pts = [], miss = [];
      for (const s of entries) { const P = D && D.find(q => q.label === s.f); if (!P) { miss.push(s.f); continue; } const q = WEBS.place([Number(P.c_str[0]), Number(P.c_str[1])], PM.parseAngle(s.angle));
        if (!q.ok) { miss.push(`${s.f} ^ ${s.angle}: ${q.why.slice(0, 40)}`); continue; } let u = q.p; if (cur.kind === 'hyperbolic') u = { x: q.x, y: q.y }; else if (!u && cur.kind === 'torus') { const L = PM.torusLocate(q.x, q.y); u = L ? L.u : null; } if (u) pts.push(u); else miss.push(`${s.f} ^ ${s.angle}: not located`); }
      BTKEY = label; BTMISS = miss; $('frame').contentWindow.postMessage({ e96: 'btHL', pts, key: label }, '*'); if (!pts.length) res.textContent = `${label}: no mating found (${miss.join('; ')})`; };
    BTRES = res; const groups = {}; for (const s of src) (groups[s.f + '|' + s.i] = groups[s.f + '|' + s.i] || []).push(s);
    for (const k in groups) { const G = groups[k]; btn(`${G[0].f} ^ {${G.map(s => s.angle).join(', ')}}  [x${G[0].i}]`, () => run(`${G[0].f} ^ {${G.map(s => s.angle).join(', ')}}`, G)); }
    if (src.some(s => groups[s.f + '|' + s.i].length > 1)) for (const s of src) btn(`${s.f} ^ ${s.angle} (${s.side})`, () => run(`${s.f} ^ ${s.angle}`, [s]));
    btn('no highlight', () => { res.textContent = ''; $('frame').contentWindow.postMessage({ e96: 'btHL', pts: [] }, '*'); }); B.appendChild(res);
  }
  let BTRES = null, BTKEY = '', BTMISS = [];
  window.addEventListener('message', ev => { const d = ev.data; if (!d || d.e96 !== 'btHLdone' || !BTRES) return; const ks = [...new Set(d.info.map(x => x.k))];
    if (!d.info.length) { BTRES.textContent = `${d.key}: the mating point could not be placed in this model` + (BTMISS.length ? `\nnot used: ${BTMISS.join('; ')}` : ''); return; }
    BTRES.textContent = `${d.key}: ` + d.info.map(x => `corner ${x.k} (mating at ${x.d.toExponential(1)} from it; next corner ${x.next.toExponential(1)})`).join('; ') + (ks.length >= 2 ? ' → the triangle between the two corners' : ' → the two hexants at that corner') + (BTMISS.length ? `\nnot used: ${BTMISS.join('; ')}` : ''); });
  function showMarker(mk) {
    setTimeout(() => { try { addAlso(mk); } catch (e) {} }, 0);   // MERGE addendum X (after the card's own buttons)
    if (GOTO && mk.label === GOTO.lab) { clearInterval(GOTO.t); GOTO = null; }
    const n = mk.n || cur.n, D = 2**n - 1, esc = t => String(t).replace(/&/g, '&amp;').replace(/</g, '&lt;');
    $('dct').innerHTML = '<b>' + esc(mk.title) + '</b>\n' + esc(mk.lines.join('\n'));
    if ((mk.kind === 'poly' && cur.preper) || mk.kind === 'mis') {        // addendum (ai): Misiurewicz card
      const k = mk.kind === 'mis' ? mk.k : cur.preper.k, nn = mk.kind === 'mis' ? mk.mn : cur.preper.n;
      const angL = (mk.lines || []).find(l => /external angles/.test(l)), angs = angL ? (angL.replace(/^.*: /, '').match(/\d+\/\d+/g) || []) : [];
      if (angs.length) { try { const t0 = angs.slice().sort((x, y) => { const [a1, b1] = x.split('/').map(Number), [a2, b2] = y.split('/').map(Number); return a1/b1 - a2/b2; })[0];
          const I = ADDR.misInfo(t0, k, nn, angs.length); if (I) $('dct').innerHTML += '\n' + esc(I.lines.join('\n')); } catch (e) { $('dct').innerHTML += '\n' + esc('(card data not available: ' + e.message + ')'); } }
      const c = mk.c || mk.p, z = []; if (c) { let w = [0, 0]; for (let i = 0; i <= k + nn; i++) { z.push(`z${i} = ${PM.fmt(w, 6)}`); w = PM.cadd(PM.cmul(w, w), c); } $('dct').innerHTML += '\n' + esc('critical orbit of z² + c: ' + z.join(', ')); }
      if (mk.kind === 'poly') { $('dcb').innerHTML = ''; const b = document.createElement('button'); b.className = 'sm'; b.textContent = 'Show in Per_1'; b.onclick = () => showInPer1(mk.c, mk.label); $('dcb').appendChild(b); $('dcard').style.display = 'block'; return; }
    }
    if (cur.preper) { $('dcb').innerHTML = ''; $('dcard').style.display = 'block'; return; }
    if (mk.kind === 'mis') { const B0 = $('dcb'); B0.innerHTML = ''; const id = `pp${mk.k}${mk.mn}`;     // addendum (ad): Misiurewicz point of Per_1 -> PrePer_{k,n}
      if (man.models.some(q => q.id === id)) { const b = document.createElement('button'); b.className = 'sm'; b.textContent = `Open in PrePer_{${mk.k},${mk.mn}}`;
        b.onclick = async () => { const C = await fetch(`models/census_${id}.json`).then(r => r.json()), c = mk.p, P = C.centers.find(q => Math.hypot(q.c[0] - c[0], q.c[1] - c[1]) < 1e-8);
          if (!P) { $('status').textContent += `\nnot found in the PrePer_{${mk.k},${mk.mn}} census`; return; } choose(id); handleParam({ e96: 'param', p: P.p, label: P.title, marker: Object.assign({ kind: 'poly' }, P) });
          let tries = 0; const t = setInterval(() => { if (++tries > 12) { clearInterval(t); return; } try { $('frame').contentWindow.postMessage({ e96: 'mark', label: P.label, p: P.p, go: true }, '*'); } catch (e) {} }, 900); };
        B0.appendChild(b); }
      $('dcard').style.display = 'block'; return; }   // PrePer pages: census card only (Per_n tools do not apply)
    if (mk.kind === 'puncture') { const extra = punctLines(mk); if (extra.length) $('dct').innerHTML += '\n' + esc(extra.join('\n')); }
    if (mk.kind === 'puncture') rescaleLines(mk, n);
    if (mk.kind === 'bitrans') { btCard(mk); $('dcard').style.display = 'block'; return; }
    const B = $('dcb'); B.innerHTML = '';
    const btn = (txt, fn) => { const b = document.createElement('button'); b.className = 'sm'; b.textContent = txt; b.onclick = fn; B.appendChild(b); };
    if (n >= 2) {
      if (mk.kind === 'centre') {
        const lab = mk.ks ? mk.ks.find(k => k % 2 === 0) ?? mk.ks[0] : +mk.label;
        if (n !== cur.n && man.models.some(q => q.id === 'per' + n && !q.placeholder))
          btn(`View in Per_${n}`, () => viewIn(n, lab));
        if (cur.n >= 3 && n === cur.n && n <= 8) {           // V_f / T'_f, beta (REGISTRATION addendum (u)); plane, torus and (2026-11-12) disk models
          btn('V_f: veins to its captures (beta)', () => webShow('V', +lab)); btn("T′_f: ringed tree in Per_" + n + ' (beta)', () => webShow('T', +lab));
          btn('clear V / T′', () => { $('frame').contentWindow.postMessage({ e96: 'webClear' }, '*'); }); }
        btn('Polynomial card: Hubbard tree, rays, addresses', () => overlay(`Per_${n}: polynomial ${lab}`, [[`${lab}/${D}`, `poly/index.html#n=${n}&label=${lab}`]]));
        btn('Obstruction Γ(θ) of its puncture', () => overlay(`Thurston obstruction Γ(θ), θ = ${lab}/${D}`, [[`θ = ${lab}/${D}`, `obstruction/index.html#p=${lab}&q=${D}`]]));
        const mrow = document.createElement('div'); mrow.style.cssText = 'width:100%;margin-top:4px';
        mrow.innerHTML = 'Mate with g of angle <input class="mang" size="9" placeholder="e.g. 1/7"> <button class="sm mbtn">f ⊔ g</button> <span class="mres"></span>';
        B.appendChild(mrow);
        const cf = parseC(mk);
        mrow.querySelector('.mbtn').onclick = () => doMate(cf, n, lab, mrow.querySelector('.mang').value, mrow.querySelector('.mres'));
        mrow.querySelector('.mang').addEventListener('keydown', e => { if (e.key === 'Enter') mrow.querySelector('.mbtn').click(); });
        if (n >= 3 && n <= 9) {                       // shortest path in G_n from this center to another one (2026-11-12); BFS, edges unweighted
          const row = document.createElement('div'); row.style.cssText = 'width:100%;margin-top:4px';
          row.innerHTML = `Shortest path in <select class="gwhich">${n >= 5 ? `<option value="0">G<sub>${n}</sub> (tip captures)</option>` : ''}<option value="1">G^larger_${n} (any shared capture)</option></select> from ${lab} to <input class="gto" size="4" placeholder="label"> <button class="sm gbtn">show</button> <button class="sm gclr">clear</button> <span class="gres"></span>`; B.appendChild(row);
          const run = async () => { const to = parseInt(row.querySelector('.gto').value, 10), res = row.querySelector('.gres'); res.textContent = '';
            const path = isFinite(to) ? await gPath(n, +lab, to, row.querySelector('.gwhich').value === '1') : null; if (!path) { res.textContent = isFinite(to) ? ` no path (is ${to} a period-${n} center label?)` : ''; $('frame').contentWindow.postMessage({ e96: 'gpath', labels: [] }, '*'); return; }
            res.append(` ${path.length - 1} edge${path.length === 2 ? '' : 's'}: `); path.forEach((L, i) => { const a = document.createElement('a'); a.href = '#'; a.textContent = L; a.style.margin = '0 3px';
              a.onclick = ev => { ev.preventDefault(); $('frame').contentWindow.postMessage({ e96: 'goto', label: L }, '*'); }; if (i) res.append('→'); res.appendChild(a); });
            $('frame').contentWindow.postMessage({ e96: 'gpath', labels: path }, '*'); };
          row.querySelector('.gbtn').onclick = run; row.querySelector('.gto').addEventListener('keydown', e => { e.stopPropagation(); if (e.key === 'Enter') run(); });
          row.querySelector('.gclr').onclick = () => { row.querySelector('.gres').textContent = ''; $('frame').contentWindow.postMessage({ e96: 'gpath', labels: [] }, '*'); }; }
        if (n >= 5) evenPath(n, lab).then(path => { if (!path) return; const d = document.createElement('div'); d.style.cssText = 'width:100%;margin-top:4px';
          d.innerHTML = path.length ? `G<sub>${n}</sub> path to ${2**(n - 1)} (more factors of 2 at each step; click to go): ` : `no increasing G<sub>${n}</sub> path from ${lab}`;
          path.forEach((L, i) => { const a = document.createElement('a'); a.href = '#'; a.textContent = L; a.style.margin = '0 3px';
            a.onclick = ev => { ev.preventDefault(); $('frame').contentWindow.postMessage({ e96: 'goto', label: L }, '*'); }; if (i) d.append('→'); d.appendChild(a); });
          B.appendChild(d); });
      } else {
        let labs = mk.labels || (mk.thetas ? mk.thetas.filter(k => k % 2 === 0) : []);
        if (!labs.length && mk.thetas) labs = mk.thetas;
        const openObs = () => overlay(`Puncture ${mk.label}: Thurston obstruction Γ(θ) (θ = an angle of a center sharing it)`,
          labs.map(L => [`θ = ${L}/${D}`, `obstruction/index.html#p=${L}&q=${D}`]));
        btn("Thurston obstruction Γ(θ)", openObs);
        btn('Polynomial cards of the sharing centers', () => overlay(`Puncture ${mk.label}: polynomials sharing it`, labs.map(L => [`${L}`, `poly/index.html#n=${n}&label=${L}`])));
      }
    }
    $('dcard').style.display = 'block';
  }
  $('dmin').onclick = () => { $('dside').classList.toggle('min'); $('dmin').textContent = $('dside').classList.contains('min') ? '+' : '–'; };
  if ($('right').clientWidth < 900) $('dmin').onclick();
  window.addEventListener('hashchange', () => { const h2 = location.hash.slice(1); if (man.models.some(m => m.id === h2 && !m.placeholder) && (!cur || cur.id !== h2)) choose(h2); });
  const h = location.hash.slice(1); choose(man.models.some(m => m.id === h && !m.placeholder) ? h : (man.models.some(m => m.id === 'about') ? 'about' : 'per1'));   // no hash: the About page (2026-11-25)
  document.querySelector('#top h1').style.cursor = 'pointer'; document.querySelector('#top h1').title = 'About this atlas'; document.querySelector('#top h1').onclick = () => choose(man.models.some(m => m.id === 'about') ? 'about' : 'per1');
})().catch(e => { document.getElementById('status').textContent = 'error: ' + e.message; console.error(e); });
