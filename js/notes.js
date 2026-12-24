// Accuracy notes shown on the page, by model id (runs/2026-12-13-df64/item5/acc/R2_report.md). The texts live only here: a family with
// an entry shows its note, any other page shows none. The box lies over the pane (absolute, no layout effect) and lets clicks through.
(function () {
  'use strict';
  var DEEP = "At a small share of parameters of this page the map's coefficients are computed less accurately, and very deep zooms ";
  var TEXT = {
    mg0_3: "At some parameters of this page the map's coefficients are computed less accurately. Single points can have a wrong color even without zooming in, and at a small share of parameters, very deep zooms can show a mostly wrong picture.",
    mg4_0: DEEP + 'can show mostly wrong colors.',
    mg3_3: DEEP + 'may be inaccurate. Very close to the two points marked M1 the picture can be wrong at any zoom.'
  };
  var CSS = 'position:absolute;left:6px;bottom:30px;z-index:2;box-sizing:border-box;width:min(460px,max(220px,calc(100% - 330px)));padding:5px 8px;' +
    'font:12px/1.4 -apple-system,system-ui,sans-serif;color:#2b2b2b;background:rgba(255,248,220,.95);border:1px solid #b9a400;border-radius:4px;pointer-events:none';
  // Second line, about the dynamical plane (item5/acc/DOTS_PAGES.md; owner 2026-12-22: on all 20 pages): shown in that pane, above its two buttons (#vin, #cen), left of its control panel.
  var DOTS = {}, D1 = 'At deep zoom the white dots of the ', D2 = ' cycle can be in the wrong place on some maps.';
  ('per6 per7 per8 per9').split(' ').forEach(function (k) { DOTS[k] = D1 + 'marked' + D2; });
  ('pp33 pp41 pp42 pp52 pp24 pp25 pp26 pp34 pp35 pp43 pp44 pp51 pp53 pp61 pp62').split(' ').forEach(function (k) { DOTS[k] = D1 + 'landing' + D2; });
  DOTS.slice = D1 + 'attracting' + D2;
  var CSS2 = 'position:absolute;left:6px;bottom:104px;z-index:2;box-sizing:border-box;width:min(460px,max(190px,calc(100% - 262px)));padding:3px 7px;' +
    'font:11px/1.35 -apple-system,system-ui,sans-serif;color:#2b2b2b;background:rgba(255,248,220,.95);border:1px solid #b9a400;border-radius:4px;pointer-events:none';
  function dots(id) {
    var h = document.getElementById('right'), el = document.getElementById('dotnote'), t = Object.prototype.hasOwnProperty.call(DOTS, id) ? DOTS[id] : null;
    if (!h || !t) { if (el) el.remove(); return; }      // plane.html opened alone has no dynamical pane
    if (!el) { el = document.createElement('div'); el.id = 'dotnote'; el.setAttribute('role', 'note'); el.style.cssText = CSS2; h.appendChild(el); }
    el.textContent = t;
  }
  function show(host, id) {      // host: a positioned element that covers the pane
    var el = document.getElementById('accnote'), t = Object.prototype.hasOwnProperty.call(TEXT, id) ? TEXT[id] : null;
    dots(id);
    if (!t) { if (el) el.remove(); return; }
    if (!el) { el = document.createElement('div'); el.id = 'accnote'; el.setAttribute('role', 'note'); el.style.cssText = CSS; host.appendChild(el); }
    el.textContent = t;
  }
  window.SITENOTE = { TEXT: TEXT, DOTS: DOTS, show: show };
})();
