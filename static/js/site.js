/* MINT project page: interactive pieces. Every number comes from the MIDL 2027 submission
   (Table 1, Figures 3-6 and the case-study heatmap). */
(function () {
  'use strict';
  var U = window.UI, $ = U.$, s = U.s, h = U.h;
  var METHODS = ['ST-Net', 'Hist2ST', 'BLEEP', 'MERGE', 'STEM', 'MINT'];
  var MCOL = { 'ST-Net': '#EAA24C', 'Hist2ST': '#8E3FB0', 'BLEEP': '#B3A6E6', 'MERGE': '#1A9E8F', 'STEM': '#6A9AB0', 'MINT': '#E07B62' };
  var COHORTS = ['IDC', 'PAAD', 'PRAD', 'SKCM'];
  var CNAME = { IDC: 'breast', PAAD: 'pancreas', PRAD: 'prostate', SKCM: 'skin' };
  // HVG@50, mean and SD over three seeds: [PCC, sd, MSE, sd, MAE, sd] per method in METHODS order
  var T = {
    IDC: [[.551, .01, 2.981, .28, 1.276, .06], [.305, .11, 2.863, .39, 1.266, .09], [.519, .00, 2.434, .04, 1.122, .01], [.530, .01, 2.363, .05, 1.142, .01], [.434, .00, 2.800, .06, 1.206, .02], [.585, .00, 2.329, .06, 1.115, .01]],
    PAAD: [[.366, .03, 2.042, .27, 1.013, .06], [.248, .04, 1.336, .21, .872, .07], [.412, .03, 1.130, .26, .786, .09], [.374, .04, 1.158, .21, .805, .06], [.233, .02, 1.714, .21, .937, .05], [.453, .02, 1.102, .20, .777, .06]],
    PRAD: [[.287, .02, .629, .03, .572, .02], [.323, .01, .561, .00, .556, .01], [.346, .01, .574, .02, .547, .01], [.352, .01, .533, .02, .543, .01], [.207, .02, .822, .01, .620, .01], [.402, .02, .516, .01, .539, .00]],
    SKCM: [[.661, .01, 2.411, .08, 1.023, .02], [.523, .00, 2.237, .08, 1.063, .02], [.650, .00, 1.546, .05, .923, .02], [.594, .01, 1.763, .03, 1.006, .01], [.461, .02, 2.249, .17, 1.058, .04], [.694, .01, 1.260, .09, .817, .03]]
  };
  var MET = { PCC: 0, MSE: 2, MAE: 4 };
  function f3(v) { return v.toFixed(3); }

  /* ---------- hero demo: which spots become neighbors ---------- */
  (function () {
    var host = $('demo'); if (!host) return;
    var TYPES = ['core', 'margin', 'stroma'], TCOL = ['#C8507A', '#F2A65A', '#CFC3E8'];
    var COLS = 24, ROWS = 11, K = 8, KDESC = 6;
    var seed = 7; function rnd() { seed = (seed * 16807) % 2147483647; return (seed - 1) / 2147483646; }
    function gauss() { var u = rnd() || 1e-9, v = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); }
    var nests = [[5.6, 5.0, 2.9, 2.6], [17.4, 5.6, 3.4, 2.5]];
    var P = [];
    for (var r = 0; r < ROWS; r++) for (var c = 0; c < COLS; c++) {
      var x = c + (r % 2 ? .5 : 0), y = r * .866, t = 2;
      nests.forEach(function (n) { var d = Math.sqrt(Math.pow((x - n[0]) / n[2], 2) + Math.pow((y - n[1] * .866) / (n[3] * .866), 2)); if (d < .62) t = 0; else if (d < 1.05 && t > 1) t = 1; });
      P.push({ x: x, y: y, t: t });
    }
    // patch appearance: compartment signal plus heavy patch-level noise, so look-alike patches cross compartments
    // a margin patch looks like either tumor or stroma on its own; only its surroundings mark it as margin
    P.forEach(function (p) {
      var b = p.t === 0 ? [1, 0] : p.t === 2 ? [0, 1] : (rnd() < .5 ? [1, 0] : [0, 1]);
      p.a = b.map(function (v) { return v + .15 * gauss(); });
    });
    function d2(a, b) { var z = 0; for (var i = 0; i < a.length; i++) z += (a[i] - b[i]) * (a[i] - b[i]); return z; }
    function nearest(i, key, k) {
      return P.map(function (p, j) { return [j, key(P[i], p)]; }).filter(function (e) { return e[0] !== i; }).sort(function (a, b) { return a[1] - b[1]; }).slice(0, k).map(function (e) { return e[0]; });
    }
    P.forEach(function (p, i) { p.sp = nearest(i, function (a, b) { return Math.pow(a.x - b.x, 2) + Math.pow(a.y - b.y, 2); }, K); });
    // the 6 spatial neighbors that enter a spot's neighborhood average (the spot itself is the 7th member);
    // shared by the descriptor below and by the plot overlay, so both always use the same spots
    function localNbrs(i) { return P[i].sp.slice(0, KDESC); }
    P.forEach(function (p, i) {
      var w = [p].concat(localNbrs(i).map(function (j) { return P[j]; }));
      p.n = [0, 1].map(function (k) { return w.reduce(function (z, q) { return z + q.a[k]; }, 0) / w.length; });
    });
    var RULES = { 'Nearest in space': 'knn', 'Most similar patch': 'patch', 'MINT': 'mint' };
    var rule = 'MINT', q = null;
    var cache = {};
    function nbrs(i, rl) {
      var key = rl + i; if (cache[key]) return cache[key];
      var out = rl === 'knn' ? P[i].sp : rl === 'patch' ? nearest(i, function (a, b) { return d2(a.a, b.a); }, K) : nearest(i, function (a, b) { return d2(a.n, b.n); }, K);
      return (cache[key] = out);
    }
    var bestN = -1;
    P.forEach(function (p, i) {
      if (p.t !== 1 || p.x > 10) return;
      var n = nbrs(i, 'mint').filter(function (j) { return P[j].t === 1; }).length * 10 + nbrs(i, 'mint').filter(function (j) { return P[j].t === 1 && P[j].x > 12; }).length;
      if (n > bestN) { bestN = n; q = i; }
    });
    var CORAL = '#D64B48';
    var ctl = $('demo-ctl');
    var box = U.seg(ctl, Object.keys(RULES), rule, function (o) { rule = o; paint(); }, 'Neighbor rule');
    var plot = $('tissue');
    var redraw = U.responsive(plot, draw);
    var svg, edges, ring, wins, ends, R, S;
    function draw(W) {
      plot.innerHTML = '';
      S = W / (COLS + .8); R = S * .4;
      var H = (ROWS - 1) * .866 * S + S * 1.1;
      svg = s('svg', { class: 'ch', width: W, height: H, viewBox: '0 0 ' + W + ' ' + H, role: 'img', 'aria-label': 'Tissue spots colored by compartment; click a spot to see its neighbors' });
      svg.appendChild(s('rect', { x: 0, y: 0, width: W, height: H, rx: 12, fill: '#fbf3f6' }));
      wins = s('g', { 'pointer-events': 'none' }); edges = s('g', { 'pointer-events': 'none' }); var dots = s('g'); ends = s('g', { 'pointer-events': 'none' }); ring = s('g', { 'pointer-events': 'none' });
      svg.appendChild(wins); svg.appendChild(edges); svg.appendChild(dots); svg.appendChild(ends); svg.appendChild(ring);
      P.forEach(function (p, i) {
        p.px = S * .7 + p.x * S; p.py = S * .55 + p.y * S;
        var c = s('circle', { cx: p.px, cy: p.py, r: R, fill: TCOL[p.t], stroke: '#fff', 'stroke-width': 1, style: 'cursor:pointer' });
        c.addEventListener('click', function () { q = i; paint(); });
        c.addEventListener('pointerenter', function (ev) { if (ev.pointerType === 'mouse') { q = i; paint(); } });
        dots.appendChild(c);
      });
      plot.appendChild(svg); paint();
    }
    function paint() {
      if (!svg) return;
      var rl = RULES[rule], nb = nbrs(q, rl), p = P[q];
      edges.innerHTML = ''; ring.innerHTML = ''; wins.innerHTML = ''; ends.innerHTML = '';
      var col = rl === 'mint' ? '#155289' : '#3b4655';
      if (rl === 'mint') {
        // pale blue halos: the query's six spatial neighbors (and the query itself) that form its average
        [q].concat(localNbrs(q)).forEach(function (j) { wins.appendChild(s('circle', { cx: P[j].px, cy: P[j].py, r: R * 1.32, fill: 'rgba(54,163,255,.30)' })); });
        // coral overlay: query -> selected spot -> that spot's six spatial neighbors (one local step)
        var pairs = 0, seenSpoke = {}, seenEnd = {};
        var spokeG = s('g', { 'data-ov-pairs': 0 }), endG = s('g');
        nb.forEach(function (j) {
          localNbrs(j).forEach(function (m) {
            pairs++;
            var key = Math.min(j, m) + '-' + Math.max(j, m);
            if (!seenSpoke[key]) {
              seenSpoke[key] = 1;
              var dx = P[m].px - P[j].px, dy = P[m].py - P[j].py, L = Math.hypot(dx, dy) || 1, t0 = R * .45 / L;
              // short spoke: starts inside each circle so it shows across the narrow gap, leaving most of each fill visible
              spokeG.appendChild(s('line', { 'data-ov': 'spoke', x1: P[j].px + dx * t0, y1: P[j].py + dy * t0, x2: P[m].px - dx * t0, y2: P[m].py - dy * t0, stroke: CORAL, 'stroke-width': Math.max(1.6, R * .22), 'stroke-dasharray': Math.max(2, R * .2) + ' ' + Math.max(1.5, R * .14), opacity: .85 }));
            }
            if (!seenEnd[m]) {
              seenEnd[m] = 1;
              endG.appendChild(s('circle', { cx: P[m].px, cy: P[m].py, r: R * 1.16, fill: 'none', stroke: '#fff', 'stroke-width': 3, opacity: .9 }));
              endG.appendChild(s('circle', { 'data-ov': 'end', cx: P[m].px, cy: P[m].py, r: R * 1.16, fill: 'none', stroke: CORAL, 'stroke-width': 1.7, 'stroke-dasharray': '3 2' }));
            }
          });
        });
        spokeG.setAttribute('data-ov-pairs', pairs);
        ends.appendChild(spokeG); ends.appendChild(endG);
      }
      nb.forEach(function (j) {
        var a = P[j], mx = (p.px + a.px) / 2, my = (p.py + a.py) / 2 - Math.hypot(a.px - p.px, a.py - p.py) * (rl === 'knn' ? 0 : .18);
        edges.appendChild(s('path', { d: 'M' + p.px + ' ' + p.py + ' Q' + mx + ' ' + my + ' ' + a.px + ' ' + a.py, fill: 'none', stroke: col, 'stroke-width': rl === 'mint' ? 2.2 : 1.6, 'stroke-dasharray': rl === 'patch' ? '5 4' : '', opacity: .85 }));
        ring.appendChild(s('circle', { cx: a.px, cy: a.py, r: R * 1.05, fill: 'none', stroke: a.t === p.t ? col : '#cc3311', 'stroke-width': 2.4 }));
      });
      ring.appendChild(s('path', { d: star(p.px, p.py, R * 1.6, R * .7), fill: '#ffd23f', stroke: '#111', 'stroke-width': 1.2 }));
      var same = nb.filter(function (j) { return P[j].t === p.t; }).length;
      var far = nb.filter(function (j) { return Math.hypot(P[j].x - p.x, P[j].y - p.y) > 3; }).length;
      $('m-same').style.width = (same / K * 100) + '%'; $('m-same-v').textContent = same + ' / ' + K;
      $('m-far').style.width = (far / K * 100) + '%'; $('m-far-v').textContent = far + ' / ' + K;
      var note = { knn: 'Spatial kNN takes the 8 closest spots. At a boundary, that mixes compartments.', patch: 'Patch retrieval takes the 8 spots whose own patch looks most alike. Look-alike patches can come from another compartment.', mint: 'MINT compares neighborhood averages and links the query to the 8 spots whose averages are closest, wherever they are on the slide. Pale blue halos mark the query&rsquo;s 6 spatial neighbors; dashed coral links mark the 6 spatial neighbors of each selected spot.' }[rl];
      $('demo-note').innerHTML = 'Query spot: <b>' + TYPES[p.t] + '</b>. ' + note + ' Red rings mark neighbors from a different compartment.';
    }
    // read-only hook for checking the demo (selected spots, summary counts, overlay memberships)
    window.MINT_DEMO = {
      setQuery: function (i) { q = i; paint(); },
      setRule: function (name) { var bs = box.querySelectorAll('button'); Object.keys(RULES).forEach(function (k, i) { if (k === name) bs[i].click(); }); },
      state: function () {
        var nb = nbrs(q, RULES[rule]);
        return { rule: rule, query: q, selected: nb.slice(), same: $('m-same-v').textContent, far: $('m-far-v').textContent, n: P.length,
          local: typeof localNbrs === 'function' ? nb.map(function (j) { return localNbrs(j); }) : null,
          check: typeof localNbrs === 'function' ? nb.map(function (j) {
            var L = localNbrs(j), w = [j].concat(L), err = 0;
            [0, 1].forEach(function (k) { var m = w.reduce(function (z, i) { return z + P[i].a[k]; }, 0) / w.length; err = Math.max(err, Math.abs(m - P[j].n[k])); });
            return { len: L.length, hasSelf: L.indexOf(j) >= 0, descErr: err };
          }) : null,
          overlay: svg ? { halos: wins.querySelectorAll('circle').length, links: edges.querySelectorAll('path').length, star: ring.querySelectorAll('path').length, spokes: svg.querySelectorAll('[data-ov="spoke"]').length, ends: svg.querySelectorAll('[data-ov="end"]').length, pairs: svg.querySelector('[data-ov-pairs]') ? +svg.querySelector('[data-ov-pairs]').getAttribute('data-ov-pairs') : 0 } : null };
      }
    };
    function star(cx, cy, ro, ri) { var d = ''; for (var k = 0; k < 10; k++) { var a = -Math.PI / 2 + k * Math.PI / 5, rr = k % 2 ? ri : ro; d += (k ? 'L' : 'M') + (cx + rr * Math.cos(a)).toFixed(1) + ' ' + (cy + rr * Math.sin(a)).toFixed(1); } return d + 'Z'; }
    U.autocycle(host, [box], 3600);
  })();

  /* ---------- RQ1 explorer: per-cohort bars ---------- */
  (function () {
    var host = $('chart-main'); if (!host) return;
    var met = 'PCC';
    var ctl = h('div', { class: 'ctl' }); host.appendChild(ctl);
    var box = U.seg(ctl, ['PCC', 'MSE', 'MAE'], met, function (o) { met = o; redraw(); }, 'Metric');
    var key = h('div', { class: 'ctl', style: 'gap:.3rem 1rem;font-size:.82rem;color:var(--muted)' }, METHODS.map(function (m) { return '<span><span class="sw2" style="background:' + MCOL[m] + '"></span>' + (m === 'MINT' ? '<b>MINT (ours)</b>' : m) + '</span>'; }).join(''));
    host.appendChild(key);
    var plot = h('div'); host.appendChild(plot);
    var redraw = U.responsive(plot, draw);
    function draw(W) {
      plot.innerHTML = '';
      var k = MET[met], up = met === 'PCC';
      var mx = 0; COHORTS.forEach(function (c) { T[c].forEach(function (r) { mx = Math.max(mx, r[k] + r[k + 1]); }); });
      mx = met === 'PCC' ? .75 : Math.ceil(mx * 2) / 2;
      var lw = Math.min(120, W * .2), bh = 13, gap = 16, H = COHORTS.length * (6 * bh + gap) + 40;
      var x0 = lw, x1 = W - 60, y0 = 6, y1 = H - 34, X = function (v) { return x0 + v / mx * (x1 - x0); };
      var svg = s('svg', { class: 'ch', width: W, height: H, viewBox: '0 0 ' + W + ' ' + H, role: 'img', 'aria-label': met + ' by cohort and method' });
      var ticks = []; for (var v = 0; v <= mx + 1e-9; v += mx / 5) ticks.push(v);
      U.axis(svg, x0, x1, y0, y1, ticks.map(function (v) { return [X(v), v.toFixed(met === 'PCC' ? 2 : 1)]; }), [], met + (up ? ' (higher is better)' : ' (lower is better)'), null);
      ticks.forEach(function (v) { svg.insertBefore(s('line', { x1: X(v), x2: X(v), y1: y0, y2: y1, class: 'grid' }), svg.firstChild); });
      var y = y0 + 4;
      COHORTS.forEach(function (c) {
        var vals = T[c].map(function (r) { return r[k]; });
        var best = up ? Math.max.apply(null, vals) : Math.min.apply(null, vals);
        svg.appendChild(s('text', { x: 4, y: y + 3 * bh, class: 'lab b' }, c));
        svg.appendChild(s('text', { x: 4, y: y + 3 * bh + 15, class: 'tick' }, CNAME[c]));
        METHODS.forEach(function (m, i) {
          var r = T[c][i], cy = y + i * bh, ours = m === 'MINT';
          var bar = s('rect', { x: x0, y: cy + 1.5, width: Math.max(1, X(r[k]) - x0), height: bh - 3, rx: 3, fill: MCOL[m], opacity: ours ? 1 : .8 });
          svg.appendChild(bar);
          svg.appendChild(s('line', { x1: X(r[k] - r[k + 1]), x2: X(r[k] + r[k + 1]), y1: cy + bh / 2, y2: cy + bh / 2, stroke: '#2b3440', 'stroke-width': 1.2 }));
          svg.appendChild(s('text', { x: X(r[k] + r[k + 1]) + 5, y: cy + bh - 3, class: 'tick' + (r[k] === best ? ' strong' : ''), fill: ours ? '#b5462f' : null }, f3(r[k])));
          U.tip(bar, function () { return '<span class="sw" style="background:' + MCOL[m] + '"></span><b>' + m + '</b> on ' + c + '<br>PCC <b>' + f3(r[0]) + '</b> ± ' + r[1].toFixed(2) + '<br>MSE ' + f3(r[2]) + ' · MAE ' + f3(r[4]); });
        });
        y += 6 * bh + gap;
      });
      plot.appendChild(svg);
    }
    U.autocycle(host, [box], 4200);
  })();

  /* ---------- small bar panels (ablations, RQ4) ---------- */
  function vbars(id, title, rows, opt) {
    var host = $(id); if (!host) return;
    opt = opt || {};
    if (title) host.appendChild(h('h3', { class: 'ch-title' }, title));
    if (opt.sub) host.appendChild(h('p', { class: 'ch-sub' }, opt.sub));
    var plot = h('div'); host.appendChild(plot);
    U.responsive(plot, function (W) {
      plot.innerHTML = '';
      var H = opt.h || 200, x0 = 40, x1 = W - 6, y0 = 14, y1 = H - (opt.rot ? 58 : 40), lo = opt.lo, hi = opt.hi;
      var Y = function (v) { return y1 - (v - lo) / (hi - lo) * (y1 - y0); };
      var svg = s('svg', { class: 'ch', width: W, height: H, viewBox: '0 0 ' + W + ' ' + H, role: 'img', 'aria-label': title });
      var yt = []; for (var v = lo; v <= hi + 1e-9; v += opt.step) yt.push([Y(v), v.toFixed(opt.dp == null ? 2 : opt.dp)]);
      U.axis(svg, x0, x1, y0, y1, [], yt, null, null);
      var bw = (x1 - x0) / rows.length;
      rows.forEach(function (r, i) {
        var cx = x0 + bw * (i + .5), w = Math.min(34, bw * .62), ours = r[2];
        var b = s('rect', { x: cx - w / 2, y: Y(r[1]), width: w, height: Math.max(1, y1 - Y(r[1])), rx: 4, fill: ours ? '#E07B62' : (r[4] || '#b9c3cf') });
        svg.appendChild(b);
        if (r[3]) svg.appendChild(s('line', { x1: cx, x2: cx, y1: Y(r[1] - r[3]), y2: Y(r[1] + r[3]), stroke: '#2b3440', 'stroke-width': 1.2 }));
        svg.appendChild(s('text', { x: cx, y: Y(r[1] + (r[3] || 0)) - 4, 'text-anchor': 'middle', class: 'tick' + (ours ? ' strong' : '') }, r[1].toFixed(3)));
        var lab = s('text', { x: cx, y: y1 + 14, 'text-anchor': opt.rot ? 'end' : 'middle', class: 'tick' + (ours ? ' strong' : ''), transform: opt.rot ? 'rotate(-32 ' + cx + ' ' + (y1 + 14) + ')' : '' }, r[0]);
        svg.appendChild(lab);
        U.tip(b, function () { return '<b>' + r[0] + '</b>: ' + r[1].toFixed(3) + (r[3] ? ' ± ' + r[3].toFixed(3) : ''); });
      });
      plot.appendChild(svg);
    });
  }
  (function () {
    var host = $('chart-abl'); if (!host) return;
    var A = {
      'Neighborhood': [['Spatial kNN', .580], ['Grid kNN', .580], ['Patch sim.', .580], ['Random', .578], ['MINT', .585, true]],
      'Encoder': [['CONCH', .545], ['UNI', .578], ['UNI+CONCH', .585, true]],
      'Loss weight λ': [['λ = 0', .578], ['λ = 0.5', .581], ['λ = 1.0', .585, true]],
      'Slide token': [['Without', .571], ['With', .585, true]]
    };
    var ctl = h('div', { class: 'ctl' }); host.appendChild(ctl);
    var inner = h('div'); host.appendChild(inner);
    function show(o) { inner.innerHTML = ''; inner.appendChild(h('div', { id: 'abl-in' })); vbars('abl-in', '', A[o], { lo: .54, hi: .59, step: .01, rot: true, h: 250 }); }
    var box = U.seg(ctl, Object.keys(A), 'Neighborhood', show, 'Ablation');
    show('Neighborhood');
    U.autocycle(host, [box], 3600);
  })();

  (function () {
    var host = $('chart-dom'); if (!host) return;
    var ARI = [[.179, .026], [.141, .019], [.179, .022], [.195, .027], [.132, .023], [.205, .028]];
    var NMI = [[.232, .027], [.179, .020], [.213, .025], [.258, .028], [.156, .025], [.269, .028]];
    var ctl = h('div', { class: 'ctl' }); host.appendChild(ctl);
    var inner = h('div'); host.appendChild(inner);
    function show(o) {
      inner.innerHTML = '';
      var d = o === 'ARI' ? ARI : NMI;
      var div = h('div', { id: 'dom-' + o }); inner.appendChild(div);
      vbars('dom-' + o, '', METHODS.map(function (m, i) { return [m, d[i][0], m === 'MINT', d[i][1], MCOL[m]]; }), { lo: 0, hi: o === 'ARI' ? .25 : .3, step: .05, rot: true, h: 240 });
    }
    var box = U.seg(ctl, ['ARI', 'NMI'], 'ARI', show, 'Agreement score');
    show('ARI');
    U.autocycle(host, [box], 4000);
  })();

  /* ---------- RQ3: leave-one-organ-out, mean with SE box and SD whisker ---------- */
  (function () {
    var host = $('chart-loo'); if (!host) return;
    // [mean, se, sd] per organ, METHODS order
    var L = {
      IDC: [[.408, .0462, .080], [.393, .0231, .040], [.457, .0231, .040], [.439, .0173, .030], [.049, .0115, .020], [.501, .0115, .020]],
      PAAD: [[.306, .0577, .100], [.478, .0058, .010], [.456, .0231, .040], [.466, .0115, .020], [.137, .0462, .080], [.501, .0058, .010]],
      PRAD: [[.081, .0058, .010], [.067, 0, 0], [.079, .0058, .010], [.065, .0058, .010], [.017, .0058, .010], [.063, .0058, .010]],
      SKCM: [[.579, .0173, .030], [.680, .0173, .030], [.717, .0058, .010], [.698, .0115, .020], [.312, .0866, .150], [.724, .0173, .030]]
    };
    var org = 'IDC';
    var ctl = h('div', { class: 'ctl' }); host.appendChild(ctl);
    var box = U.seg(ctl, COHORTS, org, function (o) { org = o; redraw(); }, 'Held-out organ');
    var plot = h('div'); host.appendChild(plot);
    var redraw = U.responsive(plot, function (W) {
      plot.innerHTML = '';
      var H = 230, x0 = 40, x1 = W - 6, y0 = 14, y1 = H - 58, hi = org === 'PRAD' ? .12 : org === 'SKCM' ? .8 : .6;
      var Y = function (v) { return y1 - v / hi * (y1 - y0); };
      var svg = s('svg', { class: 'ch', width: W, height: H, viewBox: '0 0 ' + W + ' ' + H, role: 'img', 'aria-label': 'Leave-one-organ-out PCC on ' + org });
      var st = hi / 4, yt = []; for (var v = 0; v <= hi + 1e-9; v += st) yt.push([Y(v), v.toFixed(hi < .2 ? 2 : 1)]);
      U.axis(svg, x0, x1, y0, y1, [], yt, null, null);
      var bw = (x1 - x0) / 6;
      METHODS.forEach(function (m, i) {
        var r = L[org][i], cx = x0 + bw * (i + .5), w = Math.min(30, bw * .5), ours = m === 'MINT';
        svg.appendChild(s('line', { x1: cx, x2: cx, y1: Y(r[0] - r[2]), y2: Y(r[0] + r[2]), stroke: '#2b3440', 'stroke-width': 1.2 }));
        var b = s('rect', { x: cx - w / 2, y: Y(r[0] + r[1]) - 1, width: w, height: Math.max(3, Y(r[0] - r[1]) - Y(r[0] + r[1]) + 2), rx: 3, fill: MCOL[m], stroke: ours ? '#8f3a27' : 'none' });
        svg.appendChild(b);
        svg.appendChild(s('line', { x1: cx - w / 2, x2: cx + w / 2, y1: Y(r[0]), y2: Y(r[0]), stroke: '#111', 'stroke-width': 1.6 }));
        svg.appendChild(s('text', { x: cx, y: Y(r[0] + r[2]) - 5, 'text-anchor': 'middle', class: 'tick' + (ours ? ' strong' : '') }, r[0].toFixed(3)));
        svg.appendChild(s('text', { x: cx, y: y1 + 14, 'text-anchor': 'end', class: 'tick' + (ours ? ' strong' : ''), transform: 'rotate(-32 ' + cx + ' ' + (y1 + 14) + ')' }, m));
        U.tip(b, function () { return '<b>' + m + '</b>, held-out ' + org + '<br>mean PCC <b>' + r[0].toFixed(3) + '</b> · SD ' + r[2].toFixed(3); });
      });
      plot.appendChild(svg);
    });
    U.autocycle(host, [box], 3800);
  })();

  /* ---------- case-study heatmap ---------- */
  (function () {
    var host = $('heat'); if (!host) return;
    var G = { 'Melanoma (SKCM)': ['MLANA', 'MITF', 'TYR', 'S100B', 'TYRP1', 'PMEL', 'DCT'], 'Breast (IDC)': ['KRT8', 'EPCAM', 'HER2', 'GATA3', 'KRT5', 'ER', 'PR'] };
    var V = {
      'Melanoma (SKCM)': [[.83, .86, .83, .81, .78, .75, .74], [.82, .83, .79, .86, .75, .75, .71], [.88, .89, .87, .86, .80, .79, .79], [.90, .89, .87, .82, .82, .80, .79], [.45, .45, .45, .43, .41, .40, .34], [.93, .93, .92, .89, .84, .82, .82]],
      'Breast (IDC)': [[.83, .82, .79, .81, .54, .64, .44], [.55, .46, .18, .56, .10, .42, .24], [.86, .84, .75, .79, .55, .50, .34], [.87, .84, .75, .81, .53, .58, .42], [.80, .81, .76, .77, .46, .50, .37], [.88, .87, .82, .83, .62, .59, .39]]
    };
    function col(v) { var a = [253, 246, 238], b = [21, 82, 137], t = Math.max(0, Math.min(1, v)); return 'rgb(' + a.map(function (x, i) { return Math.round(x + (b[i] - x) * t); }).join(',') + ')'; }
    var grid = h('div', { class: 'hm', style: 'grid-template-columns:120px repeat(7,minmax(44px,1fr)) 14px repeat(7,minmax(44px,1fr));min-width:820px' });
    var hd = '<div></div>'; Object.keys(G).forEach(function (p, pi) { if (pi) hd += '<div></div>'; hd += '<div class="hd" style="grid-column:span 7;border-bottom:2px solid var(--navy)">' + p + '</div>'; });
    hd += '<div></div>'; Object.keys(G).forEach(function (p, pi) { if (pi) hd += '<div></div>'; G[p].forEach(function (g) { hd += '<div class="hd">' + g + '</div>'; }); });
    METHODS.forEach(function (m, i) {
      hd += '<div class="rl"' + (m === 'MINT' ? ' style="color:#b5462f"' : '') + '>' + (m === 'MINT' ? 'MINT (ours)' : m) + '</div>';
      Object.keys(G).forEach(function (p, pi) {
        if (pi) hd += '<div></div>';
        V[p][i].forEach(function (v, j) {
          var colm = V[p].map(function (r) { return r[j]; }), top = v === Math.max.apply(null, colm);
          hd += '<div class="c" style="background:' + col(v) + ';color:' + (v > .55 ? '#fff' : '#1c2733') + (top ? ';box-shadow:inset 0 0 0 3px #E07B62' : '') + '" data-t="' + m + ', ' + G[p][j] + ': PCC ' + v.toFixed(2) + (top ? ' (top)' : '') + '">' + v.toFixed(2) + '</div>';
        });
      });
    });
    grid.innerHTML = hd; host.appendChild(grid);
    grid.querySelectorAll('.c').forEach(function (c) {
      U.tip(c, function () { return c.dataset.t + (/MLANA|HER2/.test(c.dataset.t) ? '<br><i>click to open its map</i>' : ''); });
      var g = (c.dataset.t.match(/MLANA|HER2/) || [])[0];
      if (g) { c.classList.add('link'); c.addEventListener('click', function () { if (window.MAPVIEW) window.MAPVIEW(g, c.dataset.t.split(',')[0]); }); }
    });
    host.appendChild(h('div', { class: 'hm-key' }, 'PCC 0 <span class="ramp" style="background:linear-gradient(90deg,' + col(0) + ',' + col(.5) + ',' + col(1) + ')"></span> 1 &nbsp;&middot;&nbsp; coral outline = top score for that marker'));
  })();


  /* ---------- method figure: clickable stages ---------- */
  (function () {
    var host = $('pipe'); if (!host) return;
    var ST = [
      ['Patch generation', 0, 15.4, 'Each spot on the H&amp;E slide gives one image patch and its coordinates <b>P</b>. During training, the measured expression <b>Y</b> of each spot is the target.', '<b>Y</b> &isin; &#8477;<sup>N&times;G</sup>, log(1 + x) counts'],
      ['Spot features', 15.4, 27.8, 'Frozen UNI and CONCH encoders turn each patch into a feature vector <b>f</b><sub>i</sub> of dimension 1,536. The encoders are not fine-tuned.', '<b>f</b><sub>i</sub> = [UNI(patch<sub>i</sub>), CONCH(patch<sub>i</sub>)]'],
      ['(a) ME descriptor', 27.8, 43.2, 'The descriptor <b>n</b><sub>i</sub> averages the features of spot <i>i</i> and its <i>k</i> = 6 nearest spots, so it describes the tissue around the spot rather than the spot alone.', '<b>n</b><sub>i</sub> = ( <b>f</b><sub>i</sub> + &Sigma;<sub>j&isin;N<sub>s</sub>(i)</sub> <b>f</b><sub>j</sub> ) / (k + 1)'],
      ['(b) ME graph', 43.2, 58.1, 'Each spot links to the <i>k</i><sub>sim</sub> = 8 spots on the slide whose descriptors are closest, however far apart they are. Descriptor distances are encoded with radial basis functions.', 'N<sub>n</sub>(i) = 8 nearest spots to <b>n</b><sub>i</sub> in descriptor space'],
      ['(c) ME-aware refinement', 58.1, 84.3, 'Four blocks each add attention over the 8 linked spots, biased by descriptor distance, and one pooled slide token shared by every spot, followed by a feed-forward layer.', '&alpha;<sub>ij</sub> = softmax<sub>j</sub>( q<sub>i</sub>&middot;k<sub>j</sub> / &radic;d + b(&phi;(D<sub>ij</sub>)) )<small>slide token <b>s</b> = &Sigma;<sub>i</sub> &beta;<sub>i</sub> z<sub>i</sub>, added to every spot</small>'],
      ['Prediction and loss', 84.3, 100, 'A linear head predicts all genes for every spot. Training combines MSE with a gene-wise Pearson correlation term, so the model fits both magnitude and spatial pattern.', 'L = MSE(&#374;, Y) + &lambda;(1 &minus; mean<sub>v</sub> &rho;<sub>v</sub>), &lambda; = 1']
    ];
    var hot = $('pipe-hot'), panel = $('pipe-panel'), cur = 0, hs = [];
    ST.forEach(function (st, i) {
      var d = h('div', { class: 'hot', style: 'left:' + st[1] + '%;width:' + (st[2] - st[1]) + '%', title: st[0] });
      d.addEventListener('click', function () { pick(i); });
      hot.appendChild(d); hs.push(d);
    });
    var box = U.seg($('pipe-ctl'), ST.map(function (x) { return x[0]; }), ST[0][0], function (o) { ST.forEach(function (x, i) { if (x[0] === o) paint(i); }); }, 'Stage');
    function pick(i) { box.querySelectorAll('button')[i].click(); }
    function paint(i) {
      cur = i;
      hs.forEach(function (d, k) { d.classList.toggle('on', k === i); d.classList.toggle('dim', k !== i); });
      panel.innerHTML = '<div><h4>' + (i + 1) + '. ' + ST[i][0] + '</h4><p>' + ST[i][3] + '</p></div><div class="eqn">' + ST[i][4] + '</div>';
    }
    paint(0);
    U.autocycle(host, [box], 4200);
  })();

  /* ---------- measured vs predicted wipe viewer ---------- */
  (function () {
    var host = $('mapview'); if (!host) return;
    var R = { MLANA: { 'ST-Net': .84, 'Hist2ST': .87, 'BLEEP': .88, 'MERGE': .94, 'STEM': .19, 'MINT': .94 }, HER2: { 'ST-Net': .85, 'Hist2ST': .82, 'BLEEP': .79, 'MERGE': .87, 'STEM': .77, 'MINT': .90 } };
    var F = { 'ST-Net': 'stnet', 'Hist2ST': 'hist2st', 'BLEEP': 'bleep', 'MERGE': 'merge', 'STEM': 'stem', 'MINT': 'mint' };
    var gene = 'MLANA', meth = 'MINT', pos = .5;
    var ctl = $('map-ctl');
    var gbox = U.seg(ctl, ['MLANA', 'HER2'], gene, function (o) { gene = o; paint(); }, 'Marker');
    var mbox = U.seg(ctl, METHODS, meth, function (o) { meth = o; paint(); }, 'Method');
    var wipe = $('wipe'), a = $('wipe-a'), ai = $('wipe-ai'), b = $('wipe-b'), hd = $('wipe-h');
    function place() { a.style.width = (pos * 100) + '%'; hd.style.left = (pos * 100) + '%'; ai.style.width = wipe.clientWidth + 'px'; }
    function paint() {
      var g = gene.toLowerCase();
      wipe.style.maxWidth = gene === 'MLANA' ? '470px' : '760px';
      ai.src = 'static/images/maps/' + g + '_measured.jpg';
      b.src = 'static/images/maps/' + g + '_' + F[meth] + '.jpg';
      $('wipe-r').textContent = (meth === 'MINT' ? 'MINT (ours)' : meth) + ' \u00b7 r = ' + R[gene][meth].toFixed(2) + ' \u00b7 ' + (gene === 'MLANA' ? 'melanoma' : 'breast');
      place();
    }
    function drag(ev) { var r = wipe.getBoundingClientRect(); pos = Math.max(0, Math.min(1, (ev.clientX - r.left) / r.width)); place(); }
    var down = false;
    wipe.addEventListener('pointerdown', function (ev) { down = true; wipe.setPointerCapture(ev.pointerId); drag(ev); });
    wipe.addEventListener('pointermove', function (ev) { if (down) drag(ev); });
    wipe.addEventListener('pointerup', function () { down = false; });
    b.addEventListener('load', place); window.addEventListener('resize', place);
    window.MAPVIEW = function (g, m) {
      gbox.querySelectorAll('button')[g === 'MLANA' ? 0 : 1].click();
      var mi = METHODS.indexOf(m.replace(' (ours)', '')); if (mi >= 0) mbox.querySelectorAll('button')[mi].click();
      host.scrollIntoView({ behavior: 'smooth', block: 'center' });
    };
    paint();
    // gentle sweep while on screen until the reader touches it
    var t = null, dir = 1;
    U.autoplay(host, function () { if (!t) t = setInterval(function () { pos += dir * .006; if (pos > .85 || pos < .15) dir = -dir; place(); }, 30); }, function () { clearInterval(t); t = null; });
  })();
})();
