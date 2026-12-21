// Laplacian eigenvector project page.
// Figure 1 is an exact computation (graph Laplacian eigenvectors, computed here in the browser).
// Figures 2 and 3 are exact computations of the paper's wavelet positional and diffused Dirac embeddings.

(function () {
  const INK = '#1A1A18', MUTED = '#6B6B66', RULE = '#DDDDD8', ACCENT = '#3D6B5E';

  function fit(canvas) {
    const dpr = window.devicePixelRatio || 1;
    // Base CSS height is read once and kept in data-h: setting canvas.height below
    // rewrites the height attribute, so re-reading it would multiply by dpr each call.
    if (!canvas.dataset.h) canvas.dataset.h = canvas.getAttribute('height');
    const w = canvas.clientWidth, h = parseInt(canvas.dataset.h, 10);
    canvas.style.height = h + 'px';
    canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
    const ctx = canvas.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h };
  }
  const hexToRgb = h => { const n = parseInt(h.slice(1), 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; };
  const NEG = hexToRgb('#A0623B'), POS = hexToRgb('#3D6B5E'), PAPER = hexToRgb('#F1F2EE');
  function diverge(v) { // v in [-1, 1]
    const a = Math.min(1, Math.abs(v)), c = v < 0 ? NEG : POS;
    return `rgb(${PAPER.map((p, i) => Math.round(p + (c[i] - p) * a)).join(',')})`;
  }
  function seeded(s) { return () => { s = (s * 1664525 + 1013904223) >>> 0; return s / 4294967296; }; }

  // ---------------- graphs ----------------
  function communities() {
    const pos = [], edges = [], n1 = 11, rnd = seeded(5);
    [[0.27, 0.5], [0.73, 0.5]].forEach(([cx, cy], c) => {
      for (let i = 0; i < n1; i++) {
        const a = 2 * Math.PI * i / n1 + c * 0.3;
        pos.push([cx + 0.2 * Math.cos(a) * (0.75 + 0.25 * rnd()), cy + 0.36 * Math.sin(a) * (0.75 + 0.25 * rnd())]);
      }
      const o = c * n1;
      for (let i = 0; i < n1; i++) edges.push([o + i, o + (i + 1) % n1]);
      for (let i = 0; i < n1; i++) edges.push([o + i, o + (i + 3 + Math.floor(rnd() * 3)) % n1]);
    });
    edges.push([1, n1 + 6], [10, n1 + 5]);
    return { pos, edges };
  }
  function path() {
    const n = 12, pos = [], edges = [];
    for (let i = 0; i < n; i++) { pos.push([0.04 + 0.92 * i / (n - 1), 0.5]); if (i) edges.push([i - 1, i]); }
    return { pos, edges };
  }
  function grid() {
    const m = 5, pos = [], edges = [];
    for (let r = 0; r < m; r++) for (let c = 0; c < m; c++) {
      pos.push([0.15 + 0.7 * c / (m - 1), 0.1 + 0.8 * r / (m - 1)]);
      const i = r * m + c;
      if (c < m - 1) edges.push([i, i + 1]);
      if (r < m - 1) edges.push([i, i + m]);
    }
    return { pos, edges };
  }
  function ring() {
    const n = 20, pos = [], edges = [];
    for (let i = 0; i < n; i++) {
      const a = 2 * Math.PI * i / n - Math.PI / 2;
      pos.push([0.5 + 0.38 * Math.cos(a), 0.5 + 0.42 * Math.sin(a)]);
      edges.push([i, (i + 1) % n]);
    }
    return { pos, edges };
  }
  function molecule() {
    // two fused hexagons, a side chain, and a branch: a generic molecule-like skeleton
    const s = 0.085, pos = [], edges = [];
    const hex = (cx, cy) => Array.from({ length: 6 }, (_, i) => [cx + s * Math.cos(Math.PI / 6 + i * Math.PI / 3), cy + s * Math.sin(Math.PI / 6 + i * Math.PI / 3)]);
    const h1 = hex(0.3, 0.5), h2 = hex(0.3 + s * Math.sqrt(3), 0.5);
    h1.forEach(p => pos.push(p));                               // 0..5
    [h2[0], h2[1], h2[4], h2[5]].forEach(p => pos.push(p));     // 6..9 (h2[2], h2[3] coincide with h1[0], h1[5])
    for (let i = 0; i < 6; i++) edges.push([i, (i + 1) % 6]);
    edges.push([0, 7], [7, 6], [6, 9], [9, 8], [8, 5]);  // second ring: h1[0]-h2[1]-h2[0]-h2[5]-h2[4]-h1[5]
    // side chain from atom 8 (h2[4])
    let last = 8, x = pos[8][0], y = pos[8][1];
    const chain = [[s * 0.87, -s * 0.5], [s * 0.87, s * 0.5], [s * 0.87, -s * 0.5], [s * 0.87, s * 0.5]];
    chain.forEach(([dx, dy]) => { x += dx; y += dy; pos.push([x, y]); edges.push([last, pos.length - 1]); last = pos.length - 1; });
    // branch off the second chain atom
    pos.push([pos[11][0], pos[11][1] + s]); edges.push([11, pos.length - 1]);
    // branch off the first ring
    pos.push([pos[3][0] - s * 0.87, pos[3][1] - s * 0.5]); edges.push([3, pos.length - 1]);
    // normalize into the unit box
    const xs = pos.map(p => p[0]), ys = pos.map(p => p[1]);
    const mx = Math.min(...xs), Mx = Math.max(...xs), my = Math.min(...ys), My = Math.max(...ys);
    const sc = 0.8 / Math.max(Mx - mx, My - my);
    return { pos: pos.map(([a, b]) => [0.5 + (a - (mx + Mx) / 2) * sc, 0.5 + (b - (my + My) / 2) * sc]), edges };
  }
  const BUILDERS = { path, communities, grid, ring, molecule };

  // ---------------- spectral decomposition (Jacobi, exact for small graphs) ----------------
  function laplacian(n, edges) {
    const L = Array.from({ length: n }, () => new Float64Array(n));
    edges.forEach(([a, b]) => { L[a][b] -= 1; L[b][a] -= 1; L[a][a] += 1; L[b][b] += 1; });
    return L;
  }
  function eigh(M) {
    const n = M.length, A = M.map(r => Float64Array.from(r));
    const V = Array.from({ length: n }, (_, i) => { const r = new Float64Array(n); r[i] = 1; return r; });
    for (let sweep = 0; sweep < 100; sweep++) {
      let off = 0;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += A[p][q] * A[p][q];
      if (off < 1e-20) break;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
        if (Math.abs(A[p][q]) < 1e-15) continue;
        const theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) {
          const akp = A[k][p], akq = A[k][q];
          A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq;
        }
        for (let k = 0; k < n; k++) {
          const apk = A[p][k], aqk = A[q][k];
          A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk;
        }
        for (let k = 0; k < n; k++) {
          const vkp = V[k][p], vkq = V[k][q];
          V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq;
        }
      }
    }
    const order = Array.from({ length: n }, (_, i) => i).sort((i, j) => A[i][i] - A[j][j]);
    const values = order.map(i => A[i][i]);
    const vectors = order.map(i => {
      const u = Array.from({ length: n }, (_, k) => V[k][i]);
      // fix the sign ambiguity for display: largest-magnitude entry positive
      let big = 0; u.forEach(x => { if (Math.abs(x) > Math.abs(big)) big = x; });
      return big < 0 ? u.map(x => -x) : u;
    });
    return { values, vectors };
  }

  // ---------------- drawing ----------------
  function drawGraph(target, g, u, opts = {}) {
    const { ctx, w, h } = target, pad = opts.small ? 12 : 22;
    const P = ([x, y]) => [pad + x * (w - 2 * pad), pad + y * (h - 2 * pad)];
    ctx.clearRect(0, 0, w, h);
    const scale = Math.max(1e-9, ...u.map(Math.abs));
    ctx.strokeStyle = '#CFD2CB'; ctx.lineWidth = opts.small ? 1 : 1.3;
    g.edges.forEach(([a, b]) => {
      const pa = P(g.pos[a]), pb = P(g.pos[b]);
      ctx.beginPath(); ctx.moveTo(pa[0], pa[1]); ctx.lineTo(pb[0], pb[1]); ctx.stroke();
    });
    const r = opts.r || (g.pos.length > 30 ? 8 : 10);
    g.pos.forEach((p, i) => {
      const [x, y] = P(p);
      ctx.fillStyle = diverge(u[i] / scale);
      ctx.strokeStyle = '#FFFFFF'; ctx.lineWidth = 1.2;
      ctx.beginPath(); ctx.arc(x, y, r, 0, 2 * Math.PI); ctx.fill(); ctx.stroke();
    });
    if (opts.anchors) {
      [['i', opts.anchors.i], ['j', opts.anchors.j]].forEach(([lab, a]) => {
        const [x, y] = P(g.pos[a]);
        ctx.strokeStyle = INK; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.arc(x, y, r + 3, 0, 2 * Math.PI); ctx.stroke();
        ctx.fillStyle = INK; ctx.font = 'italic 600 10px Georgia, serif'; ctx.textAlign = 'center';
        ctx.textBaseline = lab === 'i' ? 'bottom' : 'top';
        ctx.fillText(lab, x, lab === 'i' ? y - r - 4 : y + r + 4);
      });
    }
    if (opts.selected != null && opts.selected >= 0) {
      const [x, y] = P(g.pos[opts.selected]);
      ctx.strokeStyle = '#C9B27C'; ctx.lineWidth = 2;
      ctx.beginPath(); ctx.arc(x, y, r + 2, 0, 2 * Math.PI); ctx.stroke();
    }
  }

  // ================= Figure 1: eigenvector explorer (1-indexed: u_1 is the constant vector) =================
  const eigCanvas = document.getElementById('eig-canvas'), plotCanvas = document.getElementById('eig-plot');
  const pick = document.getElementById('graph-pick'), kSlider = document.getElementById('k');
  const kOut = document.getElementById('k-out');
  let E1, PL1, graph, spec, k = 1;

  function loadGraph(name) {
    graph = BUILDERS[name]();
    spec = eigh(laplacian(graph.pos.length, graph.edges));
    kSlider.max = graph.pos.length;
    k = Math.min(k, graph.pos.length);
    render1();
  }
  function drawEigPlot(u) {
    const { ctx, w, h } = PL1, left = 34, right = 8, top = 12, bottom = 24;
    ctx.clearRect(0, 0, w, h);
    const n = u.length, M = Math.max(0.5, ...u.map(Math.abs)) * 1.1;
    const X = i => left + (n === 1 ? 0.5 : i / (n - 1)) * (w - left - right);
    const Y = v => top + (1 - (v + M) / (2 * M)) * (h - top - bottom);
    ctx.font = '10px Inter, system-ui, sans-serif'; ctx.fillStyle = MUTED; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    [-M / 1.1, 0, M / 1.1].forEach(v => {
      ctx.strokeStyle = v === 0 ? '#BFC3BB' : RULE; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(left, Y(v)); ctx.lineTo(w - right, Y(v)); ctx.stroke();
      ctx.fillText(v.toFixed(2), left - 5, Y(v));
    });
    // connecting line (meaningful ordering for the path; a guide for the eye otherwise)
    ctx.strokeStyle = 'rgba(26,26,24,0.25)'; ctx.lineWidth = 1;
    ctx.beginPath(); u.forEach((v, i) => (i ? ctx.lineTo(X(i), Y(v)) : ctx.moveTo(X(i), Y(v)))); ctx.stroke();
    const scale = Math.max(1e-9, ...u.map(Math.abs));
    u.forEach((v, i) => {
      ctx.strokeStyle = '#C9CEC7'; ctx.beginPath(); ctx.moveTo(X(i), Y(0)); ctx.lineTo(X(i), Y(v)); ctx.stroke();
      ctx.fillStyle = diverge(v / scale); ctx.strokeStyle = '#fff'; ctx.lineWidth = 1.2;
      ctx.beginPath(); ctx.arc(X(i), Y(v), 4.5, 0, 2 * Math.PI); ctx.fill(); ctx.stroke();
    });
    ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic'; ctx.fillStyle = MUTED;
    ctx.fillText('node →', left, h - 6);
  }
  function render1() {
    const u = spec.vectors[k - 1], lam = Math.abs(spec.values[k - 1]) < 1e-10 ? 0 : spec.values[k - 1];
    kSlider.value = k;
    document.querySelectorAll('.k-label').forEach(el => { el.textContent = k; });
    kOut.innerHTML = 'ψ<sub>' + k + '</sub> · λ<sub>' + k + '</sub> = ' + lam.toFixed(3);
    drawGraph(E1, graph, u, { r: graph.pos.length > 24 ? 6 : 7, flat: true });
    drawEigPlot(u);
  }
  pick.addEventListener('change', () => { k = 1; loadGraph(pick.value); });
  kSlider.addEventListener('input', () => { k = parseInt(kSlider.value, 10); render1(); });

  // ================= Figures 2 & 3: wavelet positional and diffused Dirac embeddings =================
  // Definitions as in the paper:
  //   P = D^{-1} A,  Psi_0 = I - P,  Psi_j = P^{2^{j-1}} - P^{2^j}  (j = 1..J),  J = 4
  //   wavelet positional:  w_{m,k} = Psi_k(m, .) [delta_i  delta_j] = [Psi_k(m,i), Psi_k(m,j)],  k = 1..J
  //   diffused Dirac:      d_{m,k} = Psi_k(m, .) P(m, .)^T,  k = 1..J
  const J = 4;
  const matmul = (X, Y) => X.map(row => Y[0].map((_, c) => row.reduce((s, x, q) => s + x * Y[q][c], 0)));
  function waveletBank(g) {
    const n = g.pos.length, A = Array.from({ length: n }, () => new Array(n).fill(0));
    g.edges.forEach(([a, b]) => { A[a][b] = 1; A[b][a] = 1; });
    const P = A.map(row => { const d = row.reduce((s, x) => s + x, 0); return row.map(x => x / d); });
    const pw = [P];                                   // pw[t] = P^{2^t}
    for (let t = 1; t <= J; t++) pw.push(matmul(pw[t - 1], pw[t - 1]));
    const I = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (i === j ? 1 : 0)));
    const Psi = [I.map((row, i) => row.map((x, j) => x - P[i][j]))];
    for (let j = 1; j <= J; j++) Psi.push(pw[j - 1].map((row, a) => row.map((x, b) => x - pw[j][a][b])));
    return { P, Psi };
  }

  function makeMultiples(container, rows, labels) {
    container.innerHTML = '';
    const cells = [];
    for (let r = 0; r < rows; r++) for (let c = 0; c < J; c++) {
      const cell = document.createElement('div'); cell.className = 'mult-cell';
      const lab = document.createElement('div'); lab.className = 'mult-label'; lab.innerHTML = labels(r, c + 1);
      const cv = document.createElement('canvas'); cv.setAttribute('height', '120');
      cell.appendChild(lab); cell.appendChild(cv); container.appendChild(cell);
      cells.push(cv);
    }
    return cells;
  }

  function drawStrip(target, vec, colLabels, globalMax) {
    const { ctx, w, h } = target, n = vec.length, gap = 4, cw = (w - gap * (n - 1)) / n, ch = 26;
    ctx.clearRect(0, 0, w, h);
    ctx.font = '10px Inter, system-ui, sans-serif'; ctx.textAlign = 'center';
    vec.forEach((v, q) => {
      const x = q * (cw + gap);
      ctx.fillStyle = diverge(v / (globalMax || 1));
      ctx.fillRect(x, 0, cw, ch);
      ctx.fillStyle = Math.abs(v / (globalMax || 1)) > 0.6 ? '#fff' : INK;
      ctx.textBaseline = 'middle'; ctx.fillText(v.toFixed(3), x + cw / 2, ch / 2);
      ctx.fillStyle = MUTED; ctx.textBaseline = 'alphabetic'; ctx.fillText(colLabels[q], x + cw / 2, ch + 16);
    });
  }

  function nearestNode(canvas, g, ev) {
    const r = canvas.getBoundingClientRect(), w = r.width, h = r.height, pad = 12;
    const mx = ev.clientX - r.left, my = ev.clientY - r.top;
    let best = -1, bd = 1e9;
    g.pos.forEach(([x, y], i) => {
      const d = Math.hypot(pad + x * (w - 2 * pad) - mx, pad + y * (h - 2 * pad) - my);
      if (d < bd) { bd = d; best = i; }
    });
    return bd < 18 ? best : -1;
  }

  // --- Figure 2: wavelet positional ---
  const wav = { g: null, bank: null, anchors: [0, 1], sel: 0, cells: [], strip: null, rnd: seeded(42) };
  const wavGrid = document.getElementById('wav-grid');
  wav.cells = makeMultiples(wavGrid, 2, (r, kk) => 'Ψ<sub>' + kk + '</sub>(·, ' + (r ? 'j' : 'i') + ')');
  function pickAnchors() {
    const n = wav.g.pos.length, i = Math.floor(wav.rnd() * n);
    let j = Math.floor(wav.rnd() * (n - 1)); if (j >= i) j++;
    wav.anchors = [i, j];
  }
  function loadWav(name) { wav.g = BUILDERS[name](); wav.bank = waveletBank(wav.g); wav.sel = 0; pickAnchors(); renderWav(); }
  function wavVector(m) {
    const v = [];
    for (let kk = 1; kk <= J; kk++) v.push(wav.bank.Psi[kk][m][wav.anchors[0]], wav.bank.Psi[kk][m][wav.anchors[1]]);
    return v;
  }
  function renderWav() {
    const [ai, aj] = wav.anchors;
    wav.cells.forEach((cv, idx) => {
      const r = Math.floor(idx / J), kk = idx % J + 1, anchor = r ? aj : ai;
      const vals = wav.g.pos.map((_, m) => wav.bank.Psi[kk][m][anchor]);
      drawGraph(fit(cv), wav.g, vals, { r: 5.5, flat: true, anchors: { i: ai, j: aj }, selected: wav.sel, small: true });
    });
    document.querySelectorAll('#wav-fig .sel-label').forEach(el => { el.textContent = wav.sel + 1; });
    let gmax = 0; wav.g.pos.forEach((_, m) => wavVector(m).forEach(x => { gmax = Math.max(gmax, Math.abs(x)); }));
    const labels = []; for (let kk = 1; kk <= J; kk++) labels.push('k=' + kk + ', i', 'k=' + kk + ', j');
    drawStrip(fit(document.getElementById('wav-strip')), wavVector(wav.sel), labels, gmax);
  }
  document.getElementById('wav-graph').addEventListener('change', e => loadWav(e.target.value));
  document.getElementById('wav-anchors').addEventListener('click', () => { pickAnchors(); renderWav(); });
  wavGrid.addEventListener('click', ev => {
    if (ev.target.tagName !== 'CANVAS') return;
    const m = nearestNode(ev.target, wav.g, ev); if (m >= 0) { wav.sel = m; renderWav(); }
  });

  // --- Figure 3: diffused Dirac ---
  const dif = { g: null, bank: null, sel: 0, cells: [] };
  const difGrid = document.getElementById('dif-grid');
  dif.cells = makeMultiples(difGrid, 1, (r, kk) => 'd<sub>·,' + kk + '</sub>');
  function difValue(m, kk) { return dif.bank.Psi[kk][m].reduce((s, x, l) => s + x * dif.bank.P[m][l], 0); }
  function loadDif(name) { dif.g = BUILDERS[name](); dif.bank = waveletBank(dif.g); dif.sel = 0; renderDif(); }
  function renderDif() {
    dif.cells.forEach((cv, idx) => {
      const kk = idx + 1, vals = dif.g.pos.map((_, m) => difValue(m, kk));
      drawGraph(fit(cv), dif.g, vals, { r: 5.5, flat: true, selected: dif.sel, small: true });
    });
    document.querySelectorAll('#dif-fig .sel-label').forEach(el => { el.textContent = dif.sel + 1; });
    let gmax = 0; dif.g.pos.forEach((_, m) => { for (let kk = 1; kk <= J; kk++) gmax = Math.max(gmax, Math.abs(difValue(m, kk))); });
    const vec = []; for (let kk = 1; kk <= J; kk++) vec.push(difValue(dif.sel, kk));
    drawStrip(fit(document.getElementById('dif-strip')), vec, [1, 2, 3, 4].map(kk => 'k=' + kk), gmax);
  }
  document.getElementById('dif-graph').addEventListener('change', e => loadDif(e.target.value));
  difGrid.addEventListener('click', ev => {
    if (ev.target.tagName !== 'CANVAS') return;
    const m = nearestNode(ev.target, dif.g, ev); if (m >= 0) { dif.sel = m; renderDif(); }
  });

  function resizeAll() {
    E1 = fit(eigCanvas); PL1 = fit(plotCanvas);
    if (graph) render1();
    if (wav.g) renderWav();
    if (dif.g) renderDif();
  }
  window.addEventListener('resize', resizeAll);
  resizeAll();
  loadGraph('path');
  loadWav('molecule');
  loadDif('communities');


  // ================= Figure 5: predicted vs ground-truth eigenvectors (paper Figure 2) =================
  // Values read off the published figure (GIN on ZINC validation example 700, n = 21 nodes, nodes sorted by psi_2,
  // prediction signs aligned so that u_hat_i . psi_i >= 0). Accurate to about +/-0.005.
  const EIG_FIG = {"pred": [[-0.1825, -0.1752, -0.1903, -0.2043, -0.2083, -0.2077, -0.2036, -0.197, -0.2026, -0.2018, -0.2076, -0.2232, -0.2189, -0.2336, -0.2334, -0.245, -0.249, -0.242, -0.2292, -0.2441, -0.2462], [-0.2119, -0.2275, -0.2277, -0.1562, -0.184, -0.1702, -0.2494, -0.2027, -0.2277, -0.1561, -0.0962, -0.04, -0.0774, 0.0201, 0.0661, 0.2311, 0.285, 0.1478, 0.2951, 0.3894, 0.412], [0.308, 0.3308, 0.2646, 0.1763, 0.1536, 0.0498, 0.0573, -0.0212, -0.2921, -0.1837, -0.2296, -0.261, 0.027, -0.2581, -0.168, -0.1176, -0.2259, -0.182, 0.078, 0.2677, 0.398], [0.2359, 0.2386, 0.1666, 0.1589, 0.0732, -0.0765, -0.2494, -0.201, -0.4714, -0.2413, -0.0578, 0.0403, 0.0677, 0.1256, 0.1241, 0.1845, 0.3343, 0.2111, -0.0284, -0.2341, -0.3949], [-0.1909, -0.1231, 0.0139, -0.1218, 0.0587, 0.2527, 0.5205, 0.2807, -0.1256, -0.0896, -0.2348, -0.316, -0.0389, -0.3194, -0.0748, 0.1861, 0.3847, 0.1261, 0.0286, -0.0863, -0.1511], [0.3019, 0.1426, -0.0896, 0.1267, -0.0743, -0.2015, -0.2779, -0.1135, 0.5619, 0.1926, -0.1021, -0.3001, -0.0279, -0.3445, -0.1624, 0.1517, 0.3076, 0.0117, 0.0911, -0.0178, -0.0911]], "true": [[-0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179, -0.2179], [-0.316, -0.3159, -0.3019, -0.3019, -0.2734, -0.2054, -0.1342, -0.1278, -0.0408, -0.0385, 0.0547, 0.0922, 0.1066, 0.1263, 0.1548, 0.2237, 0.2337, 0.2339, 0.262, 0.2882, 0.3017], [0.2287, 0.2284, 0.1909, 0.1909, 0.1208, -0.037, -0.2221, -0.1853, -0.3223, -0.2682, -0.2564, -0.2505, -0.2067, -0.204, -0.1212, 0.0617, 0.0708, 0.0725, 0.2141, 0.331, 0.3934], [0.1492, 0.1495, 0.1023, 0.1022, 0.0228, -0.1439, -0.3861, -0.263, -0.2595, -0.1761, 0.0493, 0.1565, 0.1506, 0.2143, 0.2055, 0.1873, 0.2735, 0.2708, -0.0673, -0.2958, -0.4318], [-0.0932, -0.0929, -0.0486, -0.0483, 0.0205, 0.1497, 0.3859, 0.2009, -0.0254, -0.014, -0.2146, -0.3174, -0.2044, -0.2728, -0.0956, 0.2287, 0.4197, 0.4121, 0.0439, -0.1469, -0.2732], [0.0746, 0.0746, 0.0256, 0.0251, -0.04, -0.1448, -0.455, -0.1466, 0.7389, 0.244, -0.0117, -0.1725, -0.0973, -0.2188, -0.1175, 0.0402, 0.1146, 0.1136, 0.0197, -0.0112, -0.0343]]};
  function drawEigFigure() {
    const host = document.getElementById('eigvec-fig');
    if (!host) return;
    const W = 900, H = 520, cols = 3, rows = 2, padL = 46, padR = 12, padT = 34, padB = 40, gapX = 28, gapY = 46;
    const pw = (W - padL - padR - gapX * (cols - 1)) / cols, ph = (H - padT - padB - gapY * (rows - 1)) / rows;
    const YM = 0.8, n = EIG_FIG.true[0].length;
    const ns = 'http://www.w3.org/2000/svg';
    let s = `<svg viewBox="0 0 ${W} ${H}" xmlns="${ns}" role="img" aria-label="Predicted versus ground-truth Laplacian eigenvectors psi 1 to psi 6" style="width:100%;height:auto;display:block;font-family:Inter,system-ui,sans-serif">`;
    for (let k = 0; k < 6; k++) {
      const r = Math.floor(k / cols), c = k % cols;
      const x0 = padL + c * (pw + gapX), y0 = padT + r * (ph + gapY);
      const X = i => x0 + (i / (n - 1)) * pw, Y = v => y0 + (1 - (v + YM) / (2 * YM)) * ph;
      s += `<text x="${x0 + pw / 2}" y="${y0 - 10}" text-anchor="middle" font-family="Georgia,serif" font-style="italic" font-size="16" fill="#1A1A18">ψ<tspan font-size="11" dy="4">${k + 1}</tspan></text>`;
      [-0.8, -0.4, 0, 0.4, 0.8].forEach(v => {
        s += `<line x1="${x0}" x2="${x0 + pw}" y1="${Y(v)}" y2="${Y(v)}" stroke="${v === 0 ? '#BFC3BB' : '#E6E7E2'}" stroke-width="1"/>`;
        if (c === 0) s += `<text x="${x0 - 7}" y="${Y(v) + 3.5}" text-anchor="end" font-size="10" fill="#6B6B66">${v.toFixed(1)}</text>`;
      });
      if (r === rows - 1) [0, 5, 10, 15, 20].forEach(i => {
        s += `<text x="${X(i)}" y="${y0 + ph + 16}" text-anchor="middle" font-size="10" fill="#6B6B66">${i}</text>`;
      });
      const path = arr => arr.map((v, i) => (i ? 'L' : 'M') + X(i).toFixed(1) + ' ' + Y(v).toFixed(1)).join(' ');
      s += `<path d="${path(EIG_FIG.true[k])}" fill="none" stroke="#1A1A18" stroke-width="1.8" stroke-linejoin="round"/>`;
      s += `<path d="${path(EIG_FIG.pred[k])}" fill="none" stroke="#3D6B5E" stroke-width="1.8" stroke-dasharray="5 3" stroke-linejoin="round"/>`;
      EIG_FIG.pred[k].forEach((v, i) => { s += `<circle cx="${X(i).toFixed(1)}" cy="${Y(v).toFixed(1)}" r="2" fill="#3D6B5E"/>`; });
    }
    s += `<text x="${padL + (W - padL - padR) / 2}" y="${H - 6}" text-anchor="middle" font-size="11" fill="#6B6B66">node (sorted by ψ₂)</text>`;
    s += `</svg>`;
    host.innerHTML = s;
  }
  drawEigFigure();

  // expose for a quick self-check in the console
  window.__lapCheck = () => {
    const L = laplacian(graph.pos.length, graph.edges);
    return Math.max(...spec.vectors.map((u, j) => Math.max(...L.map((row, i) => Math.abs(row.reduce((s, x, q) => s + x * u[q], 0) - spec.values[j] * u[i])))));
  };
  window.__wavCheck = () => ({ g: wav.g, Psi: wav.bank.Psi, P: wav.bank.P, anchors: wav.anchors, w0: wavVector(0) });
  window.__difCheck = () => ({ g: dif.g, d0: [1, 2, 3, 4].map(kk => difValue(0, kk)) });
})();