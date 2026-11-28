/*
 * Hero animation: a simulated host–microbe Gibbs point process.
 *
 * - Host cells (hollow circles) are fixed, placed in six tissue patches.
 * - Microbes (orange dots) follow a spatial birth–death Metropolis–Hastings
 *   sampler (Geyer & Møller) with Papangelou conditional intensity
 *     lambda(u | x) = beta * exp(theta * g_host(u)) * gamma^{t_R(u)},
 *   i.e. attraction to host cells and Strauss-type inhibition between microbes.
 * - Contour lines show a Gaussian kernel estimate of the microbe intensity,
 *   drawn with marching squares and eased over time so they glide smoothly.
 *
 * Everything is simulated for illustration; nothing is fitted to data.
 */
(function () {
  'use strict';

  // ---- parameters --------------------------------------------------------
  var W = 1600, H = 1000;            // simulation window (drawn with "cover" scaling)
  var SEED = 5;
  var P = { beta: 30, theta: 1.4, hostScale: 70, gamma: 0.35, R: 22 };
  var STEP_MS = 160;                 // one sampler step every 160 ms
  var FRAME_MS = 33;                 // draw at ~30 frames per second
  var KDE_SIGMA = 75, NX = 80, NY = 50, LEVELS = 12;

  var COLORS = {
    bg: '#EEF1F4',
    fg: '#05366E',
    line: 'rgba(5, 54, 110, 0.3)',
    warm: '#C2410C',
    warmRGB: '194, 65, 12'
  };

  // ---- seeded random numbers ----------------------------------------------
  var rs = SEED * 7919 + 13;
  function rand() { rs = (rs * 1103515245 + 12345) % 2147483648; return rs / 2147483648; }
  function gauss() {
    var u = Math.max(rand(), 1e-9), v = rand();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }

  // ---- host cells: six patches spread evenly across the width ---------------
  var hosts = [], patches = [], NP = 6;
  for (var k = 0; k < NP; k++) {
    patches.push([
      140 + (k + 0.5) * (1320 / NP) + (rand() - 0.5) * 120,
      (k % 2 === 0 ? 330 : 680) + (rand() - 0.5) * 200
    ]);
  }
  for (var tries = 0; hosts.length < 64 && tries < 8000; tries++) {
    var pc = patches[Math.floor(rand() * NP)];
    var hx = pc[0] + gauss() * 120, hy = pc[1] + gauss() * 120;
    if (hx < 20 || hx > W - 20 || hy < 20 || hy > H - 20) continue;
    var ok = true;
    for (var i = 0; i < hosts.length; i++) {
      var ddx = hosts[i][0] - hx, ddy = hosts[i][1] - hy;
      if (ddx * ddx + ddy * ddy < 55 * 55) { ok = false; break; }
    }
    if (ok) hosts.push([hx, hy]);
  }

  // ---- microbes and the birth–death sampler -----------------------------------
  var mic = [], ghosts = [], clock = 0, dirty = true;
  for (var m = 0; m < 40; m++) mic.push({ x: rand() * W, y: rand() * H, born: -1e9 });

  function hostField(x, y) {
    var inv = 1 / (2 * P.hostScale * P.hostScale), g = 0;
    for (var i = 0; i < hosts.length; i++) {
      var dx = hosts[i][0] - x, dy = hosts[i][1] - y;
      g += Math.exp(-(dx * dx + dy * dy) * inv);
    }
    return Math.min(g, 2.5);
  }
  function lambda(x, y, skip) {
    var t = 0;
    for (var i = 0; i < mic.length; i++) {
      if (i === skip) continue;
      var dx = mic[i].x - x, dy = mic[i].y - y;
      if (dx * dx + dy * dy < P.R * P.R) t++;
    }
    return P.beta * Math.exp(P.theta * hostField(x, y)) * Math.pow(P.gamma, t);
  }
  function step(k) {
    for (var j = 0; j < k; j++) {
      var n = mic.length;
      if (rand() < 0.5) {
        // birth: uniform proposal, accept with min(1, lambda / (n + 1))
        var u = rand() * W, v = rand() * H;
        if (n < 260 && rand() < lambda(u, v, -1) / (n + 1)) { mic.push({ x: u, y: v, born: clock }); dirty = true; }
      } else if (n > 0) {
        // death: random point, accept with min(1, n / lambda)
        var idx = Math.floor(rand() * n), q = mic[idx];
        if (rand() < n / lambda(q.x, q.y, idx)) { mic.splice(idx, 1); ghosts.push({ x: q.x, y: q.y, t: clock }); dirty = true; }
      }
    }
    ghosts = ghosts.filter(function (g) { return clock - g.t < 1500; });
  }

  // ---- kernel intensity estimate, eased toward its target ---------------------
  var dxg = W / (NX - 1), dyg = H / (NY - 1), Ftarget = null, Fcur = null, topLevel = 0;
  function computeTarget() {
    var inv = 1 / (2 * KDE_SIGMA * KDE_SIGMA), T = [];
    for (var iy = 0; iy < NY; iy++) {
      var row = new Float32Array(NX);
      for (var ix = 0; ix < NX; ix++) {
        var x = ix * dxg, y = iy * dyg, v = 0;
        for (var p = 0; p < mic.length; p++) {
          var ex = x - mic[p].x, ey = y - mic[p].y;
          if (ex > 250 || ex < -250 || ey > 250 || ey < -250) continue;
          v += Math.exp(-(ex * ex + ey * ey) * inv);
        }
        row[ix] = v;
      }
      T.push(row);
    }
    Ftarget = T;
  }
  function easeField(dt) {
    if (dirty || !Ftarget) { computeTarget(); dirty = false; }
    var alpha = Fcur ? 1 - Math.exp(-dt / 2000) : 1;   // ~2 s time constant
    if (!Fcur) Fcur = Ftarget.map(function (r) { return Float32Array.from(r); });
    var fmax = 0;
    for (var by = 0; by < NY; by++) for (var bx = 0; bx < NX; bx++) {
      Fcur[by][bx] += alpha * (Ftarget[by][bx] - Fcur[by][bx]);
      if (Fcur[by][bx] > fmax) fmax = Fcur[by][bx];
    }
    topLevel = topLevel ? topLevel + alpha * (Math.max(3, fmax) - topLevel) : Math.max(3, fmax);
  }

  // marching squares: add the segments of one iso-level to the current path
  function isoPath(ctx, F, level) {
    function lerp(a, b, fa, fb) { return a + (level - fa) / (fb - fa) * (b - a); }
    for (var yy = 0; yy < NY - 1; yy++) for (var xx = 0; xx < NX - 1; xx++) {
      var a = F[yy][xx], b = F[yy][xx + 1], c = F[yy + 1][xx + 1], e = F[yy + 1][xx];
      var idx = (a > level ? 8 : 0) | (b > level ? 4 : 0) | (c > level ? 2 : 0) | (e > level ? 1 : 0);
      if (idx === 0 || idx === 15) continue;
      var x0 = xx * dxg, y0 = yy * dyg, x1 = x0 + dxg, y1 = y0 + dyg;
      var T = [lerp(x0, x1, a, b), y0], R = [x1, lerp(y0, y1, b, c)];
      var B = [lerp(x0, x1, e, c), y1], L = [x0, lerp(y0, y1, a, e)];
      var s = [];
      switch (idx) {
        case 1: case 14: s.push(L, B); break;
        case 2: case 13: s.push(B, R); break;
        case 3: case 12: s.push(L, R); break;
        case 4: case 11: s.push(T, R); break;
        case 5: s.push(L, T, B, R); break;
        case 6: case 9: s.push(T, B); break;
        case 7: case 8: s.push(L, T); break;
        case 10: s.push(T, R, L, B); break;
      }
      for (var q = 0; q < s.length; q += 2) { ctx.moveTo(s[q][0], s[q][1]); ctx.lineTo(s[q + 1][0], s[q + 1][1]); }
    }
  }

  // ---- drawing --------------------------------------------------------------
  var canvas = document.getElementById('hero-canvas');
  if (!canvas) return;
  var ctx = canvas.getContext('2d');
  var nmEl = document.getElementById('nm'), nhEl = document.getElementById('nh');
  if (nhEl) nhEl.textContent = hosts.length;
  var scale = 1, offX = 0, offY = 0, dpr = 1;

  function resize() {
    dpr = Math.min(window.devicePixelRatio || 1, 2);
    var r = canvas.getBoundingClientRect();
    canvas.width = Math.round(r.width * dpr);
    canvas.height = Math.round(r.height * dpr);
    // "cover" scaling, like preserveAspectRatio="xMidYMid slice"
    scale = Math.max(r.width / W, r.height / H);
    offX = (r.width - W * scale) / 2;
    offY = (r.height - H * scale) / 2;
  }

  function circle(x, y, r) { ctx.moveTo(x + r, y); ctx.arc(x, y, r, 0, 2 * Math.PI); }

  function draw() {
    var w = canvas.width / dpr, h = canvas.height / dpr;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = COLORS.bg;
    ctx.fillRect(0, 0, w, h);
    ctx.setTransform(dpr * scale, 0, 0, dpr * scale, dpr * offX, dpr * offY);
    var px = 1 / scale; // one CSS pixel in simulation units

    // contour lines
    ctx.lineWidth = px;
    ctx.strokeStyle = COLORS.line;
    ctx.beginPath();
    for (var l = 1; l < LEVELS; l++) isoPath(ctx, Fcur, topLevel * l / LEVELS);
    ctx.stroke();
    ctx.lineWidth = 1.6 * px;
    ctx.strokeStyle = COLORS.fg;
    ctx.beginPath();
    isoPath(ctx, Fcur, topLevel * (LEVELS - 1.5) / LEVELS);
    ctx.stroke();

    // host cells
    ctx.beginPath();
    for (var i = 0; i < hosts.length; i++) circle(hosts[i][0], hosts[i][1], 7);
    ctx.fillStyle = COLORS.bg; ctx.fill();
    ctx.lineWidth = 1.5 * px; ctx.strokeStyle = COLORS.fg; ctx.stroke();

    // deaths: expanding, fading rings
    ctx.lineWidth = 1.2 * px;
    for (var g = 0; g < ghosts.length; g++) {
      var age = clock - ghosts[g].t;
      ctx.strokeStyle = 'rgba(' + COLORS.warmRGB + ',' + (0.6 * (1 - age / 1500)).toFixed(3) + ')';
      ctx.beginPath(); circle(ghosts[g].x, ghosts[g].y, 3 + 9 * age / 1500); ctx.stroke();
    }

    // microbes: newborns grow in, then settle to 3 px
    ctx.fillStyle = COLORS.warm;
    ctx.beginPath();
    for (var k = 0; k < mic.length; k++) {
      var a = clock - mic[k].born, r = 3;
      if (a < 500) r = 5 * a / 500; else if (a < 1600) r = 5 - 2 * (a - 500) / 1100;
      if (r > 0.2) circle(mic[k].x, mic[k].y, r);
    }
    ctx.fill();

    if (nmEl) nmEl.textContent = mic.length;
  }

  // ---- animation loop ---------------------------------------------------------
  var reduce = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  var playing = !reduce, visible = true, last = 0, acc = 0;
  var btn = document.getElementById('play');

  function setPlaying(p) {
    playing = p;
    if (btn) {
      btn.textContent = p ? '❚❚ pause' : '▶ play';
      btn.setAttribute('aria-label', p ? 'Pause animation' : 'Play animation');
    }
  }
  if (btn) btn.addEventListener('click', function () { setPlaying(!playing); });

  // pause while the hero is scrolled out of view
  if ('IntersectionObserver' in window) {
    new IntersectionObserver(function (entries) { visible = entries[0].isIntersecting; })
      .observe(canvas);
  }

  function loop(ts) {
    requestAnimationFrame(loop);
    if (!last) last = ts;
    var dt = ts - last;
    if (!playing || !visible) { last = ts; return; }
    if (dt < FRAME_MS) return;
    last = ts;
    dt = Math.min(dt, 200);
    clock += dt;
    acc += dt;
    while (acc >= STEP_MS) { step(1); acc -= STEP_MS; }
    easeField(dt);
    draw();
  }

  window.addEventListener('resize', function () { resize(); draw(); });
  resize();
  // warm start: run the sampler ahead so the page opens near equilibrium
  // (with reduced motion, run longer and show a still equilibrium state)
  step(reduce ? 4000 : 1500);
  mic.forEach(function (q) { q.born = -1e9; });
  ghosts = [];
  easeField(FRAME_MS);
  draw();
  setPlaying(playing);
  requestAnimationFrame(loop);
})();
