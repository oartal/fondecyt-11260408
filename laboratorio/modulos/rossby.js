// ==================================================================
//                    MÓDULO 4: ROSSBY
// ==================================================================
// La marea en un golfo visto desde arriba (problema de Taylor).
// Aguas someras lineales de una capa, plano f, en unidades adimensionales:
//   longitud = largo de onda de la marea (c·T), tiempo = período de la marea (T), c = 1.
//   eta_t = -(u_x + v_y) ;  u_t = +f v - eta_x - r u ;  v_t = -f u - eta_y - r v
// Malla C, avance forward–backward. Boca abierta (izquierda): entra una onda de Kelvin y la
// onda reflejada sale por radiación (Flather). Las otras tres orillas son paredes.
// Con estos anchos (< 0.42 largos de onda) solo se propagan ondas de Kelvin.
// Número en pantalla: Ro = c / (|f| W) = radio de Rossby / ancho del golfo.
class TidalGulf {
  constructor(nx, ny, dx) {
    this.nx = nx; this.ny = ny; this.dx = dx; this.n = nx * ny;
    this.eta = new Float64Array(this.n); this.u = new Float64Array(this.n); this.v = new Float64Array(this.n);
    this.uW = new Float64Array(ny);
    this.hi = new Float64Array(this.n).fill(-1e9); this.lo = new Float64Array(this.n).fill(1e9);
    this.rng = new Float64Array(this.n); this.hasRange = false;
    this.f = 0; this.r = 0.2; this.A = 1; this.dt = 0.002; this.t = 0;
  }
  step() {
    const { nx, ny, dx, eta, u, v, uW, dt, f } = this;
    const cd = dt / dx, fd = f * dt, fr = 1 - this.r * dt, W = ny * dx;
    // incoming Kelvin wave at the mouth: eta = u = A e^{-f (y - y0)} cos(2 pi t), trapped against one shore
    const amp = this.A * Math.min(1, this.t) * Math.cos(2 * Math.PI * this.t);
    for (let j = 0; j < ny; j++) {
      const y = (j + 0.5) * dx;
      const ext = amp * Math.exp(-f * (y - (f >= 0 ? 0 : W)));
      uW[j] = 2 * ext - eta[j * nx];
    }
    for (let j = 0; j < ny; j++) {
      const r = j * nx, rs = r - nx;
      for (let i = 0; i < nx; i++) {
        const k = r + i;
        eta[k] -= cd * (u[k] - (i > 0 ? u[k - 1] : uW[j]) + v[k] - (j > 0 ? v[rs + i] : 0));
      }
    }
    const doU = () => {
      for (let j = 0; j < ny; j++) {
        const r = j * nx, rs = r - nx;
        for (let i = 0; i < nx - 1; i++) {
          const k = r + i;
          const vb = 0.25 * (v[k] + v[k + 1] + (j > 0 ? v[rs + i] + v[rs + i + 1] : 0));
          u[k] = (u[k] + fd * vb - cd * (eta[k + 1] - eta[k])) * fr;
        }
        u[r + nx - 1] = 0;
      }
    };
    const doV = () => {
      for (let j = 0; j < ny - 1; j++) {
        const r = j * nx, rn = r + nx;
        for (let i = 0; i < nx; i++) {
          const k = r + i;
          const ub = 0.25 * (u[k] + u[rn + i] + (i > 0 ? u[k - 1] + u[rn + i - 1] : uW[j] + uW[j + 1]));
          v[k] = (v[k] - fd * ub - cd * (eta[rn + i] - eta[k])) * fr;
        }
      }
      v.fill(0, (ny - 1) * nx, ny * nx);
    };
    if (Math.round(this.t / dt) & 1) { doV(); doU(); } else { doU(); doV(); }
    // tidal range, one tidal period at a time
    const { hi, lo } = this;
    for (let k = 0; k < this.n; k++) { const e = eta[k]; if (e > hi[k]) hi[k] = e; if (e < lo[k]) lo[k] = e; }
    const before = Math.floor(this.t); this.t += dt;
    if (Math.floor(this.t) > before) {
      if (this.t > 2.5) { for (let k = 0; k < this.n; k++) this.rng[k] = hi[k] - lo[k]; this.hasRange = true; }
      hi.fill(-1e9); lo.fill(1e9);
    }
  }
  healthy() { for (let k = 0; k < this.n; k += 31) if (!(Math.abs(this.eta[k]) < 50)) return false; return true; }
}

Lab.register('ro', {
  html: `
    <section class="module" id="mod-ro" role="tabpanel" aria-labelledby="tab-ro">
      <div class="stage" id="stage-ro">
        <canvas id="cv-ro" aria-label="Simulación, vista desde arriba, de la marea entrando a un golfo sobre una Tierra que gira"></canvas>
        <div class="tag tl" id="ro-time">Marea</div>
        <div class="tag tr" id="ro-modetag">Tierra girando</div>
        <div class="tag bl">Vista desde arriba · claro: marea alta · oscuro: marea baja</div>
        <div class="demo-chip" id="demo-ro" hidden>Modo demostración · mueve el mouse para jugar</div>
        <div class="toast" id="toast-ro" hidden></div>
      </div>
      <div class="panel">
        <div class="card controls">
          <div class="ctl wide">
            <label class="label" for="ro-width">Ancho del golfo <output id="ro-width-out">—</output></label>
            <input type="range" id="ro-width" min="12" max="80" step="1" value="58">
            <div class="ends"><span>angosto <span class="fine">←</span></span><span><span class="fine">→</span> ancho</span></div>
          </div>
          <div class="ctl wide">
            <label class="label" for="ro-lat">Latitud <output id="ro-lat-out">—</output></label>
            <input type="range" id="ro-lat" min="5" max="70" step="1" value="42">
            <div class="ends"><span>cerca del ecuador <span class="fine">↓</span></span><span><span class="fine">↑</span> cerca del polo</span></div>
          </div>
          <div class="ctl wide">
            <div class="label">La Tierra <span class="fine">G</span></div>
            <div class="seg" id="ro-earth" style="--n:3"></div>
          </div>
          <div class="ctl wide">
            <div class="label">Tipo de ola <span class="fine">O</span></div>
            <div class="seg" id="ro-waves" style="--n:2"></div>
          </div>
        </div>
        <div class="card gauge">
          <div class="label">Número de Rossby · la ola contra el giro de la Tierra</div>
          <div class="bignum"><span class="sym">Ro =</span><span class="val" id="ro-val">—</span></div>
          <div class="regime" id="ro-regime"><i></i><span>—</span></div>
          <p class="sub" id="ro-regime-sub">—</p>
          <div class="gaugebox" id="ro-gauge"></div>
          <div class="mixrow"><span class="label">Marea en la boya</span><div class="mixbar"><i id="ro-buoy"></i></div><output id="ro-buoy-out">— %</output></div>
        </div>
        <div class="card explain">
          <h2>¿Por qué la marea da vueltas?</h2>
          <p>La marea entra al golfo como una ola muy larga, rebota al fondo y vuelve a salir. Si la Tierra estuviera quieta, el agua subiría pareja de orilla a orilla y habría una <b>línea</b> donde casi no hay marea.</p>
          <p>Pero la Tierra gira y empuja la ola contra una costa: entra pegada a una orilla y sale pegada a la otra. La línea se vuelve un <b>punto</b>, y la marea da vueltas a su alrededor.</p>
          <p class="fine" id="ro-fine"></p>
        </div>
      </div>
    </section>`,
  init() {
    'use strict';
    // canvas grid 240 × 80 (3:1). The gulf is NXG cells long (1.25 tidal wavelengths) and `rows` cells wide.
    const RO = { nx: 240, ny: 80, i0: 16, NXG: 216, LEN: 1.25, rows: 58, lat: 42, earth: 1, wave: 0, regime: '', buoy: 0, msStep: 1 };
    const DX = RO.LEN / RO.NXG, OMEGA = 7.2921e-5, TM2 = 12.42 * 3600;
    const WAVES = [
      { id: 'marea', name: 'Marea', hint: 'rápida · mar grande', c: Math.sqrt(9.81 * 100), bar: 500 },
      { id: 'escondida', name: 'Ola escondida', hint: 'lenta · fiordo', c: Math.sqrt(0.02 * 20), bar: 10 },
    ];
    const EARTH = [{ id: 'quieta', name: 'Quieta', hint: 'sin giro' }, { id: 'sur', name: 'Gira', hint: 'hemisferio sur' }, { id: 'norte', name: 'Gira', hint: 'hemisferio norte' }];
    let gulf = null;
    const cv = $('#cv-ro'), ctx = cv.getContext('2d');
    const off = document.createElement('canvas'); off.width = RO.nx; off.height = RO.ny;
    const offCtx = off.getContext('2d');
    const img = offCtx.createImageData(RO.nx, RO.ny);
    const pix = new Uint32Array(img.data.buffer);
    const LUT = new Uint32Array(256);
    (() => {
      const low = hexToRgb('#0b1838'), sea = hexToRgb('#1d5878'), high = hexToRgb('#9be8cf');
      for (let i = 0; i < 256; i++) { const t = i / 255; LUT[i] = pack(t < 0.5 ? mix(low, sea, t / 0.5) : mix(sea, high, (t - 0.5) / 0.5)); }
    })();
    const LAND = pack(hexToRgb('#7d6c50'));

    // dimensional helpers (km)
    const lambdaKm = () => WAVES[RO.wave].c * TM2 / 1000;
    const widthKm = () => RO.rows * DX * lambdaKm();
    const fDim = () => 2 * OMEGA * Math.sin(RO.lat * Math.PI / 180);            // 1/s, magnitude
    const rossbyKm = () => WAVES[RO.wave].c / fDim() / 1000;
    const rossby = () => RO.earth === 0 ? Infinity : rossbyKm() / widthKm();
    function setF() { if (gulf) gulf.f = RO.earth === 0 ? 0 : fDim() * TM2 * (RO.earth === 1 ? -1 : 1); }
    const km = (v) => fmtNum(v >= 100 ? Math.round(v / 10) * 10 : v) + ' km';
    function labels() {
      $('#ro-width-out').textContent = km(widthKm()) + ' de ancho';
      $('#ro-lat-out').textContent = RO.lat + '° ' + (RO.earth === 2 ? 'N' : 'S');
      $('#ro-modetag').textContent = RO.earth === 0 ? 'Tierra quieta' : 'Tierra girando · hemisferio ' + (RO.earth === 1 ? 'sur' : 'norte');
      $('#ro-fine').textContent = 'El giro se nota cuando el golfo es más ancho que el radio de Rossby, que aquí mide ' + km(rossbyKm()) + '. ' +
        (RO.wave === 0 ? 'La marea es una ola rápida: solo nota el giro en mares muy grandes.' : 'Las olas escondidas son lentas: notan el giro hasta en un fiordo de pocos kilómetros.');
    }
    function restart() { gulf = new TidalGulf(RO.NXG, RO.rows, DX); setF(); RO.buoy = 0; labels(); }

    let timer = null;
    $('#ro-width').addEventListener('input', (e) => { RO.rows = +e.target.value; labels(); clearTimeout(timer); timer = setTimeout(restart, 180); });
    $('#ro-lat').addEventListener('input', (e) => { RO.lat = +e.target.value; setF(); labels(); });
    const setEarthUI = segButtons($('#ro-earth'), EARTH, (i) => { RO.earth = i; setEarthUI(i); setF(); labels(); });
    const setWaveUI = segButtons($('#ro-waves'), WAVES, (i) => { RO.wave = i; setWaveUI(i); labels(); });
    setEarthUI(RO.earth); setWaveUI(RO.wave);

    const needle = buildGauge($('#ro-gauge'), {
      aria: 'Escala del número de Rossby', min: 0.3, max: 30, map: Math.log10,
      zones: [
        { a: 0.3, b: 1, color: css('--hot') },
        { a: 1, b: 3, color: css('--warn') },
        { a: 3, b: 30, color: css('--calm') },
      ],
      ticks: [{ v: 0.3, label: '0.3', anchor: 'start' }, { v: 1, label: '1' }, { v: 3, label: '3' }, { v: 10, label: '10' }, { v: 30, label: '30', anchor: 'end' }],
      marks: [{ v: 0.55, label: 'manda el giro' }, { v: 1.75, label: 'se nota' }, { v: 9.5, label: 'no se nota' }],
    });
    function setRegime(Ro) {
      let c, t, s;
      if (!isFinite(Ro)) { c = '--muted'; t = 'Tierra quieta'; s = 'Sin giro, la marea sube pareja en las dos orillas y deja una línea donde casi no hay marea.'; }
      else if (Ro < 1) { c = '--hot'; t = 'Manda el giro'; s = 'El golfo es más ancho que el radio de Rossby: la marea viaja pegada a la costa y da vueltas alrededor de un punto.'; }
      else if (Ro < 3) { c = '--warn'; t = 'El giro se nota'; s = 'La marea ya es más alta en una orilla que en la otra, y empieza a dar vueltas.'; }
      else { c = '--calm'; t = 'El giro no se nota'; s = 'El golfo es angosto: la marea sube y baja casi pareja de orilla a orilla.'; }
      if (RO.regime === t) return;
      RO.regime = t;
      const box = $('#ro-regime');
      box.querySelector('i').style.background = `var(${c})`; box.querySelector('span').textContent = t; $('#ro-regime-sub').textContent = s;
    }

    // places worth marking: the buoy on the shore and the spots with almost no tide
    const j0 = () => Math.floor((RO.ny - RO.rows) / 2);
    const nodeI = (m) => RO.NXG - Math.round((0.25 + 0.5 * m) / DX);        // a quarter wavelength from the head, then every half
    function quietSpot(m) {
      const g = gulf, ic = nodeI(m), w = Math.round(0.14 / DX); let best = 1e9, bi = ic, bj = 0, top = 0;
      for (let j = 0; j < g.ny; j++) for (let i = Math.max(2, ic - w); i <= Math.min(g.nx - 3, ic + w); i++) {
        const v = g.rng[j * g.nx + i]; if (v < best) { best = v; bi = i; bj = j; } if (v > top) top = v;
      }
      return { i: bi, j: bj, quiet: best < 0.35 * Math.max(top, 1e-6) };
    }

    function step(budget) {
      const n = clamp(Math.round(budget / RO.msStep), 1, 2);
      const t0 = performance.now();
      for (let s = 0; s < n; s++) gulf.step();
      RO.msStep += ((performance.now() - t0) / n - RO.msStep) * 0.1;
      if (!gulf.healthy()) { restart(); toast('#toast-ro', 'La simulación se reinició'); }
    }
    function draw() {
      const dpr = fitCanvas(cv);
      const W = cv.width, H = cv.height, { nx, ny, i0, NXG } = RO;
      const R = letterbox(W, H, nx / ny);
      const g = gulf, rows = g.ny, jA = j0(), eta = g.eta, sc = 0.5 / (1.5 * g.A);
      for (let jj = 0; jj < ny; jj++) {
        const row = (ny - 1 - jj) * nx, j = jj - jA, inside = j >= 0 && j < rows;
        for (let ii = 0; ii < nx; ii++) {
          const i = ii - i0;
          if (!inside || i >= NXG) { pix[row + ii] = LAND; continue; }
          const a = eta[j * g.nx + (i < 0 ? 0 : i)] * sc * 2;
          const t = 0.5 + 0.5 * Math.sign(a) * Math.pow(Math.min(1, Math.abs(a)), 0.65);
          pix[row + ii] = LUT[(t * 255) | 0];
        }
      }
      offCtx.putImageData(img, 0, 0);
      const c = ctx;
      c.fillStyle = css('--deep'); c.fillRect(0, 0, W, H);
      c.imageSmoothingEnabled = true; c.imageSmoothingQuality = 'high';
      c.drawImage(off, R.x, R.y, R.w, R.h);
      const X = (i) => R.x + (i + i0) / nx * R.w, Y = (j) => R.y + (1 - (j + jA) / ny) * R.h;   // gulf cell edges
      // land (crisp) and coastline
      const grd = c.createLinearGradient(0, R.y, 0, R.y + R.h);
      grd.addColorStop(0, css('--rock')); grd.addColorStop(1, '#6f5f45');
      c.fillStyle = grd;
      c.fillRect(R.x, R.y, R.w, Y(rows) - R.y); c.fillRect(R.x, Y(0), R.w, R.y + R.h - Y(0)); c.fillRect(X(NXG), R.y, R.x + R.w - X(NXG), R.h);
      c.strokeStyle = 'rgba(233, 242, 244, 0.85)'; c.lineWidth = 2 * dpr; c.lineJoin = 'round';
      c.beginPath(); c.moveTo(R.x, Y(rows)); c.lineTo(X(NXG), Y(rows)); c.lineTo(X(NXG), Y(0)); c.lineTo(R.x, Y(0)); c.stroke();
      const fs = Math.round(clamp(R.h * 0.05, 12 * dpr, 20 * dpr));
      c.font = `700 ${fs}px ${css('--f-body')}`; c.textBaseline = 'middle';
      // spots with almost no tide (once a full tide has been measured)
      if (g.hasRange) {
        for (let m = 0; m < 2; m++) {
          const q = quietSpot(m); if (!q.quiet) continue;
          c.strokeStyle = css('--buoy'); c.fillStyle = css('--buoy'); c.lineWidth = 2.5 * dpr;
          if (RO.earth === 0) {
            c.setLineDash([7 * dpr, 6 * dpr]); c.beginPath(); c.moveTo(X(q.i + 0.5), Y(rows)); c.lineTo(X(q.i + 0.5), Y(0)); c.stroke(); c.setLineDash([]);
          } else {
            c.beginPath(); c.arc(X(q.i + 0.5), Y(q.j + 0.5), 7 * dpr, 0, 2 * Math.PI); c.stroke();
            c.beginPath(); c.arc(X(q.i + 0.5), Y(q.j + 0.5), 2 * dpr, 0, 2 * Math.PI); c.fill();
          }
          if (m === 0) {
            c.textAlign = 'center';
            const below = Y(0) + fs * 0.9 < R.y + R.h - 4 * dpr;
            c.fillText(RO.earth === 0 ? 'línea casi sin marea' : 'punto casi sin marea', X(q.i + 0.5), below ? Y(0) + fs * 0.9 : Y(q.j + 0.5) + fs * 1.3);
          }
        }
      }
      // buoy on the shore, facing the first quiet spot
      const bx = X(nodeI(0) + 0.5), by = Y(rows - 0.5);
      c.fillStyle = css('--warn'); c.strokeStyle = '#0a1822'; c.lineWidth = 2 * dpr;
      c.beginPath(); c.arc(bx, by, 6 * dpr, 0, 2 * Math.PI); c.fill(); c.stroke();
      c.fillStyle = '#2b2416'; c.textAlign = 'center';
      if (Y(rows) - R.y > fs * 1.3) c.fillText('boya', bx, Y(rows) - fs * 0.8);
      // labels
      c.fillStyle = 'rgba(233, 242, 244, 0.92)'; c.textAlign = 'left';
      if (rows > 18) { c.fillText('océano', R.x + 10 * dpr, Y(rows / 2) - fs * 0.7); c.fillText('→ entra la marea', R.x + 10 * dpr, Y(rows / 2) + fs * 0.7); }
      c.fillStyle = '#2b2416'; c.textAlign = 'right';
      if (R.y + R.h - Y(0) > fs * 2.6) c.fillText('tierra', X(NXG) - 10 * dpr, R.y + R.h - fs * 0.9);
      // scale bar
      const bar = WAVES[RO.wave].bar, bw = bar / lambdaKm() / DX / nx * R.w, sx = X(NXG) - bw - 14 * dpr, sy = Y(0) - 12 * dpr;
      c.strokeStyle = 'rgba(233, 242, 244, 0.9)'; c.lineWidth = 2 * dpr;
      c.beginPath(); c.moveTo(sx, sy - 5 * dpr); c.lineTo(sx, sy); c.lineTo(sx + bw, sy); c.lineTo(sx + bw, sy - 5 * dpr); c.stroke();
      c.fillStyle = 'rgba(233, 242, 244, 0.95)'; c.textAlign = 'center'; c.font = `700 ${Math.round(fs * 0.8)}px ${css('--f-body')}`;
      if (rows > 14) c.fillText(bar + ' km', sx + bw / 2, sy - fs * 0.7);
    }
    function readout() {
      const Ro = rossby();
      $('#ro-val').textContent = isFinite(Ro) ? (Ro >= 10 ? Ro.toFixed(0) : Ro.toFixed(2)) : '∞';
      needle(isFinite(Ro) ? Ro : 30); setRegime(Ro);
      const g = gulf;
      if (g.hasRange) {
        const m = clamp(g.rng[(g.ny - 1) * g.nx + nodeI(0)] / (2 * g.A), 0, 1);
        RO.buoy += (m - RO.buoy) * 0.1;
        const pct = Math.round(RO.buoy * 100);
        $('#ro-buoy').style.width = pct + '%'; $('#ro-buoy-out').textContent = pct + ' %';
      } else { $('#ro-buoy').style.width = '0%'; $('#ro-buoy-out').textContent = '…'; }
      const ph = g.t % 1, q = Math.cos(2 * Math.PI * ph);
      const bars = '▮'.repeat(Math.round(Math.abs(q) * 4)) + '▯'.repeat(4 - Math.round(Math.abs(q) * 4));
      $('#ro-time').innerHTML = `<span class="arrow">${bars}</span> ${q >= 0 ? 'Marea subiendo en la boca' : 'Marea bajando en la boca'} · hora ${(ph * 12.4).toFixed(1)} de 12.4`;
    }

    restart();
    return {
      step, draw, readout, every: 3, reset: restart, lr: '#ro-width', ud: '#ro-lat', udStep: 4,
      key(k) {
        if (k === 'g' || k === 'G') { $('#ro-earth').children[RO.earth === 0 ? 1 : 0].click(); return true; }
        if (k === 'o' || k === 'O') { $('#ro-waves').children[1 - RO.wave].click(); return true; }
        return false;
      },
      demo: [
        () => { setRange('#ro-lat', 42); setRange('#ro-width', 64); $('#ro-earth').children[1].click(); },
        () => { $('#ro-earth').children[0].click(); },
        () => { $('#ro-earth').children[1].click(); },
      ],
      _dbg: () => ({ Ro: rossby(), t: gulf.t, has: gulf.hasRange, q0: gulf.hasRange ? quietSpot(0) : null, q1: gulf.hasRange ? quietSpot(1) : null, rows: gulf.ny, buoy: RO.buoy, max: Math.max(...gulf.eta), wkm: widthKm(), rdkm: rossbyKm() }),
    };
  },
});
