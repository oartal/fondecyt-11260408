// ==================================================================
//                    MÓDULO 4: VIENTO EN UN FIORDO (WEDDERBURN)
// ==================================================================
// Corte a lo largo de la cuenca de un fiordo, cerrada en sus dos extremos: cabeza (izquierda) y boca (derecha).
// Es el caso para el que está definido el número de Wedderburn (Thompson e Imberger, 1980).
// Mismo solver de dos capas de los módulos 2 y 3 (Boussinesq 2D, vorticidad–función corriente,
// no hidrostático), con fondo plano, paredes en los extremos y sin marea.
//   · Viento: fuerza de cuerpo F(z) = (tau/hm) e^{-(H-z)/hm} en la capa superficial, que entra a la
//     ecuación de vorticidad como dF/dz. La tapa rígida pone el gradiente de presión barotrópico.
//   · Sin flujo de densidad a través de paredes y fondo.
//   · Roce lineal débil (drag) y renovación lenta de la estratificación (renew), que representan el roce
//     con las paredes y el aporte de ríos y océano; sin ellos el viento termina mezclando toda la cuenca.
// Número en pantalla: W = g' h1² / (u*² L), con g' = salto de flotabilidad, h1 = grosor de la capa
// dulce, u*² = tau (cinemático) y L = largo de la cuenca.
class WindFjord extends InternalWaves {
  constructor(nx = 240, nz = 60, Lx = 4, H = 1) {
    super(nx, nz, Lx, H);
    this.U0 = 0; this.hs = 0; this.Ls = 0; this.nonhyd = true;
    this.tau = 0; this.hm = 0.1; this.Lo = 0; this.wall = 3; this.drag = 0.03; this.renew = 1 / 50;
    this.nu = 1.5e-3; this.kappa = 2e-4; this.iters = 20;
    this.zi = 0.75; this.delta = 0.025;
    this.build(true);
  }
  buildBarotropic() { /* no tide in this module */ }
  get L() { return (this.nx - 2 * (this.wall || 3)) * this.dx - (this.Lo || 0); }
  build(resetState) {
    const { nx, nz } = this, wl = this.wall || 3;
    for (let i = 0; i < nx; i++) {
      const isWall = i < wl || i >= nx - wl;
      this.hx[i] = 0; this.kb[i] = isWall ? nz + 1 : 1;
      for (let k = 0; k <= nz; k++) this.solid[k * nx + i] = (isWall || k < 1) ? 1 : 0;
    }
    this.setB0();
    if (resetState) { this.b.set(this.b0); this.om.fill(0); this.psip.fill(0); this.t = 0; }
  }
  step(dt) {
    const { nx, nz, dx, dz, u, w, om, b, b0, solid } = this, wl = this.wall;
    this.Q = 0; this.velocities();
    // ghost values of b inside walls and bottom, so nothing leaks through them
    for (let k = 1; k <= nz; k++) {
      const r = k * nx, a = b[r + wl], c = b[r + nx - wl - 1];
      for (let i = 0; i < wl; i++) { b[r + i] = a; b[r + nx - 1 - i] = c; }
    }
    for (let i = 0; i < nx; i++) b[i] = b[nx + i];
    const omN = this.t1, bN = this.t2;
    for (let k = 0; k <= nz; k++) {
      const z = k * dz, r = k * nx;
      for (let i = 0; i < nx; i++) {
        const j = r + i;
        if (solid[j]) { omN[j] = 0; bN[j] = b[j]; continue; }
        const x = i * dx;
        const xm = x - 0.5 * dt * u[j], zm = z - 0.5 * dt * w[j];
        const um = this.interp(u, xm, zm), wm = this.interp(w, xm, zm);
        omN[j] = k === nz ? 0 : this.interp(om, x - dt * um, z - dt * wm);
        bN[j] = this.interpC(b, x - dt * um, z - dt * wm);
      }
    }
    const cx = dt / (2 * dx), nuc = this.nu * dt / (dx * dx), kac = this.kappa * dt / (dx * dx);
    const hm = this.hm, fz0 = this.tau / (hm * hm) * dt;
    const fr = 1 / (1 + this.drag * dt), rn = this.renew * dt;
    const xEnd = (nx - wl) * dx, xOcean = xEnd - this.Lo, xHead = wl * dx;
    for (let k = 1; k <= nz; k++) {
      const r = k * nx, fz = fz0 * Math.exp(-(this.H - k * dz) / hm);
      for (let i = wl; i < nx - wl; i++) {
        const j = r + i, e = j + 1, wv = j - 1, dn = j - nx;
        const bE = bN[e], bW = bN[wv], bD = solid[dn] ? bN[j] : bN[dn];
        if (k === nz) {
          om[j] = 0;
          b[j] = bN[j] + kac * (bE + bW + 2 * bD - 4 * bN[j]);
        } else {
          const x = i * dx, shelter = Math.max(0, Math.min(1, (x - xHead) / 0.12, (xEnd - x) / 0.12));
          let o = omN[j] - cx * (bE - bW) + fz * shelter;
          o += nuc * (omN[e] + omN[wv] + omN[j + nx] + omN[dn] - 4 * omN[j]);
          om[j] = o * fr;
          b[j] = bN[j] + kac * (bE + bW + bN[j + nx] + bD - 4 * bN[j]);
        }
        b[j] += rn * (b0[j] - b[j]);
        const d = i * dx - xOcean;
        if (this.Lo > 0 && d > 0) {
          const s = d / this.Lo, rr = 1.5 * s * s * dt;
          om[j] /= 1 + rr; b[j] = (b[j] + rr * b0[j]) / (1 + rr);
        }
      }
    }
    this.t += dt;
    this.solvePsi(this.iters);
  }
  wedderburn() { const h1 = this.H - this.zi, t = Math.abs(this.tau); return t > 1e-6 ? this.db * h1 * h1 / (t * this.L) : Infinity; }
  // how salty the surface is near one end (0 = fresh layer, 1 = deep water); side 0 = head (left), 1 = mouth (right)
  end(side) {
    const { nx, nz, b, wall } = this; let s = 0, n = 0;
    const a = side ? nx - wall - Math.round(0.1 * nx) : wall + 3, c = side ? nx - wall - 4 : wall + Math.round(0.1 * nx);
    for (let k = nz - 2; k <= nz; k++) for (let i = a; i <= c; i++) { s += b[k * nx + i]; n++; }
    return Math.min(1, Math.max(0, 0.5 - s / n / this.db));
  }
  // slope of the interface: its height near the mouth minus its height near the head (in units of H)
  tilt() {
    const { nx, nz, dz, b, wall } = this, z = [0, 0];
    [wall + Math.round(0.08 * nx), nx - wall - Math.round(0.08 * nx)].forEach((ic, m) => {
      let zi = 0; for (let k = nz; k >= 1; k--) if (b[k * nx + ic] <= 0) { zi = k * dz; break; }
      z[m] = zi;
    });
    return z[1] - z[0];
  }
}

Lab.register('wd', {
  html: `
    <section class="module" id="mod-wd" role="tabpanel" aria-labelledby="tab-wd">
      <div class="stage" id="stage-wd">
        <canvas id="cv-wd" aria-label="Simulación de un fiordo en corte: el viento empuja la capa de agua dulce sobre el agua salada"></canvas>
        <div class="tag tl" id="wd-wind">Viento</div>
        <div class="tag tr">Corte a lo largo del fiordo · prototipo</div>
        <div class="demo-chip" id="demo-wd" hidden>Modo demostración · mueve el mouse para jugar</div>
        <div class="toast" id="toast-wd" hidden></div>
      </div>
      <div class="panel">
        <div class="card controls">
          <div class="ctl wide">
            <label class="label" for="wd-tau">Viento <span class="fine">← →</span></label>
            <input type="range" id="wd-tau" min="-100" max="100" step="1" value="35">
            <div class="ends"><span>← hacia la cabeza</span><span>calma</span><span>hacia la boca →</span></div>
          </div>
          <div class="ctl wide">
            <label class="label" for="wd-fresh">Agua dulce de ríos y lluvia <span class="fine">↑ ↓</span></label>
            <input type="range" id="wd-fresh" min="0" max="100" step="1" value="45">
            <div class="ends"><span>verano seco</span><span>invierno lluvioso</span></div>
          </div>
          <div class="ctl wide">
            <label class="label" for="wd-layer">Grosor de la capa dulce <output id="wd-layer-out">—</output></label>
            <input type="range" id="wd-layer" min="0" max="100" step="1" value="40">
          </div>
          <div class="ctl">
            <button class="pill" id="wd-calm" type="button">Cortar el viento <span class="fine">C</span></button>
          </div>
          <div class="ctl">
            <button class="pill" id="wd-reset" type="button">Empezar de nuevo <span class="fine">R</span></button>
          </div>
        </div>
        <div class="card gauge">
          <div class="label">Número de Wedderburn · capas contra viento</div>
          <div class="bignum"><span class="sym">W =</span><span class="val" id="wd-val">—</span></div>
          <div class="regime" id="wd-regime"><i></i><span>—</span></div>
          <p class="sub" id="wd-regime-sub">—</p>
          <div class="gaugebox" id="wd-gauge"></div>
          <div class="mixrow"><span class="label" id="wd-salt-label">Sal en la superficie</span><div class="mixbar"><i id="wd-salt"></i></div><output id="wd-salt-out">0 %</output></div>
        </div>
        <div class="card explain">
          <h2>¿Puede el viento sacar agua del fondo?</h2>
          <p>El viento empuja el agua dulce de la superficie hacia un extremo del fiordo y la apila ahí. Para ocupar su lugar, por el otro extremo sube el agua salada de abajo.</p>
          <p>Si el viento es fuerte, o la capa dulce es delgada, el agua profunda llega hasta la superficie. En los fiordos de la Patagonia se le suele llamar surgencia, aunque aquí basta el viento: no hace falta que la Tierra gire.</p>
          <p class="fine">Los científicos comparan el empuje del viento con el aguante de las capas usando el número de Wedderburn. Cuando baja de 1, aflora el agua de abajo.</p>
        </div>
      </div>
    </section>`,
  init() {
    'use strict';
    const WD = { nx: 240, nz: 60, dt: 0.02, msStep: 4, Hm: 50, regime: '', salt: 0, sky: 0.13, cliff: 0.05 };
    const fj = new WindFjord(WD.nx, WD.nz, 4, 1);
    const cv = $('#cv-wd'), ctx = cv.getContext('2d');
    const off = document.createElement('canvas'); off.width = WD.nx; off.height = WD.nz + 1;
    const offCtx = off.getContext('2d');
    const img = offCtx.createImageData(WD.nx, WD.nz + 1);
    const pix = new Uint32Array(img.data.buffer);
    const map = {
      tau: (v) => Math.sign(v) * 0.06 * Math.pow(Math.abs(v) / 100, 1.5),
      db: (t) => 0.35 + 1.65 * t / 100,
      h1: (t) => 0.15 + 0.25 * t / 100,
    };
    function labels() { $('#wd-layer-out').textContent = Math.round((fj.H - fj.zi) * WD.Hm) + ' m'; }

    const NP = 520;
    const P = { x: new Float32Array(NP), z: new Float32Array(NP), life: new Float32Array(NP) };
    const xMin = fj.wall * fj.dx, xMax = (fj.nx - fj.wall) * fj.dx;
    function spawn(i) { P.x[i] = xMin + 0.02 + Math.random() * (xMax - xMin - 0.04); P.z[i] = 0.04 + Math.random() * (fj.H - 0.06); P.life[i] = 4 + Math.random() * 10; }
    function restart() { fj.build(true); fj.velocities(); for (let i = 0; i < NP; i++) spawn(i); WD.salt = 0; labels(); }

    let timer = null;
    $('#wd-tau').addEventListener('input', (e) => { fj.tau = map.tau(+e.target.value); });
    $('#wd-fresh').addEventListener('input', (e) => {
      const nd = map.db(+e.target.value), r = nd / fj.db; fj.db = nd;
      for (let j = 0; j < fj.n; j++) fj.b[j] *= r;
      fj.setB0();
    });
    $('#wd-layer').addEventListener('input', (e) => { fj.zi = fj.H - map.h1(+e.target.value); labels(); clearTimeout(timer); timer = setTimeout(restart, 200); });
    const calm = () => setRange('#wd-tau', 0);
    $('#wd-calm').addEventListener('click', (e) => { calm(); if (e.detail > 0) e.currentTarget.blur(); });
    $('#wd-reset').addEventListener('click', (e) => { restart(); if (e.detail > 0) e.currentTarget.blur(); });
    fj.tau = map.tau(+$('#wd-tau').value); fj.db = map.db(+$('#wd-fresh').value); fj.zi = fj.H - map.h1(+$('#wd-layer').value);
    restart();

    const needle = buildGauge($('#wd-gauge'), {
      aria: 'Escala del número de Wedderburn', min: 0.2, max: 30, map: Math.log10,
      zones: [
        { a: 0.2, b: 1, color: css('--hot') },
        { a: 1, b: 3, color: css('--warn') },
        { a: 3, b: 30, color: css('--calm') },
      ],
      ticks: [{ v: 0.2, label: '0.2', anchor: 'start' }, { v: 1, label: '1' }, { v: 3, label: '3' }, { v: 10, label: '10' }, { v: 30, label: '30', anchor: 'end' }],
      marks: [{ v: 0.45, label: 'gana el viento' }, { v: 1.75, label: 'al límite' }, { v: 9.5, label: 'ganan las capas' }],
    });
    function setRegime(W) {
      const toSea = fj.tau > 0; let c, t, s;
      if (!isFinite(W)) { c = '--muted'; t = 'Sin viento'; s = 'Las capas descansan planas. Si venían inclinadas, quedan meciéndose de un extremo al otro.'; }
      else if (W < 1) { c = '--hot'; t = 'Gana el viento'; s = toSea ? 'El viento apila la capa dulce contra la boca, y en la cabeza del fiordo el agua salada del fondo llega a la superficie.' : 'El viento apila la capa dulce contra la cabeza del fiordo, y en la boca el agua salada del fondo llega a la superficie.'; }
      else if (W < 3) { c = '--warn'; t = 'Al límite'; s = toSea ? 'La frontera queda muy inclinada: en la cabeza del fiordo el agua salada está casi en la superficie.' : 'La frontera queda muy inclinada: en la boca el agua salada está casi en la superficie.'; }
      else { c = '--calm'; t = 'Ganan las capas'; s = 'El viento inclina un poco la frontera, pero el agua salada sigue abajo.'; }
      const key = t + toSea; if (WD.regime === key) return; WD.regime = key;
      const box = $('#wd-regime');
      box.querySelector('i').style.background = `var(${c})`; box.querySelector('span').textContent = t; $('#wd-regime-sub').textContent = s;
    }

    function step(budget) {
      const n = clamp(Math.round(budget / WD.msStep), 1, 8);
      const t0 = performance.now();
      for (let i = 0; i < n; i++) fj.step(WD.dt);
      WD.msStep += ((performance.now() - t0) / n - WD.msStep) * 0.1;
      fj.velocities();
      const ts = n * WD.dt;
      for (let i = 0; i < NP; i++) {
        let x = P.x[i], z = P.z[i];
        x += fj.interp(fj.u, x, z) * ts; z += fj.interp(fj.w, x, z) * ts; P.life[i] -= ts;
        if (P.life[i] <= 0 || x <= xMin + 0.01 || x >= xMax - 0.01 || z <= 0.02 || z >= fj.H - 0.003) { spawn(i); continue; }
        P.x[i] = x; P.z[i] = z;
      }
      if (!fj.healthy()) { restart(); toast('#toast-wd', 'La simulación se reinició'); }
    }
    function draw(now) {
      const dpr = fitCanvas(cv);
      const W = cv.width, H = cv.height, { nx, nz } = WD, wl = fj.wall;
      const R = letterbox(W, H, 3);
      const b = fj.b, inv = 1 / fj.db;
      for (let k = 0; k <= nz; k++) {
        const row = (nz - k) * nx, r = Math.max(k, 1) * nx;
        for (let i = 0; i < nx; i++) {
          let t = b[r + i] * inv + 0.5; t = t < 0 ? 0 : t > 1 ? 1 : t;
          pix[row + i] = LUT_RHO[(t * 255) | 0];
        }
      }
      offCtx.putImageData(img, 0, 0);
      const c = ctx;
      c.fillStyle = css('--deep'); c.fillRect(0, 0, W, H);
      // layout inside the 3:1 box: sky on top, cliff (head of the fjord) on the left, sea floor at the bottom
      const wx = R.x + R.w * WD.cliff, wy = R.y + R.h * WD.sky, ww = R.w * (1 - 2 * WD.cliff), wh = R.h * (1 - WD.sky) - R.h * 0.04;
      const sky = c.createLinearGradient(0, R.y, 0, wy); sky.addColorStop(0, '#0d2233'); sky.addColorStop(1, '#1b3d55');
      c.fillStyle = sky; c.fillRect(R.x, R.y, R.w, wy - R.y);
      c.imageSmoothingEnabled = true; c.imageSmoothingQuality = 'high';
      c.drawImage(off, wl, 0, nx - 2 * wl, nz, wx, wy, ww, wh);
      const X = (x) => wx + (x - xMin) / (xMax - xMin) * ww, Y = (z) => wy + (1 - z / fj.H) * wh;
      // particles
      c.fillStyle = 'rgba(233, 242, 244, 0.55)';
      const sz = Math.max(1.6, 1.4 * dpr);
      for (let i = 0; i < NP; i++) c.fillRect(X(P.x[i]) - sz / 2, Y(P.z[i]) - sz / 2, sz, sz);
      // sea floor and cliff
      const rock = c.createLinearGradient(0, R.y, 0, R.y + R.h); rock.addColorStop(0, css('--rock')); rock.addColorStop(1, '#6f5f45');
      c.fillStyle = rock; c.fillRect(R.x, wy + wh, R.w, R.y + R.h - wy - wh);
      c.beginPath(); c.moveTo(R.x, R.y + R.h); c.lineTo(R.x, R.y + R.h * 0.02); c.lineTo(wx * 0.55 + R.x * 0.45, R.y + R.h * 0.05); c.lineTo(wx, wy - R.h * 0.01); c.lineTo(wx, R.y + R.h); c.closePath(); c.fill();
      const rx = wx + ww, re = R.x + R.w;
      c.beginPath(); c.moveTo(re, R.y + R.h); c.lineTo(re, wy - R.h * 0.05); c.lineTo(rx * 0.5 + re * 0.5, wy - R.h * 0.07); c.lineTo(rx, wy - R.h * 0.01); c.lineTo(rx, R.y + R.h); c.closePath(); c.fill();
      // surface
      c.strokeStyle = 'rgba(233, 242, 244, 0.85)'; c.lineWidth = 2 * dpr;
      c.beginPath(); c.moveTo(wx, wy); c.lineTo(wx + ww, wy); c.stroke();
      // wind streaks in the sky: length and speed follow the wind
      const tau = fj.tau, strength = Math.pow(Math.abs(tau) / 0.06, 1 / 1.5), dir = Math.sign(tau);
      if (strength > 0.02) {
        c.strokeStyle = 'rgba(233, 242, 244, 0.7)'; c.fillStyle = 'rgba(233, 242, 244, 0.7)'; c.lineWidth = 2 * dpr; c.lineCap = 'round';
        const len = ww * (0.02 + 0.05 * strength), span = ww / 9, shift = ((now || 0) / 1000 * (0.3 + 1.6 * strength) * span * dir) % span;
        for (let r = 0; r < 2; r++) for (let n = -1; n < 10; n++) {
          const x0 = wx + n * span + shift + (r ? span / 2 : 0), y = R.y + (wy - R.y) * (r ? 0.72 : 0.42);
          const a = dir > 0 ? x0 : x0 + len, e = dir > 0 ? x0 + len : x0;
          if (Math.min(a, e) < wx || Math.max(a, e) > wx + ww) continue;
          c.beginPath(); c.moveTo(a, y); c.lineTo(e, y); c.stroke();
          c.beginPath(); c.moveTo(e + dir * 6 * dpr, y); c.lineTo(e, y - 4 * dpr); c.lineTo(e, y + 4 * dpr); c.closePath(); c.fill();
        }
      }
      // labels
      const fs = Math.round(clamp(R.h * 0.05, 12 * dpr, 20 * dpr));
      c.font = `700 ${fs}px ${css('--f-body')}`; c.textBaseline = 'middle';
      c.fillStyle = 'rgba(233, 242, 244, 0.92)'; c.textAlign = 'left';
      c.fillText('agua salada', wx + 14 * dpr, wy + wh * 0.86);
            c.fillStyle = '#0a1822'; c.textAlign = 'center'; c.fillText('agua dulce', wx + ww * 0.5, wy + fs * 0.9);
      c.save(); c.translate(R.x + (wx - R.x) * 0.5, wy + wh * 0.55); c.rotate(-Math.PI / 2); c.fillStyle = '#2b2416'; c.textAlign = 'center';
      c.font = `700 ${Math.round(fs * 0.85)}px ${css('--f-body')}`; c.fillText('cabeza del fiordo', 0, 0); c.restore();
      c.save(); c.translate(wx + ww + (R.x + R.w - wx - ww) * 0.5, wy + wh * 0.55); c.rotate(-Math.PI / 2); c.fillStyle = '#2b2416'; c.textAlign = 'center';
      c.font = `700 ${Math.round(fs * 0.85)}px ${css('--f-body')}`; c.fillText('boca', 0, 0); c.restore();
      // depth axis
      c.font = `700 ${Math.round(fs * 0.8)}px ${css('--f-body')}`; c.textAlign = 'right'; c.fillStyle = 'rgba(233, 242, 244, 0.8)';
      c.strokeStyle = 'rgba(233, 242, 244, 0.5)'; c.lineWidth = dpr;
      for (const d of [25, 50]) {
        const yy = Y(1 - d / WD.Hm);
        c.beginPath(); c.moveTo(wx + ww - 6 * dpr, yy); c.lineTo(wx + ww, yy); c.stroke();
        c.fillText(d + ' m', wx + ww - 10 * dpr, yy - (d === 50 ? fs * 0.6 : 0));
      }
    }
    function readout() {
      const W = fj.wedderburn();
      $('#wd-val').textContent = isFinite(W) ? (W >= 10 ? W.toFixed(0) : W.toFixed(2)) : '∞';
      needle(isFinite(W) ? W : 30); setRegime(W);
      if (fj.tau !== 0) WD.side = fj.tau > 0 ? 0 : 1;
      WD.salt += (fj.end(WD.side || 0) - WD.salt) * 0.15;
      const pct = Math.round(WD.salt * 100);
      $('#wd-salt-label').textContent = 'Sal arriba, en la ' + (WD.side ? 'boca' : 'cabeza');
      $('#wd-salt').style.width = pct + '%'; $('#wd-salt-out').textContent = pct + ' %';
      const v = +$('#wd-tau').value, a = Math.abs(v);
      const name = a < 3 ? 'Calma' : a < 40 ? 'Brisa' : a < 70 ? 'Viento fuerte' : 'Temporal';
      const bars = '▮'.repeat(Math.round(a / 25)) + '▯'.repeat(4 - Math.round(a / 25));
      $('#wd-wind').innerHTML = `<span class="arrow">${bars}</span> ${name}${a < 3 ? '' : v > 0 ? ' → hacia la boca' : ' ← hacia la cabeza del fiordo'}`;
    }

    return {
      step, draw: () => draw(performance.now()), readout, every: 3, reset: restart, lr: '#wd-tau', ud: '#wd-fresh',
      key(k) { if (k === 'c' || k === 'C') { calm(); return true; } return false; },
      demo: [
        () => { setRange('#wd-fresh', 45); setRange('#wd-layer', 40); restart(); setRange('#wd-tau', 75); },
        () => { setRange('#wd-tau', 0); },
        () => { setRange('#wd-tau', -75); },
      ],
      _dbg: () => ({ W: fj.wedderburn(), t: fj.t, salt: [fj.end(0), fj.end(1)], tilt: fj.tilt(), tau: fj.tau, db: fj.db, L: fj.L, maxu: Math.max(...fj.u.map(Math.abs)) }),
    };
  },
});
