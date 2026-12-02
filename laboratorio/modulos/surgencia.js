// ==================================================================
//                    MÓDULO 5: SURGENCIA EN LA COSTA (ROSSBY / EKMAN)
// ==================================================================
// Corte perpendicular a la costa (océano a la izquierda, costa a la derecha, mirando hacia el norte).
// Mismo solver de dos capas (Boussinesq 2D, vorticidad–función corriente) más la corriente a lo largo
// de la costa v(x,z) y la rotación en plano f, sin variaciones a lo largo de la costa ("2.5D"):
//   D(om)/Dt = f dv/dz - db/dx          Dv/Dt = -f u + Fy(z)          Db/Dt = 0
//   · Viento a lo largo de la costa: fuerza de cuerpo Fy(z) = (tau/hm) e^{-(H-z)/hm} en la capa superficial.
//     El transporte de Ekman resultante es tau/f, perpendicular al viento.
//   · Fondo con plataforma que sube hacia la costa; sin flujo de densidad a través del fondo ni de la costa.
//   · Océano abierto: en la franja de la izquierda todo se relaja al estado de reposo.
//   · Roce lineal débil (drag) y renovación lenta de la estratificación (renew), como en el módulo 4, más un
//     calentamiento de la capa superficial (heat): sin él, el viento sostenido se lleva toda el agua tibia.
// Número en pantalla: Ro = c / (|f| L) = radio de Rossby interno / ancho de la plataforma (L),
// con c = sqrt(g' h1 h2 / H).
class CoastalUpwelling extends InternalWaves {
  constructor(nx = 240, nz = 60, Lx = 4, H = 1) {
    super(nx, nz, Lx, H);
    this.U0 = 0; this.Ls = 0; this.nonhyd = true;
    this.tau = 0; this.f = -0.8; this.hm = 0.1; this.Lo = 0.7; this.wall = 3; this.drag = 0.03; this.renew = 1 / 50; this.heat = 1 / 25;
    this.nu = 1.5e-3; this.kappa = 2e-4; this.iters = 20;
    this.zi = 0.75; this.delta = 0.025; this.shelf = 0.5; this.Lshelf = 1.0;
    this.v = new Float64Array(this.n); this.t3 = new Float64Array(this.n);
    this.build(true);
  }
  buildBarotropic() { /* no tide in this module */ }
  get c() { const h1 = this.H - this.zi; return Math.sqrt(this.db * h1 * this.zi / this.H); }
  bottom(x) { // height of the sea floor: flat offshore, rising over the shelf towards the coast
    const xc = (this.nx - (this.wall || 3)) * this.dx, s = (xc - x) / 1.6;
    return (this.shelf || 0.5) * Math.max(0, Math.min(1, 1 - s)) ** 1.3;
  }
  build(resetState) {
    const { nx, nz, dx, dz } = this, wl = this.wall || 3;
    for (let i = 0; i < nx; i++) {
      const isWall = i < wl || i >= nx - wl;
      this.hx[i] = this.bottom(i * dx);
      let kb = 1; while (kb * dz <= this.hx[i]) kb++;
      this.kb[i] = isWall ? nz + 1 : kb;
      for (let k = 0; k <= nz; k++) this.solid[k * nx + i] = (isWall || k < kb) ? 1 : 0;
    }
    this.setB0();
    if (resetState) { this.b.set(this.b0); this.om.fill(0); this.psip.fill(0); if (this.v) this.v.fill(0); this.t = 0; }
  }
  ghosts(a) { // copy fluid values into the sea floor and the walls, so nothing leaks through them
    const { nx, nz, kb } = this, wl = this.wall;
    for (let i = wl; i < nx - wl; i++) { const src = a[kb[i] * nx + i]; for (let k = 0; k < kb[i]; k++) a[k * nx + i] = src; }
    for (let k = 0; k <= nz; k++) {
      const r = k * nx, p = a[r + wl], q = a[r + nx - wl - 1];
      for (let i = 0; i < wl; i++) { a[r + i] = p; a[r + nx - 1 - i] = q; }
    }
  }
  step(dt) {
    const { nx, nz, dx, dz, u, w, om, b, b0, v, solid } = this, wl = this.wall;
    this.Q = 0; this.velocities(); this.ghosts(b); this.ghosts(v);
    const omN = this.t1, bN = this.t2, vN = this.t3;
    for (let k = 0; k <= nz; k++) {
      const z = k * dz, r = k * nx;
      for (let i = 0; i < nx; i++) {
        const j = r + i;
        if (solid[j]) { omN[j] = 0; bN[j] = b[j]; vN[j] = v[j]; continue; }
        const x = i * dx;
        const xm = x - 0.5 * dt * u[j], zm = z - 0.5 * dt * w[j];
        const um = this.interp(u, xm, zm), wm = this.interp(w, xm, zm), xd = x - dt * um, zd = z - dt * wm;
        omN[j] = k === nz ? 0 : this.interp(om, xd, zd);
        bN[j] = this.interpC(b, xd, zd);
        vN[j] = this.interp(v, xd, zd);
      }
    }
    const cx = dt / (2 * dx), nuc = this.nu * dt / (dx * dx), kac = this.kappa * dt / (dx * dx), cz = dt / (2 * dz);
    const hm = this.hm, f = this.f, fy0 = this.tau / hm * dt, fr = 1 / (1 + this.drag * dt), rn = this.renew * dt;
    const xCoast = (nx - wl) * dx, xOcean = wl * dx + this.Lo;
    for (let k = 1; k <= nz; k++) {
      const r = k * nx, fy = fy0 * Math.exp(-(this.H - k * dz) / hm);
      const rnk = k * dz > this.zi ? this.heat * dt : rn;      // the sun warms the surface layer faster
      for (let i = wl; i < nx - wl; i++) {
        const j = r + i; if (solid[j]) continue;
        const e = j + 1, wv = j - 1, dn = j - nx, up = j + nx, top = k === nz;
        const bE = bN[e], bW = bN[wv], bD = bN[dn], bU = top ? bN[dn] : bN[up];
        const vE = vN[e], vW = vN[wv], vD = vN[dn], vU = top ? vN[j] : vN[up];
        b[j] = bN[j] + kac * (bE + bW + bU + bD - 4 * bN[j]);
        b[j] += rnk * (b0[j] - b[j]);
        const x = i * dx, shelter = Math.max(0, Math.min(1, (xCoast - x) / 0.1));
        v[j] = (vN[j] - f * u[j] * dt + fy * shelter + nuc * (vE + vW + vU + vD - 4 * vN[j])) * fr;
        if (top) om[j] = 0;
        else {
          const oE = solid[e] ? 0 : omN[e], oW = solid[wv] ? 0 : omN[wv], oD = solid[dn] ? 0 : omN[dn];
          om[j] = (omN[j] - cx * (bE - bW) + f * cz * (vU - vD) + nuc * (oE + oW + omN[up] + oD - 4 * omN[j])) * fr;
        }
        const d = xOcean - x;
        if (d > 0) { const s = d / this.Lo, rr = 1.5 * s * s * dt; om[j] /= 1 + rr; v[j] /= 1 + rr; b[j] = (b[j] + rr * b0[j]) / (1 + rr); }
      }
    }
    this.t += dt;
    this.solvePsi(this.iters);
  }
  rossbyRadius() { const a = Math.abs(this.f); return a > 1e-6 ? this.c / a : Infinity; }
  // how much deep water there is at the surface next to the coast (0 = surface water, 1 = deep water)
  coast() {
    const { nx, nz, b, wall } = this; let s = 0, n = 0;
    for (let k = nz - 2; k <= nz; k++) for (let i = nx - wall - Math.round(0.07 * nx); i <= nx - wall - 3; i++) { s += b[k * nx + i]; n++; }
    return Math.min(1, Math.max(0, 0.5 - s / n / this.db));
  }
  // depth of the interface (b = 0) at a distance d from the coast, in units of H
  interfaceDepth(d) {
    const { nx, nz, dz, dx, b, wall } = this, ic = nx - wall - Math.round(d / dx);
    for (let k = nz; k >= this.kb[ic]; k--) if (b[k * nx + ic] <= 0) return this.H - k * dz;
    return this.H - this.kb[ic] * dz;
  }
  healthy() {
    for (let j = 0; j < this.n; j += 53) if (!(Math.abs(this.om[j]) < 1e4) || !(Math.abs(this.v[j]) < 1e3)) return false;
    return true;
  }
}

Lab.register('up', {
  html: `
    <section class="module" id="mod-up" role="tabpanel" aria-labelledby="tab-up">
      <div class="stage" id="stage-up">
        <canvas id="cv-up" aria-label="Simulación de un corte del océano frente a la costa: el viento sopla a lo largo de la costa y, por el giro de la Tierra, el agua de la superficie se aleja o se acerca a ella"></canvas>
        <div class="tag tl" id="up-wind">Viento</div>
        <div class="tag tr" id="up-modetag">Tierra girando</div>
        <div class="demo-chip" id="demo-up" hidden>Modo demostración · mueve el mouse para jugar</div>
        <div class="toast" id="toast-up" hidden></div>
      </div>
      <div class="panel">
        <div class="card controls">
          <div class="ctl wide">
            <label class="label" for="up-tau">Viento a lo largo de la costa <span class="fine">← →</span></label>
            <input type="range" id="up-tau" min="-100" max="100" step="1" value="55">
            <div class="ends"><span>← viento norte</span><span>calma</span><span>viento sur →</span></div>
          </div>
          <div class="ctl wide">
            <label class="label" for="up-lat">Latitud <output id="up-lat-out">—</output></label>
            <input type="range" id="up-lat" min="8" max="60" step="1" value="42">
            <div class="ends"><span>cerca del ecuador <span class="fine">↓</span></span><span><span class="fine">↑</span> cerca del polo</span></div>
          </div>
          <div class="ctl wide">
            <div class="label">La Tierra <span class="fine">G</span></div>
            <div class="seg" id="up-earth" style="--n:3"></div>
          </div>
          <div class="ctl">
            <button class="pill" id="up-calm" type="button">Cortar el viento <span class="fine">C</span></button>
          </div>
          <div class="ctl">
            <button class="pill" id="up-reset" type="button">Empezar de nuevo <span class="fine">R</span></button>
          </div>
        </div>
        <div class="card gauge">
          <div class="label">Número de Rossby · ancho de la franja junto a la costa</div>
          <div class="bignum"><span class="sym">Ro =</span><span class="val" id="up-val">—</span></div>
          <div class="regime" id="up-regime"><i></i><span>—</span></div>
          <p class="sub" id="up-regime-sub">—</p>
          <div class="gaugebox" id="up-gauge"></div>
          <div class="mixrow"><span class="label">Agua fría en la costa</span><div class="mixbar"><i id="up-cold"></i></div><output id="up-cold-out">0 %</output></div>
        </div>
        <div class="card explain">
          <h2>¿Por qué el agua de la costa es tan fría?</h2>
          <p>El viento sopla a lo largo de la costa. Como la Tierra gira, el agua de la superficie no sigue al viento: se desvía hacia un lado. En el hemisferio sur, hacia la izquierda.</p>
          <p>Con viento sur, el agua tibia de arriba se aleja de la costa y sube agua fría y con nutrientes desde el fondo. Eso es la <b>surgencia</b>, y por eso el mar de Chile es frío y tiene tanta vida.</p>
          <p class="fine" id="up-fine"></p>
        </div>
      </div>
    </section>`,
  init() {
    'use strict';
    const UP = { nx: 240, nz: 60, dt: 0.02, msStep: 4, lat: 42, earth: 1, regime: '', cold: 0, sky: 0.13, cliff: 0.05, kmPerUnit: 50, Rd42: 0.55 };
    const cu = new CoastalUpwelling(UP.nx, UP.nz, 4, 1);
    const cv = $('#cv-up'), ctx = cv.getContext('2d');
    const off = document.createElement('canvas'); off.width = UP.nx; off.height = UP.nz + 1;
    const offCtx = off.getContext('2d');
    const img = offCtx.createImageData(UP.nx, UP.nz + 1);
    const pix = new Uint32Array(img.data.buffer);
    const EARTH = [{ id: 'quieta', name: 'Quieta', hint: 'sin giro' }, { id: 'sur', name: 'Gira', hint: 'hemisferio sur' }, { id: 'norte', name: 'Gira', hint: 'hemisferio norte' }];
    const mapTau = (v) => Math.sign(v) * 0.03 * Math.pow(Math.abs(v) / 100, 1.3);
    const f42 = cu.c / UP.Rd42;
    function setF() { cu.f = UP.earth === 0 ? 0 : f42 * Math.sin(UP.lat * Math.PI / 180) / Math.sin(42 * Math.PI / 180) * (UP.earth === 1 ? -1 : 1); }
    const rossby = () => cu.rossbyRadius() / cu.Lshelf;
    function labels() {
      $('#up-lat-out').textContent = UP.lat + '° ' + (UP.earth === 2 ? 'N' : 'S');
      $('#up-modetag').textContent = UP.earth === 0 ? 'Tierra quieta' : 'Tierra girando · hemisferio ' + (UP.earth === 1 ? 'sur' : 'norte');
      const Rd = cu.rossbyRadius();
      $('#up-fine').textContent = isFinite(Rd)
        ? 'La franja donde sube o baja el agua mide más o menos un radio de Rossby: aquí, unos ' + fmtNum(Math.round(Rd * UP.kmPerUnit)) + ' km. Cerca del ecuador es más ancha.'
        : 'Con la Tierra quieta el viento solo arrastra el agua a lo largo de la costa. Sin giro no hay surgencia.';
    }

    const NP = 520;
    const P = { x: new Float32Array(NP), z: new Float32Array(NP), life: new Float32Array(NP) };
    const xMin = cu.wall * cu.dx, xMax = (cu.nx - cu.wall) * cu.dx;
    function spawn(i) { const x = xMin + 0.02 + Math.random() * (xMax - xMin - 0.04), h = cu.bottom(x); P.x[i] = x; P.z[i] = h + 0.03 + Math.random() * (cu.H - h - 0.05); P.life[i] = 4 + Math.random() * 10; }
    function restart() { cu.build(true); cu.velocities(); for (let i = 0; i < NP; i++) spawn(i); UP.cold = 0; labels(); }

    $('#up-tau').addEventListener('input', (e) => { cu.tau = mapTau(+e.target.value); });
    $('#up-lat').addEventListener('input', (e) => { UP.lat = +e.target.value; setF(); labels(); });
    const setEarthUI = segButtons($('#up-earth'), EARTH, (i) => { UP.earth = i; setEarthUI(i); setF(); labels(); });
    setEarthUI(UP.earth);
    const calm = () => setRange('#up-tau', 0);
    $('#up-calm').addEventListener('click', (e) => { calm(); if (e.detail > 0) e.currentTarget.blur(); });
    $('#up-reset').addEventListener('click', (e) => { restart(); if (e.detail > 0) e.currentTarget.blur(); });
    cu.tau = mapTau(+$('#up-tau').value); setF(); restart();

    const needle = buildGauge($('#up-gauge'), {
      aria: 'Escala del número de Rossby', min: 0.2, max: 5, map: Math.log10,
      zones: [
        { a: 0.2, b: 0.6, color: css('--calm') },
        { a: 0.6, b: 1.5, color: css('--warn') },
        { a: 1.5, b: 5, color: css('--hot') },
      ],
      ticks: [{ v: 0.2, label: '0.2', anchor: 'start' }, { v: 0.5, label: '0.5' }, { v: 1, label: '1' }, { v: 2, label: '2' }, { v: 5, label: '5', anchor: 'end' }],
      marks: [{ v: 0.35, label: 'franja angosta' }, { v: 0.95, label: 'media' }, { v: 2.7, label: 'franja ancha' }],
    });
    // +1: surface water leaves the coast (upwelling) · -1: it piles up against it (downwelling) · 0: neither
    const sense = () => (cu.f === 0 || Math.abs(cu.tau) < 1e-6) ? 0 : (cu.tau * cu.f < 0 ? 1 : -1);
    function setRegime() {
      const s = sense(), noSpin = cu.f === 0, noWind = Math.abs(cu.tau) < 1e-6; let c, t, d;
      if (noWind) { c = '--muted'; t = 'Sin viento'; d = 'Las capas vuelven lentamente a su lugar.'; }
      else if (noSpin) { c = '--muted'; t = 'Tierra quieta'; d = 'El viento solo arrastra el agua a lo largo de la costa. Sin giro no hay surgencia.'; }
      else if (s > 0) { c = '--calm'; t = 'Surgencia'; d = 'El agua tibia de arriba se aleja de la costa y sube agua fría desde el fondo.'; }
      else { c = '--warn'; t = 'Hundimiento'; d = 'El agua tibia se apila contra la costa y empuja el agua fría hacia abajo.'; }
      if (UP.regime === t) return; UP.regime = t;
      const box = $('#up-regime');
      box.querySelector('i').style.background = `var(${c})`; box.querySelector('span').textContent = t; $('#up-regime-sub').textContent = d;
    }

    function step(budget) {
      const n = clamp(Math.round(budget / UP.msStep), 1, 8);
      const t0 = performance.now();
      for (let i = 0; i < n; i++) cu.step(UP.dt);
      UP.msStep += ((performance.now() - t0) / n - UP.msStep) * 0.1;
      cu.velocities();
      const ts = n * UP.dt;
      for (let i = 0; i < NP; i++) {
        let x = P.x[i], z = P.z[i];
        x += cu.interp(cu.u, x, z) * ts; z += cu.interp(cu.w, x, z) * ts; P.life[i] -= ts;
        if (P.life[i] <= 0 || x <= xMin + 0.01 || x >= xMax - 0.01 || z <= cu.bottom(x) + 0.01 || z >= cu.H - 0.003) { spawn(i); continue; }
        P.x[i] = x; P.z[i] = z;
      }
      if (!cu.healthy()) { restart(); toast('#toast-up', 'La simulación se reinició'); }
    }
    function arrow(c, x0, y0, x1, y1, head) {
      const a = Math.atan2(y1 - y0, x1 - x0);
      c.beginPath(); c.moveTo(x0, y0); c.lineTo(x1 - Math.cos(a) * head * 0.8, y1 - Math.sin(a) * head * 0.8); c.stroke();
      c.beginPath(); c.moveTo(x1, y1); c.lineTo(x1 - head * Math.cos(a - 0.45), y1 - head * Math.sin(a - 0.45)); c.lineTo(x1 - head * Math.cos(a + 0.45), y1 - head * Math.sin(a + 0.45)); c.closePath(); c.fill();
    }
    function draw() {
      const dpr = fitCanvas(cv);
      const W = cv.width, H = cv.height, { nx, nz } = UP, wl = cu.wall;
      const R = letterbox(W, H, 3);
      const b = cu.b, inv = 1 / cu.db;
      for (let k = 0; k <= nz; k++) {
        const row = (nz - k) * nx, r = k * nx;
        for (let i = 0; i < nx; i++) {
          let t = b[r + i] * inv + 0.5; t = t < 0 ? 0 : t > 1 ? 1 : t;
          pix[row + i] = LUT_RHO[(t * 255) | 0];
        }
      }
      offCtx.putImageData(img, 0, 0);
      const c = ctx;
      c.fillStyle = css('--deep'); c.fillRect(0, 0, W, H);
      const wx = R.x, wy = R.y + R.h * UP.sky, ww = R.w * (1 - UP.cliff), wh = R.h * (1 - UP.sky);
      const sky = c.createLinearGradient(0, R.y, 0, wy); sky.addColorStop(0, '#0d2233'); sky.addColorStop(1, '#1b3d55');
      c.fillStyle = sky; c.fillRect(R.x, R.y, R.w, wy - R.y);
      c.imageSmoothingEnabled = true; c.imageSmoothingQuality = 'high';
      c.drawImage(off, wl, 0, nx - 2 * wl, nz + 1, wx, wy, ww, wh);
      const X = (x) => wx + (x - xMin) / (xMax - xMin) * ww, Y = (z) => wy + (1 - z / cu.H) * wh;
      // open ocean on the left: a soft veil
      const veil = c.createLinearGradient(wx, 0, X(xMin + cu.Lo), 0);
      veil.addColorStop(0, 'rgba(10, 24, 34, 0.4)'); veil.addColorStop(1, 'rgba(10, 24, 34, 0)');
      c.fillStyle = veil; c.fillRect(wx, wy, X(xMin + cu.Lo) - wx, wh);
      // particles
      c.fillStyle = 'rgba(233, 242, 244, 0.55)';
      const sz = Math.max(1.6, 1.4 * dpr);
      for (let i = 0; i < NP; i++) c.fillRect(X(P.x[i]) - sz / 2, Y(P.z[i]) - sz / 2, sz, sz);
      // sea floor (shelf) and the coast
      const rock = c.createLinearGradient(0, wy, 0, R.y + R.h); rock.addColorStop(0, css('--rock')); rock.addColorStop(1, '#6f5f45');
      c.fillStyle = rock; c.beginPath(); c.moveTo(wx, R.y + R.h);
      for (let i = 0; i <= 120; i++) { const x = xMin + (xMax - xMin) * i / 120; c.lineTo(X(x), Y(cu.bottom(x))); }
      c.lineTo(wx + ww, wy - R.h * 0.02); c.lineTo(R.x + R.w, wy - R.h * 0.07); c.lineTo(R.x + R.w, R.y + R.h); c.closePath(); c.fill();
      // surface
      c.strokeStyle = 'rgba(233, 242, 244, 0.85)'; c.lineWidth = 2 * dpr;
      c.beginPath(); c.moveTo(wx, wy); c.lineTo(wx + ww, wy); c.stroke();
      // Rossby radius, measured from the coast
      const fs = Math.round(clamp(R.h * 0.05, 12 * dpr, 20 * dpr));
      const Rd = cu.rossbyRadius();
      if (isFinite(Rd) && Rd < 3) {
        const xa = X(xMax - Rd), xb = X(xMax), yb = wy + fs * 0.75;
        c.strokeStyle = css('--buoy'); c.fillStyle = css('--buoy'); c.lineWidth = 2.5 * dpr;
        c.beginPath(); c.moveTo(xa, yb - 6 * dpr); c.lineTo(xa, yb + 6 * dpr); c.moveTo(xa, yb); c.lineTo(xb, yb); c.moveTo(xb, yb - 6 * dpr); c.lineTo(xb, yb + 6 * dpr); c.stroke();
        c.font = `700 ${Math.round(fs * 0.85)}px ${css('--f-body')}`; c.textBaseline = 'middle'; c.textAlign = 'right';
        c.fillText('radio de Rossby', xa - 8 * dpr, yb);
      }
      // wind in the sky: it blows along the coast, so we see it head-on (⊙ towards us, ⊗ away from us)
      const tau = cu.tau, strength = Math.pow(Math.abs(tau) / 0.03, 1 / 1.3);
      if (strength > 0.02) {
        c.strokeStyle = 'rgba(233, 242, 244, 0.85)'; c.fillStyle = 'rgba(233, 242, 244, 0.85)'; c.lineWidth = 2 * dpr;
        const rr = (wy - R.y) * (0.16 + 0.14 * strength), yy = R.y + (wy - R.y) * 0.56;
        for (let n = 4; n < 8; n++) {
          const xx = wx + ww * (n + 0.5) / 10;
          c.beginPath(); c.arc(xx, yy, rr, 0, 2 * Math.PI); c.stroke();
          if (tau > 0) { const q = rr * 0.62; c.beginPath(); c.moveTo(xx - q, yy - q); c.lineTo(xx + q, yy + q); c.moveTo(xx + q, yy - q); c.lineTo(xx - q, yy + q); c.stroke(); }
          else { c.beginPath(); c.arc(xx, yy, rr * 0.28, 0, 2 * Math.PI); c.fill(); }
        }
      }
      // labels
      c.font = `700 ${fs}px ${css('--f-body')}`; c.textBaseline = 'middle';
      c.fillStyle = '#0a1822'; c.textAlign = 'left'; c.fillText('agua tibia', wx + ww * 0.3, wy + fs * 2.1);
      c.fillStyle = 'rgba(233, 242, 244, 0.92)'; c.fillText('agua fría, con nutrientes', wx + ww * 0.3, wy + wh * 0.62);
      c.fillText('océano', wx + 12 * dpr, wy + wh * 0.3);
      c.fillStyle = '#2b2416'; c.textAlign = 'center'; c.fillText('plataforma', X(xMax - 0.75), Y(cu.bottom(xMax - 0.75)) + fs * 1.6);
      c.save(); c.translate(wx + ww + (R.x + R.w - wx - ww) * 0.5, wy + wh * 0.45); c.rotate(-Math.PI / 2);
      c.font = `700 ${Math.round(fs * 0.85)}px ${css('--f-body')}`; c.fillText('costa', 0, 0); c.restore();
      // small map seen from above: wind along the coast and where the surface water goes
      const mw = R.w * 0.19, mh = R.h * 0.42, mx = wx + 14 * dpr, my = R.y + R.h - mh - 12 * dpr;
      c.fillStyle = 'rgba(10, 24, 34, 0.82)'; c.strokeStyle = css('--line'); c.lineWidth = dpr;
      c.beginPath(); c.rect(mx, my, mw, mh); c.fill(); c.stroke();
      c.fillStyle = '#1d5878'; c.fillRect(mx + 1, my + fs * 1.5, mw * 0.72, mh - fs * 1.5 - 1);
      c.fillStyle = css('--rock'); c.fillRect(mx + mw * 0.72, my + fs * 1.5, mw * 0.28 - 1, mh - fs * 1.5 - 1);
      c.font = `700 ${Math.round(fs * 0.72)}px ${css('--f-body')}`; c.fillStyle = css('--fg'); c.textAlign = 'left';
      c.fillText('Desde arriba · norte ↑', mx + 8 * dpr, my + fs * 0.8);
      const cxm = mx + mw * 0.5, cym = my + fs * 1.5 + (mh - fs * 1.5) * 0.5, L = (mh - fs * 1.5) * 0.36;
      if (strength > 0.02) {
        const dirW = tau > 0 ? -1 : 1;                                   // screen y: north is up
        c.strokeStyle = css('--fg'); c.fillStyle = css('--fg'); c.lineWidth = 3 * dpr; c.lineCap = 'round';
        arrow(c, cxm + mw * 0.12, cym - dirW * L, cxm + mw * 0.12, cym + dirW * L, 9 * dpr);
        const s = sense();                                               // surface water: offshore (west) if s > 0
        c.strokeStyle = css('--buoy'); c.fillStyle = css('--buoy');
        if (s !== 0) arrow(c, cxm + (s > 0 ? mw * 0.02 : -mw * 0.34), cym, cxm + (s > 0 ? -mw * 0.34 : mw * 0.02), cym, 9 * dpr);
        else arrow(c, cxm - mw * 0.14, cym - dirW * L * 0.8, cxm - mw * 0.14, cym + dirW * L * 0.8, 9 * dpr);
        c.font = `700 ${Math.round(fs * 0.66)}px ${css('--f-body')}`; c.textAlign = 'center';
        c.fillStyle = css('--fg'); c.fillText('viento', cxm + mw * 0.12, my + mh - fs * 0.5);
        c.fillStyle = css('--buoy'); c.fillText('agua', cxm - mw * 0.2, my + mh - fs * 0.5);
      }
      // depth axis
      c.font = `700 ${Math.round(fs * 0.8)}px ${css('--f-body')}`; c.textAlign = 'left'; c.fillStyle = 'rgba(233, 242, 244, 0.8)';
      c.fillText('200 m', wx + mw + 26 * dpr, Y(0) - fs * 0.6);
    }
    function readout() {
      const Ro = rossby();
      $('#up-val').textContent = isFinite(Ro) ? Ro.toFixed(2) : '∞';
      needle(isFinite(Ro) ? Ro : 5); setRegime();
      UP.cold += (cu.coast() - UP.cold) * 0.15;
      const pct = Math.round(UP.cold * 100);
      $('#up-cold').style.width = pct + '%'; $('#up-cold-out').textContent = pct + ' %';
      const v = +$('#up-tau').value, a = Math.abs(v);
      const name = a < 3 ? 'Calma' : a < 40 ? 'Brisa' : a < 70 ? 'Viento fuerte' : 'Temporal';
      const bars = '▮'.repeat(Math.round(a / 25)) + '▯'.repeat(4 - Math.round(a / 25));
      $('#up-wind').innerHTML = `<span class="arrow">${bars}</span> ${name}${a < 3 ? '' : v > 0 ? ' del sur ⊗ se aleja de ti' : ' del norte ⊙ viene hacia ti'}`;
    }

    return {
      step, draw, readout, every: 3, reset: restart, lr: '#up-tau', ud: '#up-lat', udStep: 4,
      key(k) {
        if (k === 'c' || k === 'C') { calm(); return true; }
        if (k === 'g' || k === 'G') { $('#up-earth').children[UP.earth === 0 ? 1 : 0].click(); return true; }
        return false;
      },
      demo: [
        () => { setRange('#up-lat', 42); $('#up-earth').children[1].click(); restart(); setRange('#up-tau', 65); },
        () => { $('#up-earth').children[0].click(); restart(); },
        () => { $('#up-earth').children[1].click(); restart(); setRange('#up-tau', -65); },
      ],
      _dbg: () => ({ Ro: rossby(), t: cu.t, cold: cu.coast(), zc: cu.interfaceDepth(0.15), zo: cu.interfaceDepth(2.2), f: cu.f, tau: cu.tau, maxv: Math.max(...cu.v.map(Math.abs)), maxu: Math.max(...cu.u.map(Math.abs)) }),
    };
  },
});
