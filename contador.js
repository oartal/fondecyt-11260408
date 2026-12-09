/* Contador de visitas y tiempo de uso. Avisa a una hoja de cálculo privada del proyecto.
   No usa cookies y no guarda nombres ni direcciones. Para no contar tus propias visitas en un
   navegador, abre una vez el sitio agregando ?nocontar al final de la dirección (?contar lo revierte). */
(function () {
  'use strict';
  var URL = 'https://script.google.com/macros/s/AKfycbxnlFt6POtiq9-a6SHy5_qBsfsVMGVDEqUZCUs0tDL7tRV7TuHhKLFpRhNbOc3_bnol8g/exec';
  try {
    if (/[?&]nocontar\b/.test(location.search)) localStorage.setItem('nocontar', '1');
    if (/[?&]contar\b/.test(location.search)) localStorage.removeItem('nocontar');
    if (localStorage.getItem('nocontar')) return;
  } catch (e) { /* sin almacenamiento: se cuenta igual */ }
  if (!URL || URL.indexOf('http') !== 0 || location.protocol === 'file:') return;

  var id = Math.random().toString(36).slice(2, 10);          // distinto en cada carga de página: no identifica a nadie
  var pagina = location.pathname.replace(/^\/fondecyt-11260408/, '').replace(/index\.html$/, '') || '/';
  var origen = '';
  try { var h = document.referrer ? new URL_(document.referrer).hostname : ''; if (h && h !== location.hostname) origen = h; } catch (e) { /* sin origen */ }
  function URL_(u) { var a = document.createElement('a'); a.href = u; return a; }
  var dispositivo = window.matchMedia && matchMedia('(max-width: 700px)').matches ? 'celular' : 'computador';

  function envia(d) {
    d.id = id; d.pagina = pagina; d.origen = origen; d.dispositivo = dispositivo;
    var s = JSON.stringify(d);
    try {
      if (navigator.sendBeacon && navigator.sendBeacon(URL, s)) return;
      fetch(URL, { method: 'POST', mode: 'no-cors', keepalive: true, body: s });
    } catch (e) { /* sin red: no se cuenta */ }
  }

  // Tiempo de uso: solo cuenta mientras la pestaña está a la vista y hubo actividad en el último minuto.
  var seg = 0, modulos = {}, ultima = Date.now(), enviado = -1;
  ['pointermove', 'pointerdown', 'keydown', 'scroll', 'touchstart'].forEach(function (ev) {
    window.addEventListener(ev, function () { ultima = Date.now(); }, { passive: true });
  });
  setInterval(function () {
    if (document.hidden || Date.now() - ultima > 60000) return;
    seg++;
    var m = typeof Lab !== 'undefined' && Lab && Lab.active;                  // módulo abierto del Laboratorio, si esta página lo tiene
    if (m) modulos[m] = (modulos[m] || 0) + 1;
  }, 1000);
  function salida() { if (seg === enviado) return; enviado = seg; envia({ tipo: 'salida', seg: seg, modulos: modulos }); }
  document.addEventListener('visibilitychange', function () { if (document.hidden) salida(); });
  window.addEventListener('pagehide', salida);

  envia({ tipo: 'entrada' });
})();
