/*
 * Laboratorio virtual de figuras de corrosión — simulador teórico
 * ----------------------------------------------------------------
 * Modelo físico (todas las magnitudes en SI salvo que se indique µm o s):
 *
 * 1) Golpe (contacto de Hertz + ley de Schmid)
 *      p0 = 3F / (2 π a_c²),   τ(r) = 0.31 p0 (a_c/r)²   (r > a_c)
 *      El cristal desliza en {110}<1-10> donde τ(r) ≥ τ_CRSS  →  R_p = a_c √(τ0/τ_CRSS)
 *
 * 2) Densidad de dislocaciones (relación de Orowan)
 *      γ_p = (τ − τ_CRSS)/θ  (acotada a 0.01),   ρ = γ_p / (b x̄)
 *      Se concentra en brazos (roseta): ⟨100⟩ → tornillo, ⟨110⟩ → borde; más ρ_fondo.
 *      Las posiciones se sortean con un proceso de Poisson (método de rechazo).
 *
 * 3) Umbral de revelado (Cabrera–Levine)
 *      E0 = μ b² / (4 π K),  K = 1 (tornillo), 1 − ν (borde)
 *      Δg = kT σ / Ω,   Δg_c = π γ² / (2 E0)  →  σ_c = Δg_c Ω / kT
 *
 * 4) Velocidades de disolución
 *      v_l = βΩc_eq (1 − e^−σ)                         (escalones)
 *      J_s = J0 exp(−π a γ² Ω / (kT)² σ),  v_s = a (π J_s v_l² / 3)^(1/3)   (superficie)
 *      v_d = a v_l Δg / γ   si σ ≥ σ_c,  si no v_d = v_s  (sobre la dislocación)
 *      w += v_l dt,   h += (v_d − v_s) dt,   tan α = (v_d − v_s)/v_l
 *
 * 5) Microscopio y conteo
 *      D_campo = 18 mm / M_obj,   δ = 0.61 λ / NA,   δ_ef = max(δ, D/700)
 *      Visible si 2w ≥ δ_ef, h ≥ 3·rugosidad y h/w ≥ 0.03; figuras que se tocan
 *      (max(|Δx|,|Δy|) < w_i + w_j) se cuentan como una (unión-búsqueda en rejilla).
 *      ρ̂ = N_obs / A_campo.   Aproximación analítica: Σ exp(−16 ρ w²).
 */

// ---------- constantes físicas (SI) ----------
const A0 = 5.64e-10,
  B = A0 / Math.SQRT2,
  OM = A0 ** 3 / 4,
  AST = A0 / 2,
  MU = 14e9,
  NU = 0.25,
  KT = 1.380649e-23 * 295;
const OPT = { 4: { NA: 0.1 }, 10: { NA: 0.25 }, 40: { NA: 0.65 } };
const CAP = 80000;
const $ = (id) => document.getElementById(id);
const P = {};
const ids = ["F", "ac", "tauc", "theta", "xbar", "rbg", "sig", "gam", "kl", "j0", "tind", "dt"];
const fmt = (v, d = 2) =>
  Number(v).toLocaleString("es-MX", { maximumFractionDigits: d, minimumFractionDigits: 0 });
const sci = (v) => {
  if (!isFinite(v) || v <= 0) return "0";
  const e = Math.floor(Math.log10(v));
  const m = v / 10 ** e;
  return e >= -2 && e <= 4
    ? fmt(v, e < 0 ? 3 : 1)
    : fmt(m, 2) +
        "×10" +
        String(e)
          .replace("-", "⁻")
          .replace(/\d/g, (c) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[c]);
};
const labels = {
  F: (v) => fmt(v, 1) + " N",
  ac: (v) => fmt(v, 0) + " µm",
  tauc: (v) => fmt(v, 1) + " MPa",
  theta: (v) => fmt(v, 0) + " MPa",
  xbar: (v) => fmt(v, 1) + " mm",
  rbg: (v) => sci(10 ** v) + " cm⁻²",
  sig: (v) => fmt(v, 2),
  gam: (v) => fmt(v, 3) + " J/m²",
  kl: (v) => fmt(v, 2) + " µm/s",
  j0: (v) => sci(10 ** v) + " m⁻²s⁻¹",
  tind: (v) => fmt(v, 1) + " s",
  dt: (v) => fmt(v, 0) + " s",
};
function read() {
  for (const k of ids) {
    P[k] = parseFloat($(k).value);
    $("o" + k).textContent = labels[k](P[k]);
  }
  P.obj = parseInt($("obj").value);
  $("dip").textContent = "Sumergir " + P.dt + " s";
}

// ---------- modelo: golpe → densidad ----------
function golpe() {
  const ac = P.ac * 1e-6,
    p0 = P.F > 0 ? (3 * P.F) / (2 * Math.PI * ac * ac) : 0,
    t0 = 0.31 * p0,
    tc = P.tauc * 1e6;
  const Rp = t0 > tc ? P.ac * Math.sqrt(t0 / tc) : 0;
  return { p0, t0, tc, Rp };
}
function tauAt(r, G) {
  return r <= P.ac ? G.t0 : G.t0 * (P.ac / r) ** 2;
}
function rhoIso(r, G) {
  const t = tauAt(r, G);
  if (t <= G.tc) return 0;
  const gp = Math.min(0.01, (t - G.tc) / (P.theta * 1e6));
  return (gp / (B * P.xbar * 1e-3)) * 1e-4;
} // cm^-2
function arms(x, y, r) {
  const w = 0.08 * r + 20;
  if (r < 3 * w) return { f: 1, ch: -1 };
  const d = [Math.abs(y), Math.abs(x), Math.abs(x - y) / Math.SQRT2, Math.abs(x + y) / Math.SQRT2];
  let g = 0,
    best = 0,
    bi = 0;
  for (let i = 0; i < 4; i++) {
    const e = Math.exp((-d[i] * d[i]) / (2 * w * w));
    g += e;
    if (e > best) {
      best = e;
      bi = i;
    }
  }
  const k = Math.min(30, Math.max(1, (2 * Math.PI * r) / (8 * w * Math.sqrt(2 * Math.PI))));
  return { f: k * g, ch: bi < 2 ? 0 : 1 };
}
function rhoAt(x, y, G) {
  const r = Math.hypot(x, y);
  const ri = rhoIso(r, G);
  return 10 ** P.rbg + (ri > 0 ? ri * arms(x, y, r).f : 0);
}

// ---------- modelo: reactivo → velocidades (µm/s) ----------
function etch() {
  const s = P.sig,
    g = P.gam,
    Dg = (KT * s) / OM;
  const E0s = (MU * B * B) / (4 * Math.PI),
    E0e = E0s / (1 - NU);
  const scS = (((Math.PI * g * g) / (2 * E0s)) * OM) / KT,
    scE = (((Math.PI * g * g) / (2 * E0e)) * OM) / KT;
  const vl = P.kl * (1 - Math.exp(-s));
  const Bx = (Math.PI * AST * g * g * OM) / (KT * KT);
  const Js = 10 ** P.j0 * Math.exp(-Bx / s);
  const vs = AST * Math.cbrt((Math.PI * Js * (vl * 1e-6) ** 2) / 3) * 1e6;
  const vdp = (AST * vl * Dg) / g; // c = 1
  const vdS = s >= scS ? Math.max(vdp, vs) : vs,
    vdE = s >= scE ? Math.max(vdp, vs) : vs;
  return { vl, vs, vdS, vdE, scS, scE, vdp };
}
function optics() {
  const D = 18000 / P.obj,
    del = (0.61 * 0.55) / OPT[P.obj].NA;
  return { D, del, deff: Math.max(del, D / 700) };
}

// ---------- estado ----------
let dipTotal = 5,
  proto = null;
let seed = 12345,
  t = 0,
  log = [],
  hist = [],
  fieldX = 1100,
  fieldY = 0,
  pits = null,
  n = 0,
  playing = false,
  dipLeft = 0,
  Ds = 0;
function rng(a) {
  return function () {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let q = Math.imul(a ^ (a >>> 15), 1 | a);
    q = (q + Math.imul(q ^ (q >>> 7), 61 | q)) ^ q;
    return ((q ^ (q >>> 14)) >>> 0) / 4294967296;
  };
}

function generate() {
  read();
  const G = golpe(),
    O = optics(),
    R = rng(seed ^ Math.round(fieldX * 7 + fieldY * 13) ^ (P.obj * 101));
  const half = O.D / 2;
  let rmax = 0;
  for (let i = 0; i <= 40; i++)
    for (let j = 0; j <= 40; j++) {
      const x = fieldX - half + (O.D * i) / 40,
        y = fieldY - half + (O.D * j) / 40;
      rmax = Math.max(rmax, rhoAt(x, y, G));
    }
  rmax *= 1.3;
  const areaCm = O.D * O.D * 1e-8,
    lam = rmax * areaCm;
  $("warn").textContent = "";
  if (lam > CAP * 25) {
    pits = null;
    n = 0;
    $("warn").textContent =
      "Densidad demasiado alta para este campo: usa más aumento o aleja el campo del golpe.";
    return;
  }
  const cand = Math.max(0, Math.round(lam + Math.sqrt(lam) * gauss(R)));
  const X = new Float32Array(Math.min(cand, CAP)),
    Y = new Float32Array(X.length),
    C = new Uint8Array(X.length),
    T0 = new Float32Array(X.length);
  let k = 0;
  for (let c = 0; c < cand && k < CAP; c++) {
    const x = fieldX - half + O.D * R(),
      y = fieldY - half + O.D * R();
    const rho = rhoAt(x, y, G);
    if (R() * rmax < rho) {
      X[k] = x - fieldX;
      Y[k] = y - fieldY;
      const r = Math.hypot(x, y),
        ri = rhoIso(r, G),
        a = ri > 0 ? arms(x, y, r) : { ch: -1 };
      const plast = ri > 0 ? (ri * a.f) / rho : 0;
      C[k] = R() < plast && a.ch >= 0 ? a.ch : R() < 0.5 ? 0 : 1;
      T0[k] = R() * P.tind;
      k++;
    }
  }
  if (k >= CAP)
    $("warn").textContent =
      "Se alcanzó el máximo de " +
      CAP.toLocaleString("es-MX") +
      " dislocaciones: el campo muestra solo una parte.";
  n = k;
  pits = {
    X,
    Y,
    C,
    T0,
    W: new Float32Array(n),
    H: new Float32Array(n),
    vis: new Uint8Array(n),
    cl: new Int32Array(n),
  };
  replay();
}
function gauss(R) {
  return Math.sqrt(-2 * Math.log(R() + 1e-12)) * Math.cos(2 * Math.PI * R());
}
// aplica todo el historial de inmersiones a las figuras recién generadas
function replay() {
  if (!pits) return;
  pits.W.fill(0);
  pits.H.fill(0);
  let tt = 0;
  for (const s of log) {
    grow(tt, s);
    tt += s.dt;
  }
}
function grow(tStart, s) {
  const { T0, W, H, C } = pits,
    tEnd = tStart + s.dt;
  for (let i = 0; i < n; i++) {
    const g = Math.min(s.dt, tEnd - Math.max(tStart, T0[i]));
    if (g <= 0) continue;
    W[i] += s.vl * g;
    const vd = C[i] ? s.vdE : s.vdS;
    H[i] += Math.max(0, vd - s.vs) * g;
  }
}
function advance(dt) {
  const E = etch();
  const s = { dt, vl: E.vl, vs: E.vs, vdS: E.vdS, vdE: E.vdE };
  const last = log[log.length - 1];
  if (last && last.vl === s.vl && last.vs === s.vs && last.vdS === s.vdS && last.vdE === s.vdE) last.dt += dt;
  else log.push(s);
  if (pits) grow(t, { ...s });
  t += dt;
  Ds += E.vs * dt;
}

// ---------- conteo ----------
let stats = { nobs: 0, nreal: 0, nan: 0, merged: 0 };
function count() {
  const O = optics();
  if (!pits) {
    stats = { nobs: 0, nreal: 0, nan: 0, merged: 0 };
    return;
  }
  const { X, Y, W, H, vis, cl } = pits,
    R2 = (O.D / 2) ** 2,
    rough = Math.sqrt(AST * 1e6 * Ds),
    G = golpe();
  let nreal = 0,
    wmax = 0;
  for (let i = 0; i < n; i++) {
    const inside = X[i] * X[i] + Y[i] * Y[i] <= R2;
    if (inside) nreal++;
    const v = inside && 2 * W[i] >= O.deff && H[i] >= 3 * rough && H[i] >= 0.03 * W[i];
    vis[i] = v ? 1 : 0;
    cl[i] = i;
    if (v && W[i] > wmax) wmax = W[i];
  }
  const find = (i) => {
    while (cl[i] !== i) {
      cl[i] = cl[cl[i]];
      i = cl[i];
    }
    return i;
  };
  if (wmax > 0) {
    const cs = 2 * wmax,
      grid = new Map();
    for (let i = 0; i < n; i++) {
      if (!vis[i]) continue;
      const gx = Math.floor(X[i] / cs),
        gy = Math.floor(Y[i] / cs);
      for (let dx = -1; dx <= 1; dx++)
        for (let dy = -1; dy <= 1; dy++) {
          const L = grid.get(gx + dx + "," + (gy + dy));
          if (!L) continue;
          for (const j of L) {
            const s = W[i] + W[j];
            if (Math.abs(X[i] - X[j]) < s && Math.abs(Y[i] - Y[j]) < s) {
              const a = find(i),
                b = find(j);
              if (a !== b) cl[a] = b;
            }
          }
        }
      const key = gx + "," + gy;
      (grid.get(key) || grid.set(key, []).get(key)).push(i);
    }
  }
  const size = new Map();
  let nan = 0;
  for (let i = 0; i < n; i++) {
    if (!vis[i]) continue;
    const r = find(i);
    size.set(r, (size.get(r) || 0) + 1);
    nan += Math.exp(-16 * rhoAt(X[i] + fieldX, Y[i] + fieldY, G) * 1e-8 * W[i] * W[i]);
  }
  let merged = 0;
  for (const v of size.values()) if (v > 1) merged += v;
  stats = { nobs: size.size, nreal, nan, merged, size };
}

// ---------- dibujo del campo ----------
const fld = $("fld"),
  ctx = fld.getContext("2d");
let noise = null;
function makeNoise() {
  const c = document.createElement("canvas");
  c.width = c.height = 256;
  const g = c.getContext("2d"),
    im = g.createImageData(256, 256),
    r = rng(7);
  for (let i = 0; i < im.data.length; i += 4) {
    const v = r() * 255;
    im.data[i] = im.data[i + 1] = im.data[i + 2] = v;
    im.data[i + 3] = 255;
  }
  g.putImageData(im, 0, 0);
  return c;
}
function drawField() {
  const dpr = Math.min(2, devicePixelRatio || 1),
    S = fld.clientWidth;
  if (!S) return;
  if (fld.width !== Math.round(S * dpr)) {
    fld.width = fld.height = Math.round(S * dpr);
  }
  const O = optics(),
    E = etch(),
    sc = fld.width / O.D,
    c = fld.width / 2;
  ctx.save();
  ctx.clearRect(0, 0, fld.width, fld.height);
  ctx.beginPath();
  ctx.arc(c, c, c, 0, 7);
  ctx.clip();
  const bg = ctx.createRadialGradient(c, c, c * 0.1, c, c, c);
  bg.addColorStop(0, "#e9cfa2");
  bg.addColorStop(0.8, "#d3b07a");
  bg.addColorStop(1, "#8a6d45");
  ctx.fillStyle = bg;
  ctx.fillRect(0, 0, fld.width, fld.height);
  const rough = Math.sqrt(AST * 1e6 * Ds);
  if (rough > 0) {
    noise = noise || makeNoise();
    ctx.globalAlpha = Math.min(0.55, (rough / O.deff) * 0.8);
    ctx.globalCompositeOperation = "multiply";
    const pat = ctx.createPattern(noise, "repeat");
    ctx.fillStyle = pat;
    ctx.fillRect(0, 0, fld.width, fld.height);
    ctx.globalCompositeOperation = "source-over";
    ctx.globalAlpha = 1;
  }
  if (pits) {
    const { X, Y, W, H, vis } = pits;
    for (let i = 0; i < n; i++) {
      const w = W[i] * sc;
      if (w < 0.3) continue;
      const px = c + X[i] * sc,
        py = c - Y[i] * sc;
      if (px < -w || py < -w || px > fld.width + w || py > fld.height + w) continue;
      const slope = W[i] > 0 ? H[i] / W[i] : 0,
        k = Math.min(1, slope * 2.2) * (vis[i] ? 1 : 0.45);
      if (w < 2.2) {
        ctx.fillStyle = "rgba(60,38,15," + 0.55 * k + ")";
        ctx.fillRect(px - w, py - w, 2 * w, 2 * w);
        continue;
      }
      const tri = (x1, y1, x2, y2, col) => {
        ctx.beginPath();
        ctx.moveTo(px, py);
        ctx.lineTo(x1, y1);
        ctx.lineTo(x2, y2);
        ctx.closePath();
        ctx.fillStyle = col;
        ctx.fill();
      };
      const L = (a) => "rgba(255,248,230," + a + ")",
        D = (a) => "rgba(55,32,10," + a + ")";
      tri(px - w, py - w, px + w, py - w, L(0.55 * k));
      tri(px - w, py - w, px - w, py + w, L(0.25 * k));
      tri(px + w, py - w, px + w, py + w, D(0.55 * k));
      tri(px - w, py + w, px + w, py + w, D(0.75 * k));
    }
    if ($("tTruth").checked) {
      ctx.fillStyle = "rgba(20,90,220,.85)";
      const r = Math.max(1, fld.width / 500);
      for (let i = 0; i < n; i++) {
        ctx.fillRect(c + X[i] * sc - r, c - Y[i] * sc - r, 2 * r, 2 * r);
      }
    }
    if ($("tCount").checked && stats.size) {
      const box = new Map();
      for (let i = 0; i < n; i++) {
        if (!vis[i]) continue;
        let r = i;
        while (pits.cl[r] !== r) r = pits.cl[r];
        const b = box.get(r) || [1e9, 1e9, -1e9, -1e9];
        b[0] = Math.min(b[0], X[i] - W[i]);
        b[1] = Math.min(b[1], Y[i] - W[i]);
        b[2] = Math.max(b[2], X[i] + W[i]);
        b[3] = Math.max(b[3], Y[i] + W[i]);
        box.set(r, b);
      }
      ctx.lineWidth = Math.max(1, fld.width / 600);
      for (const [r, b] of box) {
        ctx.strokeStyle = stats.size.get(r) > 1 ? "#e8711a" : "#1f9d55";
        ctx.strokeRect(c + b[0] * sc - 2, c - b[3] * sc - 2, (b[2] - b[0]) * sc + 4, (b[3] - b[1]) * sc + 4);
      }
    }
  }
  // barra de escala
  const nice = [10, 20, 50, 100, 200, 500, 1000];
  let Lb = nice.find((v) => v >= O.D / 6) || 1000;
  const bx = c - (Lb * sc) / 2,
    by = fld.height * 0.9;
  ctx.fillStyle = "rgba(0,0,0,.6)";
  ctx.fillRect(bx - 10, by - 26 * dpr, Lb * sc + 20, 34 * dpr);
  ctx.fillStyle = "#fff";
  ctx.fillRect(bx, by, Lb * sc, 3 * dpr);
  ctx.font = 13 * dpr + "px IBM Plex Sans, sans-serif";
  ctx.textAlign = "center";
  ctx.fillText(Lb + " µm", c, by - 8 * dpr);
  ctx.restore();
}

// ---------- mapa del cristal ----------
const mini = $("mini"),
  mx = mini.getContext("2d");
const SPAN = 10000;
function drawMini() {
  const dpr = Math.min(2, devicePixelRatio || 1),
    S = mini.clientWidth;
  if (!S) return;
  if (mini.width !== Math.round(S * dpr)) mini.width = mini.height = Math.round(S * dpr);
  const W = mini.width,
    G = golpe(),
    N = 90,
    cell = W / N,
    lmin = P.rbg,
    lmax = Math.max(lmin + 0.5, Math.log10(rhoAt(P.ac * 1.2, 0, G)));
  for (let i = 0; i < N; i++)
    for (let j = 0; j < N; j++) {
      const x = ((i + 0.5) / N) * SPAN - SPAN / 2,
        y = SPAN / 2 - ((j + 0.5) / N) * SPAN;
      const v = (Math.log10(rhoAt(x, y, G)) - lmin) / (lmax - lmin);
      const a = Math.max(0, Math.min(1, v));
      mx.fillStyle = "rgba(29,95,209," + (0.06 + 0.9 * a) + ")";
      mx.clearRect(i * cell, j * cell, cell + 1, cell + 1);
      mx.fillRect(i * cell, j * cell, cell + 1, cell + 1);
    }
  const O = optics(),
    toPx = (u) => ((u + SPAN / 2) / SPAN) * W;
  mx.strokeStyle = "#e8711a";
  mx.lineWidth = 2 * dpr;
  mx.beginPath();
  mx.arc(toPx(fieldX), toPx(-fieldY), (O.D / 2 / SPAN) * W, 0, 7);
  mx.stroke();
  mx.fillStyle = "#e8711a";
  mx.beginPath();
  mx.arc(toPx(fieldX), toPx(-fieldY), 2 * dpr, 0, 7);
  mx.fill();
  $("miniTxt").textContent =
    "Golpe en el centro (zona plástica R_p = " +
    fmt(G.Rp / 1000, 2) +
    " mm). Campo a " +
    fmt(Math.hypot(fieldX, fieldY) / 1000, 2) +
    " mm del golpe; diámetro " +
    fmt(O.D / 1000, 2) +
    " mm.";
}
mini.addEventListener("click", (e) => {
  if (proto && proto.active) return;
  const r = mini.getBoundingClientRect();
  fieldX = ((e.clientX - r.left) / r.width - 0.5) * SPAN;
  fieldY = (0.5 - (e.clientY - r.top) / r.height) * SPAN;
  hist = [];
  generate();
  refresh(true);
});

// ---------- gráfica ----------
const ch = $("chart");
function drawChart() {
  const Wd = ch.clientWidth,
    Ht = ch.clientHeight;
  if (!Wd) return;
  const l = 44,
    r = 10,
    tp = 10,
    bt = 38;
  const tm = Math.max(10, t, ...hist.map((h) => h.t)),
    ym = Math.max(10, ...hist.map((h) => Math.max(h.nreal, h.nobs + Math.sqrt(h.nobs)))) * 1.08;
  const X = (v) => l + (v / tm) * (Wd - l - r),
    Y = (v) => Ht - bt - (v / ym) * (Ht - tp - bt);
  const ticks = (k) => {
    const st = Math.pow(10, Math.floor(Math.log10(k / 4)));
    const m = [1, 2, 5, 10].find((q) => k / (q * st) <= 5) * st;
    const a = [];
    for (let v = 0; v <= k; v += m) a.push(v);
    return a;
  };
  let s = "";
  for (const v of ticks(ym))
    s += `<line x1="${l}" x2="${Wd - r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)"/><text x="${l - 6}" y="${Y(v) + 4}" text-anchor="end" font-size="11" fill="var(--mute)">${v.toLocaleString("es-MX")}</text>`;
  for (const v of ticks(tm))
    s += `<text x="${X(v)}" y="${Ht - bt + 16}" text-anchor="middle" font-size="11" fill="var(--mute)">${v}</text>`;
  s += `<text x="${(l + Wd - r) / 2}" y="${Ht - 2}" text-anchor="middle" font-size="11" fill="var(--mute)">tiempo de ataque acumulado (s)</text>`;
  const path = (f) =>
    hist.map((h, i) => (i ? "L" : "M") + X(h.t).toFixed(1) + " " + Y(f(h)).toFixed(1)).join("");
  if (hist.length) {
    s += `<path d="${path((h) => h.nreal)}" fill="none" stroke="var(--mute)" stroke-dasharray="4 4" stroke-width="1.5"/>`;
    s += `<path d="${path((h) => h.nan)}" fill="none" stroke="var(--acc)" stroke-width="1" opacity=".6"/>`;
    s += `<path d="${path((h) => h.nobs)}" fill="none" stroke="var(--acc)" stroke-width="2"/>`;
    for (const h of hist.filter((h) => h.mark)) {
      const e = Math.sqrt(h.nobs);
      s += `<line x1="${X(h.t)}" x2="${X(h.t)}" y1="${Y(h.nobs - e)}" y2="${Y(h.nobs + e)}" stroke="var(--acc)"/><circle cx="${X(h.t)}" cy="${Y(h.nobs)}" r="3.5" fill="var(--acc)"><title>${h.t} s: N = ${h.nobs} ± ${e.toFixed(1)}</title></circle>`;
    }
  } else
    s += `<text x="${(l + Wd) / 2}" y="${Ht / 2}" text-anchor="middle" font-size="13" fill="var(--mute)">Sumerge el cristal para empezar</text>`;
  ch.innerHTML = s;
}

// ---------- paneles ----------
function panels() {
  const G = golpe(),
    E = etch(),
    O = optics();
  const rho = rhoAt(fieldX, fieldY, G);
  $("vp0").textContent = fmt(G.p0 / 1e6, 0) + " MPa";
  $("vt0").textContent = fmt(G.t0 / 1e6, 0) + " MPa";
  $("vRp").textContent = fmt(G.Rp / 1000, 2) + " mm";
  $("vrho").textContent = sci(rho) + " cm⁻²";
  $("vsep").textContent = fmt(1e4 / Math.sqrt(rho), 1) + " µm";
  $("vscS").textContent = fmt(E.scS, 3);
  $("vscE").textContent = fmt(E.scE, 3);
  $("vreveal").textContent =
    P.sig < E.scE
      ? "σ está por debajo de ambos umbrales: no se forman figuras puntiagudas."
      : P.sig < E.scS
        ? "Solo se revelan las dislocaciones de borde; las de tornillo no forman figuras."
        : "Se revelan las dislocaciones de borde y de tornillo.";
  $("vvl").textContent = fmt(E.vl, 3) + " µm/s";
  $("vvs").textContent = fmt(E.vs, 4) + " µm/s";
  $("vvd").textContent = fmt(E.vdp, 3) + " µm/s";
  $("vta").textContent = E.vl > 0 ? fmt(Math.max(0, (Math.max(E.vdS, E.vdE) - E.vs) / E.vl), 3) : "—";
  $("vD").textContent = fmt(O.D / 1000, 2) + " mm de diámetro";
  $("vdel").textContent = fmt(O.deff, 2) + " µm";
  $("vts").textContent = E.vl > 0 ? fmt(1 / (4 * E.vl * Math.sqrt(rho * 1e-8)), 1) + " s" : "—";
  const A = Math.PI * (O.D / 2) ** 2 * 1e-8;
  $("kN").textContent = stats.nobs.toLocaleString("es-MX") + " ± " + fmt(Math.sqrt(stats.nobs), 0);
  $("kR").textContent = stats.nreal.toLocaleString("es-MX");
  $("kE").textContent = stats.nreal ? fmt((100 * stats.nobs) / stats.nreal, 0) + " %" : "—";
  $("kRho").textContent = sci(stats.nobs / A);
  $("clock").textContent = "t = " + fmt(t, 1) + " s";
}

function refresh(mark) {
  count();
  if (t > 0 || hist.length) {
    const h = { t: +t.toFixed(2), nobs: stats.nobs, nreal: stats.nreal, nan: stats.nan, mark: !!mark };
    if (hist.length && hist[hist.length - 1].t === h.t) hist[hist.length - 1] = h;
    else hist.push(h);
  }
  drawField();
  drawChart();
  drawMini();
  panels();
}

// ---------- animación ----------
let lastF = 0;
function loop(ts) {
  const dtReal = Math.min(0.1, (ts - (lastF || ts)) / 1000);
  lastF = ts;
  if (dipLeft > 0) {
    const d = Math.min(dipLeft, (dtReal * dipTotal) / 1.2);
    advance(d);
    dipLeft -= d;
    if (dipLeft <= 1e-9) {
      dipLeft = 0;
      t = Math.round(t * 1e6) / 1e6;
      refresh(true);
      if (proto && proto.active) protoRecord();
    } else {
      count();
      drawField();
      panels();
    }
  } else if (playing) {
    advance(dtReal * 2);
    count();
    const lastT = hist.length ? hist[hist.length - 1].t : -1;
    if (t - lastT >= 0.5) refresh(false);
    else {
      drawField();
      panels();
    }
  }
  requestAnimationFrame(loop);
}
requestAnimationFrame(loop);

const busy = () => proto && proto.active;
$("dip").onclick = () => {
  if (!dipLeft && !playing && !busy()) {
    dipTotal = P.dt;
    dipLeft = P.dt;
  }
};
$("play").onclick = () => {
  if (busy()) return;
  playing = !playing;
  $("play").textContent = playing ? "Pausar" : "Ataque continuo";
  if (!playing) refresh(true);
};
$("reset").onclick = () => {
  if (busy()) return;
  playing = false;
  dipLeft = 0;
  $("play").textContent = "Ataque continuo";
  t = 0;
  Ds = 0;
  log = [];
  hist = [];
  replay();
  refresh(false);
};
$("newc").onclick = () => {
  if (busy()) return;
  seed = Math.floor(Math.random() * 1e9);
  $("reset").onclick();
  generate();
  refresh(false);
};
const crystalKeys = ["F", "ac", "tauc", "theta", "xbar", "rbg", "tind"];
let deb = 0;
for (const k of ids)
  $(k).addEventListener("input", () => {
    read();
    if (crystalKeys.includes(k)) {
      clearTimeout(deb);
      deb = setTimeout(() => {
        hist = [];
        generate();
        refresh(false);
      }, 150);
      panels();
    } else refresh(false);
  });
$("obj").addEventListener("change", () => {
  read();
  hist = [];
  generate();
  refresh(false);
});
$("tTruth").addEventListener("change", drawField);
$("tCount").addEventListener("change", drawField);
// ---------- protocolo del reporte ----------
const defaults = {
  F: 5,
  ac: 50,
  tauc: 1,
  theta: 50,
  xbar: 2,
  rbg: 4,
  sig: 1,
  gam: 0.05,
  kl: 0.5,
  j0: 20.7,
  tind: 2,
  dt: 5,
};
function freshCrystal() {
  seed = Math.floor(Math.random() * 1e9);
  t = 0;
  Ds = 0;
  log = [];
  hist = [];
  generate();
  refresh(false);
}
function startProto() {
  if (busy()) return;
  playing = false;
  dipLeft = 0;
  $("play").textContent = "Ataque continuo";
  for (const k in defaults) $(k).value = defaults[k];
  $("obj").value = "4";
  read();
  fieldX = parseFloat($("pZone").value);
  fieldY = 0;
  freshCrystal();
  const q = [];
  for (let i = 0; i < 6; i++) q.push({ a: "dip", dt: 5 });
  q.push({ a: "new" });
  if ($("pOpt").value === "B") q.push({ a: "dip", dt: 35 }, { a: "dip", dt: 5 }, { a: "dip", dt: 5 });
  else q.push({ a: "dip", dt: 5 }, { a: "dip", dt: 5 }, { a: "dip", dt: 5 });
  proto = { active: true, queue: q, rows: [], sample: 1, offset: 0, opt: $("pOpt").value };
  $("pRun").disabled = true;
  $("protoBtn").disabled = true;
  renderProto();
  protoNext();
}
function protoNext() {
  if (!proto.queue.length) {
    proto.active = false;
    $("pRun").disabled = false;
    $("protoBtn").disabled = false;
    $("pStatus").textContent =
      "Protocolo terminado: 9 fotos en 2 muestras. Ejecútalo otra vez para ver otro cristal con los mismos parámetros.";
    return;
  }
  const s = proto.queue.shift();
  if (s.a === "new") {
    proto.sample = 2;
    proto.offset = proto.opt === "B" ? 0 : 30;
    $("pStatus").textContent = "Cambio a una muestra nueva sin atacar (nuevo cristal, mismo golpe).";
    freshCrystal();
    setTimeout(protoNext, 900);
    return;
  }
  dipTotal = s.dt;
  dipLeft = s.dt;
  $("pStatus").textContent =
    "Muestra " + proto.sample + ": inmersión de " + s.dt + " s, enjuague en piridina y foto…";
}
function protoRecord() {
  const O = optics(),
    A = Math.PI * (O.D / 2) ** 2 * 1e-8;
  proto.rows.push({
    label: proto.offset + Math.round(t),
    tm: Math.round(t),
    sample: proto.sample,
    nobs: stats.nobs,
    nreal: stats.nreal,
    rho: stats.nobs / A,
    rep: (stats.nobs * 1600) / 0.475,
  });
  renderProto();
  setTimeout(protoNext, 600);
}
function renderProto() {
  const rows = proto ? proto.rows : [];
  $("pTab").tBodies[0].innerHTML =
    rows
      .map(
        (r) =>
          `<tr class="${r.sample === 2 ? "s2" : ""}"><td class="num">${r.label} s</td><td>${r.sample === 1 ? "original" : "nueva"}</td><td class="num">${r.tm} s</td><td class="num">${r.nobs.toLocaleString("es-MX")} ± ${Math.sqrt(r.nobs).toFixed(0)}</td><td class="num">${r.nreal.toLocaleString("es-MX")}</td><td class="num">${r.nreal ? Math.round((100 * r.nobs) / r.nreal) + " %" : "—"}</td><td class="num">${sci(r.rho)}</td><td class="num">${sci(r.rep)}</td></tr>`,
      )
      .join("") ||
    '<tr><td colspan="8" style="text-align:left;color:var(--mute)">Pulsa «Ejecutar protocolo» para llenar la tabla.</td></tr>';
  drawPChart();
}
const pc = $("pChart");
function drawPChart() {
  const rows = proto ? proto.rows : [];
  const Wd = pc.clientWidth,
    Ht = pc.clientHeight;
  if (!Wd) return;
  const l = 48,
    r = 12,
    tp = 14,
    bt = 38;
  const ym = Math.max(10, ...rows.map((o) => Math.max(o.nreal, o.nobs + Math.sqrt(o.nobs)))) * 1.1;
  const X = (v) => l + (v / 50) * (Wd - l - r),
    Y = (v) => Ht - bt - (v / ym) * (Ht - tp - bt);
  const st = Math.pow(10, Math.floor(Math.log10(ym / 4)));
  const m = [1, 2, 5, 10].find((q) => ym / (q * st) <= 5) * st;
  let s = "";
  for (let v = 0; v <= ym; v += m)
    s += `<line x1="${l}" x2="${Wd - r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)"/><text x="${l - 6}" y="${Y(v) + 4}" text-anchor="end" font-size="11" fill="var(--mute)">${v.toLocaleString("es-MX")}</text>`;
  for (let v = 5; v <= 45; v += 5)
    s += `<text x="${X(v)}" y="${Ht - bt + 16}" text-anchor="middle" font-size="11" fill="var(--mute)">${v}</text>`;
  s += `<text x="${(l + Wd - r) / 2}" y="${Ht - 3}" text-anchor="middle" font-size="11" fill="var(--mute)">foto (tiempo de ataque etiquetado, s)</text>`;
  s += `<line x1="${X(32.5)}" x2="${X(32.5)}" y1="${tp}" y2="${Ht - bt}" stroke="var(--mute)" stroke-dasharray="4 4"/><text x="${X(32.5) + 5}" y="${tp + 10}" font-size="11" fill="var(--mute)">cambio de muestra</text>`;
  for (const smp of [1, 2]) {
    const R = rows.filter((o) => o.sample === smp);
    if (!R.length) continue;
    const col = smp === 1 ? "var(--acc)" : "var(--mute)";
    s += `<path d="${R.map((o, i) => (i ? "L" : "M") + X(o.label) + " " + Y(o.nreal)).join("")}" fill="none" stroke="${col}" stroke-dasharray="3 3" opacity=".7"/>`;
    s += `<path d="${R.map((o, i) => (i ? "L" : "M") + X(o.label) + " " + Y(o.nobs)).join("")}" fill="none" stroke="${col}" stroke-width="2"/>`;
    for (const o of R) {
      const e = Math.sqrt(o.nobs);
      s += `<line x1="${X(o.label)}" x2="${X(o.label)}" y1="${Y(o.nobs - e)}" y2="${Y(o.nobs + e)}" stroke="${col}"/><circle cx="${X(o.label)}" cy="${Y(o.nobs)}" r="4" fill="${col}"><title>${o.label} s (muestra ${smp === 1 ? "original" : "nueva"}): N = ${o.nobs} ± ${e.toFixed(0)}; reales ${o.nreal}</title></circle>`;
    }
  }
  if (!rows.length)
    s += `<text x="${(l + Wd) / 2}" y="${Ht / 2}" text-anchor="middle" font-size="13" fill="var(--mute)">Sin mediciones todavía</text>`;
  pc.innerHTML = s;
}
$("pRun").onclick = startProto;
$("protoBtn").onclick = () => {
  document.getElementById("protoSec").scrollIntoView({ behavior: "smooth", block: "start" });
  startProto();
};
renderProto();
const ro = new ResizeObserver(() => {
  drawField();
  drawChart();
  drawMini();
  drawPChart();
});
ro.observe(fld);
ro.observe(ch);
ro.observe(mini);
ro.observe(pc);
generate();
refresh(false);
