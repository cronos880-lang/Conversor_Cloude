// Superficies B-spline (formas libres): una zona de la malla con topología de disco se
// parametriza sobre el cuadrado unidad (bordes a los lados, interior armónico) y se ajusta
// por mínimos cuadrados con suavizado una superficie B-spline cúbica dentro de la tolerancia.

const DEG = 3;
const EXTEND = Number(globalThis.process?.env?.BSEXTEND ?? 0.06);
const CORR = Number(globalThis.process?.env?.BSCORR ?? 4);
const PIN = !!globalThis.process?.env?.BSPIN;

/** Nudos uniformes sujetos (clamped) para `spans` tramos: { knots (únicos), mults, full }. */
function clampedKnots(spans) {
  const knots = [], mults = [], full = [];
  for (let i = 0; i <= spans; i++) { knots.push(i / spans); mults.push(i === 0 || i === spans ? DEG + 1 : 1); }
  knots.forEach((k, i) => { for (let m = 0; m < mults[i]; m++) full.push(k); });
  return { knots, mults, full };
}

/** Tramo y funciones base (y derivadas primeras) de grado 3 en t. */
function basis(full, n, t, out, dout) {
  // n = número de puntos de control; el dominio es [full[DEG], full[n]].
  if (t <= full[DEG]) t = full[DEG];
  if (t >= full[n]) t = full[n] - 1e-12;
  let span = DEG; while (span < n - 1 && t >= full[span + 1]) span++;
  // Cox-de Boor con derivadas (NURBS Book A2.3 simplificado a primer orden).
  const left = [0, 0, 0, 0], right = [0, 0, 0, 0], ndu = [[1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
  for (let j = 1; j <= DEG; j++) {
    left[j] = t - full[span + 1 - j]; right[j] = full[span + j] - t; let saved = 0;
    for (let r = 0; r < j; r++) {
      ndu[j][r] = right[r + 1] + left[j - r];
      const tmp = ndu[r][j - 1] / ndu[j][r];
      ndu[r][j] = saved + right[r + 1] * tmp; saved = left[j - r] * tmp;
    }
    ndu[j][j] = saved;
  }
  for (let j = 0; j <= DEG; j++) out[j] = ndu[j][DEG];
  if (dout) for (let r = 0; r <= DEG; r++) {
    let d = 0;
    if (r >= 1) d += ndu[r - 1][DEG - 1] / ndu[DEG][r - 1];
    if (r <= DEG - 1) d -= ndu[r][DEG - 1] / ndu[DEG][r];
    dout[r] = DEG * d;
  }
  return span - DEG; // índice del primer punto de control afectado
}

const bu = [0, 0, 0, 0], bv = [0, 0, 0, 0], dbu = [0, 0, 0, 0], dbv = [0, 0, 0, 0];
/** Punto y derivadas parciales de la superficie en (u, v). */
export function evalSurface(S, u, v) {
  const iu = basis(S.fu, S.nu, u, bu, dbu), iv = basis(S.fv, S.nv, v, bv, dbv), C = S.ctrl;
  const p = [0, 0, 0], su = [0, 0, 0], sv = [0, 0, 0];
  for (let a = 0; a <= DEG; a++) for (let b = 0; b <= DEG; b++) {
    const k = ((iu + a) * S.nv + iv + b) * 3, w = bu[a] * bv[b], wu = dbu[a] * bv[b], wv = bu[a] * dbv[b];
    for (let i = 0; i < 3; i++) { p[i] += w * C[k + i]; su[i] += wu * C[k + i]; sv[i] += wv * C[k + i]; }
  }
  return { p, su, sv };
}

const crossN = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

/** Punto más cercano de la superficie a x: { u, v, p, n, d } (d con signo según la normal Su×Sv). */
export function closest(S, x) {
  // Arranque desde las tres muestras más cercanas de la rejilla (evita mínimos locales y
  // bloqueos en el borde del dominio); se queda la mejor.
  const G = S.grid, m = S.gridN, cand = [[Infinity, 0], [Infinity, 0], [Infinity, 0]];
  for (let i = 0; i < G.length; i += 3) {
    const d = (G[i] - x[0]) ** 2 + (G[i + 1] - x[1]) ** 2 + (G[i + 2] - x[2]) ** 2;
    if (d < cand[2][0]) { cand[2] = [d, i / 3]; cand.sort((a, b) => a[0] - b[0]); }
  }
  let best = null;
  for (const [, bi] of cand) {
    const c = closestFrom(S, x, Math.floor(bi / (m + 1)) / m, (bi % (m + 1)) / m, 0, 30);
    if (!best || c.dd < best.dd) best = c;
    if (best.dd < 1e-9) break;
  }
  const e = evalSurface(S, best.u, best.v);
  let n = crossN(e.su, e.sv); const l = Math.hypot(n[0], n[1], n[2]) || 1; n = [n[0] / l, n[1] / l, n[2] / l];
  const r = [x[0] - e.p[0], x[1] - e.p[1], x[2] - e.p[2]], dd = Math.hypot(r[0], r[1], r[2]);
  const s = r[0] * n[0] + r[1] * n[1] + r[2] * n[2];
  return { u: best.u, v: best.v, p: e.p, n, d: s >= 0 ? dd : -dd };
}

/** Rejilla de muestras para arrancar la búsqueda del punto más cercano. */
function makeGrid(S, m = 32) {
  const G = new Float64Array((m + 1) * (m + 1) * 3); let k = 0;
  for (let i = 0; i <= m; i++) for (let j = 0; j <= m; j++) { const p = evalSurface(S, i / m, j / m).p; G[k++] = p[0]; G[k++] = p[1]; G[k++] = p[2]; }
  S.grid = G; S.gridN = m;
}

// ------------------------------------------------------------------ parametrización

/**
 * Parametrización de una zona (triángulos `tris`) con topología de disco sobre [0,1]²:
 * el borde se reparte en cuatro lados entre las cuatro esquinas más marcadas y el interior
 * se coloca por un mapa armónico con pesos positivos (sin pliegues: borde convexo).
 * Devuelve { verts (índices de malla), uv (Float64Array), aspect } o null.
 */
export function parametrize(mesh, tris, corners = null) {
  const { V, T, adj } = mesh, inSet = new Set(tris);
  const local = new Map(), verts = [];
  for (const t of tris) for (let k = 0; k < 3; k++) { const v = T[t * 3 + k]; if (!local.has(v)) { local.set(v, verts.length); verts.push(v); } }
  // Bucles de borde.
  const nextOf = new Map(); let nb = 0;
  for (const t of tris) for (let k = 0; k < 3; k++) {
    const h = t * 3 + k; if (inSet.has((adj[h] / 3) | 0)) continue;
    const a = T[h], b = T[t * 3 + (k + 1) % 3]; if (nextOf.has(a)) return null; nextOf.set(a, b); nb++;
  }
  if (nb < 4) return null;
  const start = nextOf.keys().next().value, loop = [start];
  for (let v = nextOf.get(start); v !== start; v = nextOf.get(v)) { if (v === undefined || loop.length > nb) return null; loop.push(v); }
  if (loop.length !== nb) return null; // más de un bucle: no es un disco
  // Euler: V - E + F = 1.
  const E = (3 * tris.length + nb) / 2; if (verts.length - E + tris.length !== 1) return null;
  const P = v => [V[v * 3], V[v * 3 + 1], V[v * 3 + 2]], d3 = (p, q) => Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]);
  const n = loop.length, s = new Float64Array(n + 1);
  for (let i = 0; i < n; i++) s[i + 1] = s[i] + d3(P(loop[i]), P(loop[(i + 1) % n]));
  const L = s[n]; if (!(L > 0)) return null;
  // Esquinas: las indicadas (cambios de cara vecina) o los mayores giros del borde.
  let cs = corners ? loop.map((v, i) => (corners.has(v) ? i : -1)).filter(i => i >= 0) : [];
  const turn = i => {
    // Giro medido con una ventana del 3 % del perímetro para no seguir el ruido de la malla.
    const w = 0.03 * L, at = k => P(loop[((k % n) + n) % n]);
    let a = i; while (s[i] - s[((a - 1) % n + n) % n] + (a - 1 < 0 ? L : 0) < w && i - a < n / 4) a--;
    let b = i; while ((s[(b + 1) % n] + (b + 1 >= n ? L : 0)) - s[i] < w && b - i < n / 4) b++;
    const p = at(i), q0 = at(a - 1), q1 = at(b + 1), t0 = [p[0] - q0[0], p[1] - q0[1], p[2] - q0[2]], t1 = [q1[0] - p[0], q1[1] - p[1], q1[2] - p[2]];
    const c = (t0[0] * t1[0] + t0[1] * t1[1] + t0[2] * t1[2]) / ((Math.hypot(...t0) * Math.hypot(...t1)) || 1);
    return Math.acos(Math.max(-1, Math.min(1, c)));
  };
  const sep = (i, j) => { const d = Math.abs(s[i] - s[j]); return Math.min(d, L - d); };
  const pick = cand => {
    const scored = cand.map(i => ({ i, a: turn(i) })).sort((x, y) => y.a - x.a), out = [];
    for (const c of scored) { if (out.length === 4) break; if (out.every(o => sep(o, c.i) > 0.08 * L)) out.push(c.i); }
    return out;
  };
  cs = cs.length >= 4 ? pick(cs) : cs;
  if (cs.length < 4) { const more = pick(loop.map((_, i) => i).filter(i => cs.every(c => sep(c, i) > 0.08 * L))); for (const c of more) { if (cs.length === 4) break; if (cs.every(o => sep(o, c) > 0.08 * L)) cs.push(c); } }
  if (cs.length < 4) { cs = [0, 1, 2, 3].map(k => { let i = 0; while (i < n - 1 && s[i] < k * L / 4) i++; return i; }); }
  cs.sort((a, b) => a - b);
  // Lados: longitud de cada tramo entre esquinas; rectángulo de proporción media.
  const len = k => { const a = cs[k], b = cs[(k + 1) % 4]; return b > a ? s[b] - s[a] : L - s[a] + s[b]; };
  const W = (len(0) + len(2)) / 2, H = (len(1) + len(3)) / 2;
  const uv = new Float64Array(verts.length * 2).fill(NaN), fixed = new Uint8Array(verts.length);
  for (let k = 0; k < 4; k++) {
    const a = cs[k], lk = len(k);
    for (let m = 0; ; m++) {
      const i = (a + m) % n; if (m > 0 && i === cs[(k + 1) % 4]) break;
      const f = lk > 0 ? ((s[i] - s[a] + L) % L) / lk : 0, li = local.get(loop[i]);
      const [x, y] = k === 0 ? [f, 0] : k === 1 ? [1, f] : k === 2 ? [1 - f, 1] : [0, 1 - f];
      uv[li * 2] = x; uv[li * 2 + 1] = y; fixed[li] = 1;
    }
  }
  // Interior: mapa armónico con pesos cotangentes acotados a positivos (gradiente conjugado).
  const nbr = verts.map(() => new Map());
  const addW = (i, j, w) => { nbr[i].set(j, (nbr[i].get(j) || 0) + w); nbr[j].set(i, (nbr[j].get(i) || 0) + w); };
  for (const t of tris) {
    const id = [0, 1, 2].map(k => local.get(T[t * 3 + k])), p = id.map(i => P(verts[i]));
    for (let k = 0; k < 3; k++) {
      const o = p[k], a = p[(k + 1) % 3], b = p[(k + 2) % 3];
      const u1 = [a[0] - o[0], a[1] - o[1], a[2] - o[2]], u2 = [b[0] - o[0], b[1] - o[1], b[2] - o[2]];
      const c = u1[0] * u2[0] + u1[1] * u2[1] + u1[2] * u2[2], sn = Math.hypot(...crossN(u1, u2)) || 1e-12;
      addW(id[(k + 1) % 3], id[(k + 2) % 3], Math.max(c / sn, 0) / 2 + 0.05);
    }
  }
  const free = []; for (let i = 0; i < verts.length; i++) if (!fixed[i]) free.push(i);
  const fi = new Int32Array(verts.length).fill(-1); free.forEach((i, k) => { fi[i] = k; });
  const m = free.length, diag = new Float64Array(m);
  free.forEach((i, k) => { let sw = 0; for (const w of nbr[i].values()) sw += w; diag[k] = sw; });
  for (const c of [0, 1]) {
    // A x = b con A = D - W (solo libres), b = suma de pesos por posiciones fijas.
    const b = new Float64Array(m), x = new Float64Array(m);
    free.forEach((i, k) => { let r = 0; for (const [j, w] of nbr[i]) if (fixed[j]) r += w * uv[j * 2 + c]; b[k] = r; x[k] = 0.5; });
    const Ax = (vv, out) => { free.forEach((i, k) => { let r = diag[k] * vv[k]; for (const [j, w] of nbr[i]) if (!fixed[j]) r -= w * vv[fi[j]]; out[k] = r; }); };
    const r = new Float64Array(m), z = new Float64Array(m), p = new Float64Array(m), q = new Float64Array(m);
    Ax(x, q); for (let k = 0; k < m; k++) { r[k] = b[k] - q[k]; z[k] = r[k] / diag[k]; p[k] = z[k]; }
    let rz = 0; for (let k = 0; k < m; k++) rz += r[k] * z[k];
    const bn = Math.sqrt(b.reduce((t, y) => t + y * y, 0)) || 1;
    for (let it = 0; it < 4000 && m; it++) {
      Ax(p, q); let pq = 0; for (let k = 0; k < m; k++) pq += p[k] * q[k];
      const al = rz / pq; let rn = 0;
      for (let k = 0; k < m; k++) { x[k] += al * p[k]; r[k] -= al * q[k]; rn += r[k] * r[k]; }
      if (Math.sqrt(rn) < 1e-11 * bn) break;
      let rz2 = 0; for (let k = 0; k < m; k++) { z[k] = r[k] / diag[k]; rz2 += r[k] * z[k]; }
      const be = rz2 / rz; rz = rz2; for (let k = 0; k < m; k++) p[k] = z[k] + be * p[k];
    }
    free.forEach((i, k) => { uv[i * 2 + c] = Math.min(1, Math.max(0, x[k])); });
  }
  return { verts, uv, fixed, aspect: W / Math.max(H, 1e-9), loop, corners: cs.map(i => loop[i]) };
}

// ------------------------------------------------------------------------- ajuste

/** Cholesky in situ de una matriz densa simétrica definida positiva (n×n, fila mayor). */
function cholesky(A, n) {
  for (let j = 0; j < n; j++) {
    let s = A[j * n + j];
    for (let k = 0; k < j; k++) s -= A[j * n + k] ** 2;
    if (!(s > 0)) return false;
    const d = Math.sqrt(s); A[j * n + j] = d;
    for (let i = j + 1; i < n; i++) {
      let t = A[i * n + j]; for (let k = 0; k < j; k++) t -= A[i * n + k] * A[j * n + k];
      A[i * n + j] = t / d;
    }
  }
  return true;
}
function cholSolve(L, n, b) {
  const y = new Float64Array(n);
  for (let i = 0; i < n; i++) { let t = b[i]; for (let k = 0; k < i; k++) t -= L[i * n + k] * y[k]; y[i] = t / L[i * n + i]; }
  for (let i = n - 1; i >= 0; i--) { let t = y[i]; for (let k = i + 1; k < n; k++) t -= L[k * n + i] * y[k]; y[i] = t / L[i * n + i]; }
  return y;
}

/** Ajuste por mínimos cuadrados con suavizado de una B-spline con su × sv tramos. */
function lsq(pts, uv, su, sv, lambda, wt = null) {
  const ku = clampedKnots(su), kv = clampedKnots(sv), nu = su + DEG, nv = sv + DEG, N = nu * nv;
  const A = new Float64Array(N * N), B = [new Float64Array(N), new Float64Array(N), new Float64Array(N)];
  const S0 = { fu: ku.full, fv: kv.full, nu, nv };
  const idx = new Int32Array(16), w = new Float64Array(16);
  for (let k = 0; k < pts.length; k++) {
    const iu = basis(S0.fu, nu, uv[k * 2], bu, null), iv = basis(S0.fv, nv, uv[k * 2 + 1], bv, null);
    let c = 0; for (let a = 0; a <= DEG; a++) for (let b = 0; b <= DEG; b++) { idx[c] = (iu + a) * nv + iv + b; w[c] = bu[a] * bv[b]; c++; }
    const g = wt ? wt[k] : 1;
    for (let i = 0; i < 16; i++) {
      const r = idx[i] * N; for (let j = 0; j < 16; j++) A[r + idx[j]] += g * w[i] * w[j];
      for (let d = 0; d < 3; d++) B[d][idx[i]] += g * w[i] * pts[k][d];
    }
  }
  // Suavizado: segundas diferencias de la red de control en u, en v y cruzadas, escaladas al
  // tamaño de la red para que el peso no dependa del número de tramos.
  // Donde la red de control apenas tiene datos, suavizado mucho más fuerte: la superficie se
  // prolonga sin ondular ni plegarse fuera de la zona.
  let mean = 0; for (let i = 0; i < N; i++) mean += A[i * N + i] / N;
  const weak = new Float64Array(N); for (let i = 0; i < N; i++) weak[i] = A[i * N + i] < 0.2 * mean ? 100 : 1;
  const add = (terms, f) => {
    let g = 1; for (const [i] of terms) g = Math.max(g, weak[i]); f *= g;
    for (const [i, a] of terms) for (const [j, b] of terms) A[i * N + j] += f * a * b;
  };
  const f = lambda * pts.length / N;
  for (let i = 0; i < nu; i++) for (let j = 0; j < nv; j++) {
    const id = (a, b) => a * nv + b;
    if (i + 2 < nu) add([[id(i, j), 1], [id(i + 1, j), -2], [id(i + 2, j), 1]], f);
    if (j + 2 < nv) add([[id(i, j), 1], [id(i, j + 1), -2], [id(i, j + 2), 1]], f);
    if (i + 1 < nu && j + 1 < nv) add([[id(i, j), 1], [id(i + 1, j), -1], [id(i, j + 1), -1], [id(i + 1, j + 1), 1]], 2 * f);
  }
  for (let i = 0; i < N; i++) A[i * N + i] += 1e-9;
  if (!cholesky(A, N)) return null;
  const X = B.map(b => cholSolve(A, N, b)), ctrl = new Float64Array(N * 3);
  for (let i = 0; i < N; i++) for (let d = 0; d < 3; d++) ctrl[i * 3 + d] = X[d][i];
  return { type: 'bspline', degree: DEG, nu, nv, fu: ku.full, fv: kv.full, ku: ku.knots, mu: ku.mults, kv: kv.knots, mv: kv.mults, ctrl };
}

/**
 * Superficie B-spline para los triángulos `tris` (zona con topología de disco), con error en
 * los vértices ≤ `tol`. Devuelve { S, sign, res } o null.
 */
export function fitBspline(mesh, tris, tol, options = {}) {
  // Variantes: con paso previo y esquinas del contorno; sin paso previo; esquinas por longitud.
  let last = null;
  for (const v of [{}, { noPre: true }, { noCorners: true }, { noCorners: true, noPre: true }]) {
    const r = fitOnce(mesh, tris, tol, { ...options, ...v, corners: v.noCorners ? null : options.corners });
    if (r && r.fail === undefined) return r;
    last = r;
  }
  return options.debug ? last : null;
}

function fitOnce(mesh, tris, tol, options = {}) {
  const par = parametrize(mesh, tris, options.corners || null); if (!par) return null;
  const { V, N, A } = mesh, nP = par.verts.length; if (nP < 16) return null;
  // Datos: vértices (peso 1, deben quedar dentro de la tolerancia) y centros de los triángulos
  // (peso bajo, con su parámetro interpolado) para que la superficie no ondule entre vértices
  // en mallas con triángulos largos.
  const pts = par.verts.map(v => [V[v * 3], V[v * 3 + 1], V[v * 3 + 2]]), uv0 = [...par.uv];
  const li = new Map(par.verts.map((v, i) => [v, i]));
  let zoneArea = 0;
  for (const t of tris) {
    const ids = [0, 1, 2].map(k => li.get(mesh.T[t * 3 + k])); zoneArea += A[t];
    pts.push([0, 1, 2].map(d => (pts[ids[0]][d] + pts[ids[1]][d] + pts[ids[2]][d]) / 3));
    uv0.push((par.uv[ids[0] * 2] + par.uv[ids[1] * 2] + par.uv[ids[2] * 2]) / 3, (par.uv[ids[0] * 2 + 1] + par.uv[ids[1] * 2 + 1] + par.uv[ids[2] * 2 + 1]) / 3);
  }
  const uv = Float64Array.from(uv0), wt = new Float64Array(pts.length).fill(1);
  for (let k = nP; k < pts.length; k++) wt[k] = 0.1;
  // Paso previo: superficie gruesa y muy suave sobre el parámetro armónico encogido (margen
  // alrededor) y nuevos parámetros por proyección sobre ella. El contorno de la zona en la malla
  // va en zigzag; seguirlo en orden obligaría a la superficie a plegarse sobre sí misma.
  const MARGIN = 0.08;
  if (!options.noPre) for (let k = 0; k < uv.length; k++) uv[k] = MARGIN + (1 - 2 * MARGIN) * uv[k];
  if (!options.noPre) { const a = Math.max(par.aspect, 1e-3), su = Math.min(12, Math.max(3, Math.round(4 * Math.sqrt(a)))), sv = Math.min(12, Math.max(3, Math.round(4 / Math.sqrt(a))));
    const S0 = lsq(pts, uv, su, sv, 1e-2, wt); if (!S0) return null;
    for (let k = 0; k < pts.length; k++) { const c = closestFrom(S0, pts[k], uv[k * 2], uv[k * 2 + 1]); uv[k * 2] = c.u; uv[k * 2 + 1] = c.v; } }
  const maxCtrl = options.maxCtrl || 900;
  // Tramos iniciales según la proporción de la zona; se refinan mientras el error lo pida.
  let total = Math.min(Math.max(16, Math.floor(nP / 6)), maxCtrl * 0.4);
  const spans = t => { const a = Math.max(par.aspect, 1e-3); let su = Math.round(Math.sqrt(t * a)), sv = Math.round(Math.sqrt(t / a)); su = Math.min(40, Math.max(3, su - DEG)); sv = Math.min(40, Math.max(3, sv - DEG)); return [su, sv]; };
  let best = null;
  for (let level = 0; level < 5; level++) {
    const [su, sv] = spans(total);
    if ((su + DEG) * (sv + DEG) > maxCtrl) break;
    let S = null, err = Infinity;
    for (let it = 0; it < CORR; it++) {
      S = lsq(pts, uv, su, sv, options.lambda ?? 1e-4, wt); if (!S) break;
      makeGrid(S);
      // Corrección de parámetros: cada punto a su proyección sobre la superficie actual.
      err = 0;
      for (let k = 0; k < pts.length; k++) {
        // Los puntos del borde siguen en su lado del cuadrado (solo se deslizan a lo largo de él).
        const pin = PIN && k < nP && par.fixed[k], pu = uv[k * 2], pv = uv[k * 2 + 1];
        const c = closestFrom(S, pts[k], pu, pv, pin ? (pu === 0 || pu === 1 ? 1 : 0) | (pv === 0 || pv === 1 ? 2 : 0) : 0);
        uv[k * 2] = c.u; uv[k * 2 + 1] = c.v; if (k < nP) err = Math.max(err, c.dd);
      }
    }
    if (!S) break;
    if (!best || err < best.err) best = { S, err, uv: uv.slice(), su, sv };
    if (err <= tol) break;
    total *= 2;
  }
  if (!best || best.err > (options.accept ?? 2 * tol)) return best ? { fail: best.err } : null;
  // Superficie algo mayor que la zona: con los parámetros en [m, 1-m] el contorno de la cara
  // queda dentro del dominio (en el borde, las aristas vecinas se proyectarían pegadas a él y
  // el contorno se cruzaría). El suavizado prolonga la superficie en el margen.
  if (EXTEND > 0) for (const m of [EXTEND, EXTEND / 2, EXTEND / 4]) {
    const uvE = best.uv.map(x => m + (1 - 2 * m) * x);
    const S2 = lsq(pts, uvE, best.su, best.sv, options.lambda ?? 1e-4, wt);
    if (!S2) continue;
    makeGrid(S2); let e2 = 0;
    for (let k = 0; k < nP; k++) e2 = Math.max(e2, closestFrom(S2, pts[k], uvE[k * 2], uvE[k * 2 + 1]).dd);
    if (e2 <= Math.max(1.25 * best.err, tol)) { best = { ...best, S: S2, err: Math.max(best.err, e2), uv: uvE, plain: best }; break; }
  }
  // La superficie no debe ser mucho mayor que la zona (ondulaciones o pliegues fuera de los datos).
  // Sin pliegues: todos los triángulos de la zona conservan la orientación en el parámetro, y el
  // área de la superficie sobre ellos se parece a la de la malla.
  let area = coveredArea(best.S, best.uv, par, tris, mesh);
  // Prolongación con pliegues: se vuelve a la superficie sin prolongar.
  if (best.plain && (area.flip > 0.01 || !(area.a < 1.25 * zoneArea && area.a > 0.8 * zoneArea))) { best = best.plain; area = coveredArea(best.S, best.uv, par, tris, mesh); }
  if (area.flip > 0.01 || !(area.a < 1.25 * zoneArea && area.a > 0.8 * zoneArea)) return { fail: best.err, area: area.a, zoneArea, flip: area.flip };
  // Orientación: normal natural Su×Sv frente a las normales exteriores de la malla.
  let s = 0;
  for (const t of tris) {
    const a = mesh.T[t * 3] * 3, b = mesh.T[t * 3 + 1] * 3, c = mesh.T[t * 3 + 2] * 3;
    const q = closest(best.S, [(V[a] + V[b] + V[c]) / 3, (V[a + 1] + V[b + 1] + V[c + 1]) / 3, (V[a + 2] + V[b + 2] + V[c + 2]) / 3]);
    s += A[t] * (q.n[0] * N[t * 3] + q.n[1] * N[t * 3 + 1] + q.n[2] * N[t * 3 + 2]);
  }
  return { S: best.S, alt: best.plain ? best.plain.S : null, sign: s >= 0 ? 1 : -1, res: best.err, par };
}

/** Área de la superficie sobre los triángulos de la zona, en su parámetro (cuadratura central). */
function coveredArea(S, uv, par, tris, mesh) {
  const li = new Map(par.verts.map((v, i) => [v, i])); let a = 0, pos = 0, neg = 0, apos = 0, aneg = 0;
  for (const t of tris) {
    const id = [0, 1, 2].map(k => li.get(mesh.T[t * 3 + k]));
    const u0 = uv[id[0] * 2], v0 = uv[id[0] * 2 + 1], u1 = uv[id[1] * 2], v1 = uv[id[1] * 2 + 1], u2 = uv[id[2] * 2], v2 = uv[id[2] * 2 + 1];
    const sa = ((u1 - u0) * (v2 - v0) - (v1 - v0) * (u2 - u0)) / 2, ar = Math.abs(sa);
    if (sa > 0) { pos++; apos += sa; } else if (sa < 0) { neg++; aneg -= sa; }
    if (!(ar > 0)) continue;
    const e = evalSurface(S, (u0 + u1 + u2) / 3, (v0 + v1 + v2) / 3), c = crossN(e.su, e.sv);
    a += ar * Math.hypot(c[0], c[1], c[2]);
  }
  return { a, flip: Math.min(apos, aneg) / Math.max(apos + aneg, 1e-30) };
}

/** Área de la superficie (integración en una rejilla de 48 × 48). */
function surfaceArea(S, m = 48) {
  let a = 0;
  for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) {
    const e = evalSurface(S, (i + 0.5) / m, (j + 0.5) / m), c = crossN(e.su, e.sv);
    a += Math.hypot(c[0], c[1], c[2]) / (m * m);
  }
  return a;
}

/** Proyección por Gauss-Newton desde (u, v) conocidos. */
function closestFrom(S, x, u, v, lock = 0, iters = 12) {
  let e;
  for (let it = 0; it < iters; it++) {
    e = evalSurface(S, u, v);
    const r = [e.p[0] - x[0], e.p[1] - x[1], e.p[2] - x[2]];
    const a11 = e.su[0] ** 2 + e.su[1] ** 2 + e.su[2] ** 2, a22 = e.sv[0] ** 2 + e.sv[1] ** 2 + e.sv[2] ** 2;
    const a12 = e.su[0] * e.sv[0] + e.su[1] * e.sv[1] + e.su[2] * e.sv[2];
    const g1 = r[0] * e.su[0] + r[1] * e.su[1] + r[2] * e.su[2], g2 = r[0] * e.sv[0] + r[1] * e.sv[1] + r[2] * e.sv[2];
    let du, dv;
    if (lock === 3) break;
    if (lock === 1) { du = 0; dv = a22 > 1e-30 ? -g2 / a22 : 0; }
    else if (lock === 2) { dv = 0; du = a11 > 1e-30 ? -g1 / a11 : 0; }
    else { const det = a11 * a22 - a12 * a12; if (!(det > 1e-30)) break; du = -(a22 * g1 - a12 * g2) / det; dv = -(a11 * g2 - a12 * g1) / det; }
    const nu = Math.min(1, Math.max(0, u + du)), nv = Math.min(1, Math.max(0, v + dv));
    const step = Math.abs(nu - u) + Math.abs(nv - v); u = nu; v = nv; if (step < 1e-12) break;
  }
  e = evalSurface(S, u, v);
  return { u, v, dd: Math.hypot(e.p[0] - x[0], e.p[1] - x[1], e.p[2] - x[2]) };
}
