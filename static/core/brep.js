// Topología B-rep a partir de la segmentación: caras, bucles, aristas y vértices.
import { fitCurve, exactCurve, smoothCurve, snapPoint, toIntersection, cornerOnTangent } from './curves.js';
import { dist, normalAt, cross as crossV, norm as normV, dot as dot3 } from './fit.js';
import { perp, cross, add, mul } from './fit.js';

/**
 * Devuelve { vertices, edges, faces, shells }.
 *  - vertices[i] = [x, y, z]
 *  - edges[i] = { v0, v1, curve, dev }
 *  - faces[i] = { S, sign, loops: [[{ edge, forward }]] , shell }
 *  - shells[i] = { faces: [índices], volume }
 */
export function buildBrep(mesh, seg, comp, options = {}) {
  const polyFaces = options.polyFaces || new Set();
  const { V, T, adj, nt } = mesh, { reg, prims, tol } = seg;
  const moved = options.moved;
  const P = i => (moved && moved.get(i)) || [V[i * 3], V[i * 3 + 1], V[i * 3 + 2]];
  const next = h => (h % 3 === 2 ? h - 2 : h + 1);
  const regOf = h => reg[(h / 3) | 0];
  const boundary = h => regOf(h) !== regOf(adj[h]);
  for (let h = 0; h < nt * 3; h++) if (adj[h] < 0) throw new Error('La malla no es cerrada.');

  // Vértices esquina: aquellos con un número de aristas frontera distinto de 2.
  const count = new Int32Array(mesh.nv);
  for (let h = 0; h < nt * 3; h++) if (boundary(h)) count[T[h]]++;

  const visited = new Uint8Array(nt * 3);
  const faces = prims.map((p, i) => ({ S: p.S, sign: p.sign, loops: [], shell: -1, region: i, seamAway: !!p.seamAway }));
  // 1) Topología: cadenas de aristas de malla entre esquinas.
  const chains = [], chainOf = new Map(); // primera semiarista -> { edge, forward }
  const cornerRegions = new Map();
  const compOfRegion = new Int32Array(prims.length);
  for (let t = 0; t < nt; t++) compOfRegion[reg[t]] = comp.comp[t];
  const touch = (v0, r) => { const v = v0 + compOfRegion[r] * mesh.nv; let s = cornerRegions.get(v); if (!s) cornerRegions.set(v, s = new Set()); s.add(r); };
  for (let h0 = 0; h0 < nt * 3; h0++) {
    if (visited[h0] || !boundary(h0)) continue;
    const A = regOf(h0), loop = [];
    let h = h0;
    do {
      visited[h] = 1; loop.push(h);
      let n = next(h);
      while (regOf(adj[n]) === A) n = next(adj[n]);
      h = n;
    } while (h !== h0);
    // Girar el bucle para empezar en una esquina (o en el vértice de menor índice).
    let start = -1;
    for (let i = 0; i < loop.length; i++) if (count[T[loop[i]]] !== 2) { start = i; break; }
    if (start < 0) { start = 0; for (let i = 1; i < loop.length; i++) if (T[loop[i]] < T[loop[start]]) start = i; }
    const rot = loop.slice(start).concat(loop.slice(0, start));
    const refs = [];
    for (let i = 0; i < rot.length;) {
      let j = i + 1;
      while (j < rot.length && count[T[rot[j]]] === 2) j++;
      const chain = rot.slice(i, j), first = chain[0];
      let ref = chainOf.get(first);
      if (!ref) {
        const B = regOf(adj[first]);
        const vs = chain.map(x => T[x]); vs.push(T[next(chain[chain.length - 1])]);
        const id = chains.length; chains.push({ vs, A, B });
        touch(vs[0], A); touch(vs[0], B); touch(vs[vs.length - 1], A); touch(vs[vs.length - 1], B);
        ref = { edge: id, forward: true };
        chainOf.set(adj[chain[chain.length - 1]], { edge: id, forward: false });
      }
      refs.push(ref); i = j;
    }
    faces[A].loops.push(refs);
  }
  // 2) Geometría: vértices y puntos intermedios llevados sobre las superficies ajustadas.
  // Ajuste corto: desplazar más los vértices hace que se crucen contornos en piezas finas.
  const envNum = k => Number(globalThis.process?.env?.[k]) || 0; // solo para pruebas en Node
  const maxMove = (envNum('MOVE') || options.move || 1) * tol;          // esquinas
  const maxMoveSharp = (envNum('MOVES') || 3) * tol;    // esquinas nítidas (tres caras transversales)
  const maxEdgeMove = (envNum('MOVEE') || 0.25) * tol;     // puntos intermedios de las aristas
  const vertices = [], vertexId = new Map();
  // Aristas diminutas: más cortas que la tolerancia de sus vértices, Parasolid (Onshape) las
  // considera un defecto. Se funden sus dos extremos en un solo vértice y la arista desaparece,
  // salvo que algún contorno se quedara con menos de tres aristas.
  const nv = mesh.nv, shortLimit = Math.max(0.01, Number(globalThis.process?.env?.SHORTK ?? 3) * tol);
  const vparent = new Map(), vfind = k => { while (vparent.has(k)) k = vparent.get(k); return k; };
  const collapsed = new Set(), members = new Map();
  { const loopsOf = chains.map(() => []); const loopCount = [];
    faces.forEach(f => f.loops.forEach(loop => { const id = loopCount.length; loopCount.push(loop.length); for (const ref of loop) loopsOf[ref.edge].push(id); }));
    const lens = chains.map(({ vs }) => { let L = 0; for (let k = 0; k + 1 < vs.length; k++) { const p = P(vs[k]), q = P(vs[k + 1]); L += Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]); } return L; });
    // Nunca junto a facetas: mover sus esquinas las dejaría alabeadas.
    const order = chains.map((_, i) => i).filter(i => lens[i] < shortLimit && chains[i].vs[0] !== chains[i].vs[chains[i].vs.length - 1] && !prims[chains[i].A].facet && !prims[chains[i].B].facet).sort((a, b) => lens[a] - lens[b]);
    for (const i of order) {
      if (loopsOf[i].some(l => loopCount[l] - 1 < 3)) continue;
      const { vs, A } = chains[i], sh = compOfRegion[A] * nv;
      const a = vfind(vs[0] + sh), b = vfind(vs[vs.length - 1] + sh);
      if (a !== b) vparent.set(b, a);
      collapsed.add(i); for (const l of loopsOf[i]) loopCount[l]--;
    }
  }
  if (globalThis.BREPDEBUG) console.log('aristas cortas fundidas', collapsed.size, 'límite', shortLimit.toFixed(4));
  // Esquina nítida: tres de sus superficies se cortan de forma bien definida (normales casi
  // independientes), así que su punto común es fiable aunque esté algo lejos del de la malla.
  const sharp = (p, surf) => {
    const N = surf.map(S => normalAt(S, p));
    for (let i = 0; i < N.length; i++) for (let j = i + 1; j < N.length; j++) for (let k = j + 1; k < N.length; k++)
      if (Math.abs(dot3(N[i], crossV(N[j], N[k]))) > 0.5) return true;
    return false;
  };
  // Puntos de la cadena que quedan detrás de su extremo (respecto a la dirección del borde).
  const trimBehind = (pts, SA, SB, atStart = true, atEnd = true) => {
    if (!atStart && !atEnd) return pts;
    const dirAt = (p, toward) => {
      let t = crossV(normalAt(SA, p), normalAt(SB, p)); const l = normV(t);
      const c = [toward[0] - p[0], toward[1] - p[1], toward[2] - p[2]];
      if (l < 0.05) return null;
      t = t.map(x => x / l); return dot3(t, c) < 0 ? t.map(x => -x) : t;
    };
    const n = pts.length, mid = pts[n >> 1];
    const t0 = dirAt(pts[0], mid), t1 = dirAt(pts[n - 1], mid);
    if (!t0 || !t1) return pts;
    let i = 1, j = n - 2;
    const ahead = (p, o, t) => (p[0] - o[0]) * t[0] + (p[1] - o[1]) * t[1] + (p[2] - o[2]) * t[2] > 0;
    const near = (p, o) => Math.hypot(p[0] - o[0], p[1] - o[1], p[2] - o[2]) <= 1;
    while (atStart && i < j && near(pts[i], pts[0]) && !ahead(pts[i], pts[0], t0)) i++;
    while (atEnd && j > i && near(pts[j], pts[n - 1]) && !ahead(pts[j], pts[n - 1], t1)) j--;
    if (i === 1 && j === n - 2) return pts;
    return [pts[0], ...pts.slice(i, j + 1), pts[n - 1]];
  };
  const vertexOf = (v0, shell) => {
    const key = v0 + shell * nv, v = vfind(key); let id = vertexId.get(v);
    if (id === undefined) {
      id = vertices.length; vertexId.set(v, id);
      // Vértices fundidos: posición media y superficies de todas sus esquinas.
      const group = [...cornerRegions.keys()].filter(k => vfind(k) === v);
      const regs = [...new Set(group.flatMap(k => [...cornerRegions.get(k)]))];
      const pos = group.map(k => P(k % nv)).reduce((s, p) => [s[0] + p[0] / group.length, s[1] + p[1] / group.length, s[2] + p[2] / group.length], [0, 0, 0]);
      // Junto a una faceta el vértice de la malla ya es exacto: ajustarlo a planos casi
      // paralelos lo desplazaría y podría cruzar caras.
      const start = group.length > 1 ? pos : P(v0), surf = regs.map(r => prims[r].S);
      vertices.push(regs.some(r => prims[r].facet) ? start : (!globalThis.process?.env?.NOANALYTIC && cornerOnTangent(start, surf, tol)) || snapPoint(start, surf, Math.max(sharp(start, surf) ? maxMoveSharp : maxMove, ...regs.map(r => (prims[r].flattened || 0) + tol))));
      if (globalThis.BREPDEBUG) { const q = vertices[vertices.length - 1], e = Math.max(...surf.map(S => Math.abs(dist(S, q)))); if (e > 1e-6) console.log('vértice inexacto', q.map(x => x.toFixed(3)).join(','), 'error', e.toFixed(4), regs.map(r => r + ':' + prims[r].S.type + (prims[r].facet ? 'F' : '')).join(' ')); }
    }
    return id;
  };
  const edges = [], chainInfo = [];
  const same = (p, q) => Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) < 1e-9;
  const chainEdges = chains.map(({ vs, A, B }, ci) => {
    if (collapsed.has(ci)) { vertexOf(vs[0], compOfRegion[A]); return []; }
    const SA = prims[A].S, SB = prims[B].S, closed = vs[0] === vs[vs.length - 1];
    const v0 = vertexOf(vs[0], compOfRegion[A]), v1 = vertexOf(vs[vs.length - 1], compOfRegion[A]);
    let pts = vs.map((v, i) => {
      if (i === 0) return vertices[v0];
      if (i === vs.length - 1) return vertices[v1];
      const p = P(v);
      // Intersección transversal: el punto exacto común; tangente: punto intermedio.
      const transversal = normV(crossV(normalAt(SA, p), normalAt(SB, p))) > 0.12;
      const q = transversal ? toIntersection(p, SA, SB) : snapPoint(p, [SA, SB], maxEdgeMove);
      return q.every(Number.isFinite) && Math.hypot(q[0] - p[0], q[1] - p[1], q[2] - p[2]) <= Math.max(maxEdgeMove, (prims[A].flattened || 0) + tol, (prims[B].flattened || 0) + tol) ? q : p;
    });
    // Quitar puntos intermedios repetidos o casi repetidos (más juntos que `gap`).
    const thin = (list, gap) => {
      const near = (p, q) => Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) < gap, last = list[list.length - 1], kept = [list[0]];
      for (let i = 1; i < list.length - 1; i++) if (!near(list[i], kept[kept.length - 1]) && !near(list[i], last)) kept.push(list[i]);
      kept.push(last); return kept;
    };
    pts = thin(pts, 1e-9);
    // Si una esquina se movió a la intersección exacta, los primeros (o últimos) puntos de la
    // malla pueden quedar por detrás de ella: se descartan para que el borde no retroceda.
    if (!closed && pts.length > 3 && !prims[A].facet && !prims[B].facet && !globalThis.process?.env?.NOTRIM) {
      const far = (p, q) => Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) > 2 * tol;
      pts = trimBehind(pts, SA, SB, far(pts[0], P(vs[0])), far(pts[pts.length - 1], P(vs[vs.length - 1])));
    }
    // Puntos proyectados que retroceden (ruido a lo largo de la intersección): la spline por
    // ellos haría bucles diminutos y el contorno de la cara se cruzaría consigo mismo.
    const smooth = pts.length > 3 && !globalThis.process?.env?.NOBACK ? noBacktrack(pts) : pts;
    let fit = null;
    // En caras degradadas a contorno poligonal se conservan los contactos tangentes exactos (vuelta completa).
    if (polyFaces.has(A) || polyFaces.has(B)) { if (closed && !prims[A].facet && !prims[B].facet && !globalThis.process?.env?.NOKEEPEXACT) fit = exactCurve(pts, closed, SA, SB, tol, true); }
    else {
      fit = fitCurve(smooth, closed, SA, SB, tol); if (!fit.ok) fit = null;
      if (!fit && !globalThis.process?.env?.NOSMOOTH) fit = smoothCurve(smooth, closed, SA, SB, tol, Math.max(0.1, 8 * tol));
    }
    chainInfo.push({ A: SA.type, B: SB.type, kind: fit ? fit.curve.type : 'poly', n: pts.length, closed, len: +Math.hypot(...pts[0].map((x, i) => x - pts[pts.length - 1][i])).toFixed(3), resA: +(prims[A].res || 0).toExponential(1), resB: +(prims[B].res || 0).toExponential(1) });
    if (fit) { edges.push({ v0, v1, curve: fit.curve, dev: fit.dev, n: pts.length, A, B }); return [edges.length - 1]; }
    // Poligonal: un segmento recto por cada arista de la malla.
    // Tramos más cortos que la tolerancia del STEP se fundirían al leerlo y dejarían aristas sueltas.
    // (Junto a facetas no: sus bordes deben pasar por todos los vértices de la malla.)
    const facetSide = prims[A].facet || prims[B].facet;
    pts = thin(pts, facetSide ? options.polyGap ?? 1e-9 : Math.max(options.polyGap ?? 1e-9, Number(globalThis.process?.env?.POLYMIN ?? 6) * tol));
    // Refinado local: tramos cuyo punto medio se separa de las superficies (malla gruesa en
    // redondeos pequeños) se parten con puntos de la intersección exacta.
    if (!facetSide && (!([SA.type, SB.type].includes('bspline') && [SA.type, SB.type].includes('plane')) || options.dense?.has(A) || options.dense?.has(B)) && !globalThis.process?.env?.NODENSE) { const n0 = pts.length; pts = densify(pts, SA, SB, tol); if (globalThis.process?.env?.DEBUGDENSE && pts.length > n0) console.log('dense', A + ':' + SA.type, B + ':' + SB.type, n0, '->', pts.length); }
    const ids = []; let prev = v0;
    for (let i = 1; i < pts.length; i++) {
      let cur = v1;
      if (i < pts.length - 1) { cur = vertices.length; vertices.push(pts[i]); }
      const a = vertices[prev], b = vertices[cur], d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]], len = Math.hypot(d[0], d[1], d[2]);
      const mid = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2];
      edges.push({ v0: prev, v1: cur, curve: { type: 'line', p: a, d: len > 0 ? [d[0] / len, d[1] / len, d[2] / len] : [0, 0, 1] }, dev: Math.max(Math.abs(dist(SA, mid)), Math.abs(dist(SB, mid))), n: 2, poly: true });
      ids.push(edges.length - 1); prev = cur;
    }
    return ids;
  });
  // En las caras planas, el contorno exterior es el bucle que encierra más área.
  for (const f of faces) {
    if (f.S.type !== 'plane' || f.loops.length < 2) continue;
    const n = f.S.n; let best = -Infinity;
    f.loops.forEach((loop, i) => {
      const pts = loop.flatMap(ref => { const vs = chains[ref.edge].vs.map(P); return (ref.forward ? vs : vs.slice().reverse()).slice(0, -1); });
      let ax = 0, ay = 0, az = 0;
      for (let k = 0; k < pts.length; k++) { const p = pts[k], q = pts[(k + 1) % pts.length]; ax += p[1] * q[2] - p[2] * q[1]; ay += p[2] * q[0] - p[0] * q[2]; az += p[0] * q[1] - p[1] * q[0]; }
      const area = (ax * n[0] + ay * n[1] + az * n[2]) / 2;
      if (area > best) { best = area; f.outer = i; }
    });
  }
  for (const f of faces) f.loops = f.loops.map(loop => loop.flatMap(ref => {
    const list = chainEdges[ref.edge];
    return ref.forward ? list.map(e => ({ edge: e, forward: true })) : list.slice().reverse().map(e => ({ edge: e, forward: false }));
  }));

  // Arcos de casi una vuelta entre vértices casi coincidentes: al leerlos, otros CAD pueden
  // tomar el arco corto (la cara pierde su agujero). Se parten en dos por el punto medio.
  if (!globalThis.process?.env?.NOARCSPLIT) {
    const split = new Map();
    edges.forEach((e, i) => {
      const c = e.curve; if (c.type !== 'circle' || e.v0 === e.v1) return;
      const y = cross(c.a, c.x), ang = p => { const d = [p[0] - c.c[0], p[1] - c.c[1], p[2] - c.c[2]]; return Math.atan2(dot3(d, y), dot3(d, c.x)); };
      const t0 = ang(vertices[e.v0]); let t1 = ang(vertices[e.v1]); while (t1 <= t0) t1 += 2 * Math.PI;
      if (t1 - t0 < 1.5 * Math.PI) return;
      const tm = (t0 + t1) / 2, m = vertices.length;
      vertices.push(add(c.c, add(mul(c.x, c.r * Math.cos(tm)), mul(y, c.r * Math.sin(tm)))));
      split.set(i, edges.length); edges.push({ ...e, v0: m }); e.v1 = m;
    });
    if (split.size) for (const f of faces) f.loops = f.loops.map(loop => loop.flatMap(ref => {
      const j = split.get(ref.edge); if (j === undefined) return [ref];
      return ref.forward ? [ref, { edge: j, forward: true }] : [{ edge: j, forward: false }, ref];
    }));
  }

  // Envolventes: una por componente conexa de la malla.
  const shells = [];
  for (let c = 0; c < comp.count; c++) shells.push({ faces: [], volume: 0 });
  const o = mesh.min;
  for (let t = 0; t < nt; t++) {
    const f = faces[reg[t]], c = comp.comp[t];
    if (f.shell < 0) { f.shell = c; shells[c].faces.push(reg[t]); }
    const a = P(T[t * 3]), b = P(T[t * 3 + 1]), d = P(T[t * 3 + 2]);
    const x = [a, b, d].map(p => [p[0] - o[0], p[1] - o[1], p[2] - o[2]]);
    shells[c].volume += (x[0][0] * (x[1][1] * x[2][2] - x[1][2] * x[2][1]) + x[0][1] * (x[1][2] * x[2][0] - x[1][0] * x[2][2]) + x[0][2] * (x[1][0] * x[2][1] - x[1][1] * x[2][0])) / 6;
  }

  // Cavidades: una envolvente de volumen negativo es un hueco del sólido que la contiene.
  for (let c = 0; c < shells.length; c++) {
    if (shells[c].volume >= 0) continue;
    let t0 = 0; while (comp.comp[t0] !== c) t0++;
    const p = P(T[t0 * 3]); let parent = -1;
    for (let k = 0; k < shells.length; k++) {
      if (shells[k].volume <= 0 || (parent >= 0 && shells[k].volume >= shells[parent].volume)) continue;
      // Rayo en +x (con una ligera inclinación para evitar aristas): número impar de cruces = dentro.
      const dir = [1, 0.0137, 0.0071]; let hits = 0;
      for (let t = 0; t < nt; t++) {
        if (comp.comp[t] !== k) continue;
        const a = P(T[t * 3]), e1 = P(T[t * 3 + 1]).map((x, i) => x - a[i]), e2 = P(T[t * 3 + 2]).map((x, i) => x - a[i]);
        const h = [dir[1] * e2[2] - dir[2] * e2[1], dir[2] * e2[0] - dir[0] * e2[2], dir[0] * e2[1] - dir[1] * e2[0]];
        const det = e1[0] * h[0] + e1[1] * h[1] + e1[2] * h[2]; if (Math.abs(det) < 1e-300) continue;
        const s = p.map((x, i) => x - a[i]), u = (s[0] * h[0] + s[1] * h[1] + s[2] * h[2]) / det; if (u < 0 || u > 1) continue;
        const q = [s[1] * e1[2] - s[2] * e1[1], s[2] * e1[0] - s[0] * e1[2], s[0] * e1[1] - s[1] * e1[0]];
        const v = (dir[0] * q[0] + dir[1] * q[1] + dir[2] * q[2]) / det; if (v < 0 || u + v > 1) continue;
        if ((e2[0] * q[0] + e2[1] * q[1] + e2[2] * q[2]) / det > 0) hits++;
      }
      if (hits % 2 === 1) parent = k;
    }
    shells[c].parent = parent;
  }

  // Superficies cerradas sin contorno (esfera o toro completos): dividir en dos mitades.
  const extra = [];
  // Caras de toro que dan la vuelta completa (anillos): otros CAD (Parasolid/Onshape) pueden
  // quedarse con la parte complementaria del toro. Se parten en dos mitades por dos meridianos.
  if (!globalThis.process?.env?.NORINGSPLIT) for (const f of faces.slice()) {
    if (f.S.type !== 'torus' || f.loops.length !== 2 || f.shell < 0 || prims[f.region].facet) continue;
    const halves = splitRing(f, vertices, edges, faces, mesh, seg);
    if (!halves) continue;
    f.loops = [halves[0]];
    const g = { S: f.S, sign: f.sign, loops: [halves[1]], shell: f.shell, region: f.region };
    shells[f.shell].faces.push(faces.length + extra.length); extra.push(g);
  }
  for (const f of faces) {
    if (f.loops.length || f.shell < 0) continue;
    const S = f.S, up = f.sign > 0;
    if (S.type === 'sphere') {
      const a = [0, 0, 1], x = [1, 0, 0], v = vertices.length; vertices.push(add(S.c, mul(x, S.r)));
      const e = edges.length; edges.push({ v0: v, v1: v, curve: { type: 'circle', c: S.c, a, x, r: S.r }, dev: 0, n: 0 });
      f.loops.push([{ edge: e, forward: up }]);
      const g = { S, sign: f.sign, loops: [[{ edge: e, forward: !up }]], shell: f.shell, region: f.region };
      shells[f.shell].faces.push(faces.length + extra.length); extra.push(g);
    } else if (S.type === 'torus') {
      const x = perp(S.a), ids = [];
      for (const r of [S.R + S.r, S.R - S.r]) {
        const v = vertices.length; vertices.push(add(S.c, mul(x, r)));
        ids.push(edges.length); edges.push({ v0: v, v1: v, curve: { type: 'circle', c: S.c, a: S.a, x, r }, dev: 0, n: 0 });
      }
      f.loops.push([{ edge: ids[0], forward: up }], [{ edge: ids[1], forward: !up }]);
      const g = { S, sign: f.sign, loops: [[{ edge: ids[0], forward: !up }], [{ edge: ids[1], forward: up }]], shell: f.shell, region: f.region };
      shells[f.shell].faces.push(faces.length + extra.length); extra.push(g);
    } else throw new Error('Superficie sin contorno no admitida.' + (globalThis.DEBUG_BREP ? ' ' + JSON.stringify({ type: S.type, region: f.region, shell: f.shell, tris: Array.from(seg.reg).filter(x => x === f.region).length }) : ''));
  }
  void cross;
  return { vertices, edges, faces: faces.concat(extra), shells, chainInfo };
}

const BACKCOS = Number(globalThis.process?.env?.BACKCOS ?? -0.5);
/** Quita los puntos intermedios en los que la cadena vuelve atrás (giro de más de 120°). */
function noBacktrack(pts) {
  let list = pts;
  for (let pass = 0; pass < 20; pass++) {
    const kept = [list[0]];
    for (let i = 1; i < list.length - 1; i++) {
      const a = kept[kept.length - 1], b = list[i], c = list[i + 1];
      const d = (b[0] - a[0]) * (c[0] - b[0]) + (b[1] - a[1]) * (c[1] - b[1]) + (b[2] - a[2]) * (c[2] - b[2]);
      const ab = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]), bc = Math.hypot(c[0] - b[0], c[1] - b[1], c[2] - b[2]);
      if (!(d < BACKCOS * ab * bc)) kept.push(b);
    }
    kept.push(list[list.length - 1]);
    if (kept.length === list.length || kept.length < 3) return kept.length >= 2 ? kept : list;
    list = kept;
  }
  return list;
}

const DENSE = Number(globalThis.process?.env?.DENSE ?? 0.05);
/** Parte los tramos rectos que se separan más de DENSE mm de las superficies A y B. */
function densify(pts, A, B, tol) {
  const gap = p => Math.max(Math.abs(dist(A, p)), Math.abs(dist(B, p)));
  const out = [pts[0]];
  const rec = (a, b, depth) => {
    const m = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2], g = gap(m), len = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
    if (depth < 4 && g > DENSE && len > 8 * tol) {
      const q = snapPoint(m, [A, B], Math.max(2 * g, 0.2));
      if (q !== m && gap(q) < Math.min(tol, g / 4)) { rec(a, q, depth + 1); rec(q, b, depth + 1); return; }
    }
    out.push(b);
  };
  for (let i = 1; i < pts.length; i++) rec(out[out.length - 1], pts[i], 0);
  // Solo si de verdad acerca el contorno a las superficies.
  const worst = list => { let w = 0; for (let i = 1; i < list.length; i++) { const a = list[i - 1], b = list[i]; w = Math.max(w, gap([(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2])); } return w; };
  return out.length > pts.length && worst(out) < worst(pts) ? out : pts;
}

/** Parte un anillo de toro (dos contornos que rodean el eje) en dos mitades; null si no se puede. */
function splitRing(f, vertices, edges, faces, mesh, seg) {
  const S = f.S, a = S.a, ex = perp(a), ey = cross(a, ex);
  const sub = (p, q) => [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
  const angle = p => { const d = sub(p, S.c); return Math.atan2(dot3(d, ey), dot3(d, ex)); };
  const wrap = x => { while (x > Math.PI) x -= 2 * Math.PI; while (x < -Math.PI) x += 2 * Math.PI; return x; };
  const startV = ref => ref.forward ? edges[ref.edge].v0 : edges[ref.edge].v1;
  const endV = ref => ref.forward ? edges[ref.edge].v1 : edges[ref.edge].v0;
  // Ángulo recorrido por un contorno alrededor del eje (muestras de cada arista).
  const sweep = loop => {
    let total = 0;
    for (const ref of loop) {
      const e = edges[ref.edge], pts = [];
      if (e.curve.type === 'circle') {
        const c = e.curve, y = cross(c.a, c.x), t = p => { const d = sub(p, c.c); return Math.atan2(dot3(d, y), dot3(d, c.x)); };
        let t0 = t(vertices[e.v0]), t1 = t(vertices[e.v1]); if (e.v0 === e.v1) t1 = t0 + 2 * Math.PI; while (t1 <= t0) t1 += 2 * Math.PI;
        for (let k = 0; k <= 16; k++) { const u = t0 + (t1 - t0) * k / 16; pts.push(add(c.c, add(mul(c.x, c.r * Math.cos(u)), mul(y, c.r * Math.sin(u))))); }
      } else if (e.curve.type === 'bspline') pts.push(vertices[e.v0], ...e.curve.ctrl.slice(1, -1), vertices[e.v1]);
      else pts.push(vertices[e.v0], vertices[e.v1]);
      if (!ref.forward) pts.reverse();
      for (let k = 1; k < pts.length; k++) total += wrap(angle(pts[k]) - angle(pts[k - 1]));
    }
    return total;
  };
  const s0 = sweep(f.loops[0]), s1 = sweep(f.loops[1]);
  if (globalThis.process?.env?.DEBUGRING) console.log('ring', f.region, S.R.toFixed(2), S.r.toFixed(2), s0, s1, f.loops.map(l => l.map(r => edges[r.edge].curve.type).join('')).map(x => x.slice(0, 40)));
  if (s0 === null || s1 === null || Math.abs(Math.abs(s0) - 2 * Math.PI) > 0.1 || Math.abs(Math.abs(s1) - 2 * Math.PI) > 0.1 || s0 * s1 > 0) return null;
  // Punto de la arista (recta o circunferencia coaxial) en el semiplano de ángulo u; null si no lo corta.
  const cutPoint = (e, u) => {
    const w = add(mul(ex, Math.cos(u)), mul(ey, Math.sin(u))), n = cross(a, w), P0 = vertices[e.v0], P1 = vertices[e.v1];
    if (e.curve.type === 'line') {
      const d0 = dot3(sub(P0, S.c), n), d1 = dot3(sub(P1, S.c), n);
      if (d0 * d1 > 0 || d0 === d1) return null;
      const t = d0 / (d0 - d1), p = add(P0, mul(sub(P1, P0), t));
      return dot3(sub(p, S.c), w) > 0 && t > 1e-6 && t < 1 - 1e-6 ? p : null;
    }
    const c = e.curve;
    if (c.type === 'bspline') {
      // B-spline de tramos de Bézier cúbicos (la que generan los ajustes de aristas).
      const nseg = (c.ctrl.length - 1) / 3;
      if (c.degree !== 3 || !Number.isInteger(nseg) || c.mults.some((m, i) => m !== (i === 0 || i === c.mults.length - 1 ? 4 : 3))) return null;
      const bez = (i, t) => { const [p0, p1, p2, p3] = c.ctrl.slice(i * 3, i * 3 + 4), r = 1 - t; return [0, 1, 2].map(k => r * r * r * p0[k] + 3 * r * r * t * p1[k] + 3 * r * t * t * p2[k] + t * t * t * p3[k]); };
      const side = q => dot3(sub(q, S.c), n);
      for (let i = 0; i < nseg; i++) for (let k = 0; k < 16; k++) {
        let t0 = k / 16, t1 = (k + 1) / 16, d0 = side(bez(i, t0)), d1 = side(bez(i, t1));
        if (d0 * d1 > 0 || d0 === d1) continue;
        for (let it = 0; it < 50; it++) { const tm = (t0 + t1) / 2, dm = side(bez(i, tm)); if (dm * d0 > 0) { t0 = tm; d0 = dm; } else t1 = tm; }
        const t = (t0 + t1) / 2, p = bez(i, t);
        if (dot3(sub(p, S.c), w) <= 0) continue;
        if ((i === 0 && t < 1e-6) || (i === nseg - 1 && t > 1 - 1e-6)) continue;
        return Object.assign(p, { seg: i, t });
      }
      return null;
    }
    if (c.type !== 'circle') return null; if (Math.abs(Math.abs(dot3(c.a, a)) - 1) > 1e-6) return null;
    const off = sub(c.c, S.c), along = dot3(off, a); if (Math.hypot(...sub(off, mul(a, along))) > 1e-6) return null;
    const p = add(c.c, mul(w, c.r)), y = cross(c.a, c.x), t = q => { const d = sub(q, c.c); return Math.atan2(dot3(d, y), dot3(d, c.x)); };
    let t0 = t(P0), t1 = t(P1), tm = t(p); if (e.v0 === e.v1) t1 = t0 + 2 * Math.PI; while (t1 <= t0) t1 += 2 * Math.PI; while (tm <= t0) tm += 2 * Math.PI;
    return tm > t0 + 1e-6 && tm < t1 - 1e-6 ? p : null;
  };
  // Vértice del contorno en el ángulo u (existente o partiendo una arista en todas las caras).
  const plan = [];
  const vertexAt = (loop, u) => {
    for (const ref of loop) { const v = startV(ref); if (Math.abs(wrap(angle(vertices[v]) - u)) < 1e-7) return { v }; }
    for (const ref of loop) { const p = cutPoint(edges[ref.edge], u); if (p) return { edge: ref.edge, p }; }
    return null;
  };
  // Ángulos de corte: los de los vértices del primer contorno, hasta que los cuatro cortes caigan
  // en vértices, rectas o circunferencias coaxiales.
  let u0, u1, cuts = null;
  const seen = new Set();
  for (const ref of f.loops[0]) {
    const v = startV(ref); if (seen.has(v)) continue; seen.add(v); if (seen.size > 64) break;
    u0 = angle(vertices[v]); u1 = wrap(u0 + Math.PI);
    const c = [[vertexAt(f.loops[0], u0), vertexAt(f.loops[0], u1)], [vertexAt(f.loops[1], u0), vertexAt(f.loops[1], u1)]];
    if (!c.flat().some(x => !x)) { cuts = c; break; }
  }
  if (globalThis.process?.env?.DEBUGRING) console.log('ring cuts', f.region, !!cuts);
  if (!cuts) return null;
  // Comprobar los meridianos antes de tocar nada: cada arco debe pasar por la zona de la malla.
  const regPts = []; for (let t = 0; t < mesh.nt; t++) if (seg.reg[t] === f.region) for (let k = 0; k < 3; k++) { const v = mesh.T[t * 3 + k]; regPts.push([mesh.V[v * 3], mesh.V[v * 3 + 1], mesh.V[v * 3 + 2]]); }
  const posOf = c => c.v !== undefined ? vertices[c.v] : c.p;
  const meridian = (u, p, q) => {
    const w = add(mul(ex, Math.cos(u)), mul(ey, Math.sin(u))), cm = add(S.c, mul(w, S.R));
    let ax = cross(w, a); const x0 = sub(p, cm), xl = Math.hypot(...x0); if (!(xl > 0)) return null;
    const x = mul(x0, 1 / xl), arc = axis => { const y = cross(axis, x), d = sub(q, cm); let t = Math.atan2(dot3(d, y), dot3(d, x)); if (t <= 0) t += 2 * Math.PI; return t; };
    if (arc(ax) > Math.PI) ax = mul(ax, -1);
    // El arco corto debe ser el de la cara: la mayoría de los vértices de la malla caen en él
    // (ángulo del tubo de cada vértice).
    const phi = r => { const d = sub(r, S.c), z = dot3(d, a), rho = Math.hypot(...sub(d, mul(a, z))); return Math.atan2(z, rho - S.R); };
    const fp = phi(p), span = wrap(phi(q) - fp);
    let inside = 0, outside = 0;
    for (const r of regPts) { const t = wrap(phi(r) - fp); if (span > 0 ? t > 0 && t < span : t < 0 && t > span) inside++; else if (Math.abs(t) > 0.05 && Math.abs(wrap(t - span)) > 0.05) outside++; }
    if (globalThis.process?.env?.DEBUGRING) console.log("ring io", f.region, inside, outside, fp.toFixed(3), span.toFixed(3));
    return inside > 3 * outside ? { type: 'circle', c: cm, a: ax, x, r: S.r } : null;
  };
  const mers = [meridian(u0, posOf(cuts[0][0]), posOf(cuts[1][0])), meridian(u1, posOf(cuts[0][1]), posOf(cuts[1][1]))];
  if (globalThis.process?.env?.DEBUGRING) console.log('ring mer', f.region, mers.map(m => !!m));
  if (mers.some(m => !m)) return null;
  // Partir aristas (en todas las caras que las usan).
  const splitEdge = (e, p) => {
    const m = vertices.length; vertices.push([p[0], p[1], p[2]]); const j = edges.length; edges.push({ ...edges[e], v0: m }); edges[e].v1 = m;
    if (edges[e].curve.type === 'bspline') { const [c1, c2] = splitBezierChain(edges[e].curve, p.seg, p.t); edges[e].curve = c1; edges[j].curve = c2; }
    for (const g of faces) g.loops = g.loops.map(loop => loop.flatMap(ref => ref.edge !== e ? [ref] : ref.forward ? [ref, { edge: j, forward: true }] : [{ edge: j, forward: false }, ref]));
    return m;
  };
  const ids = cuts.map(pair => pair.map(c => c.v !== undefined ? c.v : null));
  for (let i = 0; i < 2; i++) for (let k = 0; k < 2; k++) if (ids[i][k] === null) {
    // La arista pudo partirse ya: buscar de nuevo en el contorno actual.
    const c = vertexAt(f.loops[i], k ? u1 : u0); ids[i][k] = c.v !== undefined ? c.v : splitEdge(c.edge, c.p);
  }
  const M = mers.map((curve, k) => { edges.push({ v0: ids[0][k], v1: ids[1][k], curve, dev: 0, n: 0 }); return edges.length - 1; });
  const piece = (loop, from, to) => {
    const i0 = loop.findIndex(ref => startV(ref) === from); if (i0 < 0) return null;
    const out = []; for (let k = 0; k < loop.length; k++) { const ref = loop[(i0 + k) % loop.length]; out.push(ref); if (endV(ref) === to) return out; }
    return null;
  };
  const L0 = f.loops[0], L1 = f.loops[1];
  const A0 = piece(L0, ids[0][0], ids[0][1]), B0 = piece(L0, ids[0][1], ids[0][0]);
  const A1 = piece(L1, ids[1][1], ids[1][0]), B1 = piece(L1, ids[1][0], ids[1][1]);
  if (!A0 || !B0 || !A1 || !B1) return null;
  return [
    [...A0, { edge: M[1], forward: true }, ...A1, { edge: M[0], forward: false }],
    [...B0, { edge: M[0], forward: true }, ...B1, { edge: M[1], forward: false }],
  ];
}

/** Parte una B-spline de tramos de Bézier cúbicos en el tramo i, parámetro t (De Casteljau). */
function splitBezierChain(C, i, t) {
  const lerp = (a, b) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
  const [p0, p1, p2, p3] = C.ctrl.slice(i * 3, i * 3 + 4);
  const a = lerp(p0, p1), b = lerp(p1, p2), c = lerp(p2, p3), d = lerp(a, b), e = lerp(b, c), m = lerp(d, e);
  const first = C.ctrl.slice(0, i * 3).concat([p0, a, d, m]), second = [m, e, c, p3].concat(C.ctrl.slice(i * 3 + 4));
  const make = ctrl => { const n = (ctrl.length - 1) / 3, knots = [], mults = []; for (let k = 0; k <= n; k++) { knots.push(k); mults.push(k === 0 || k === n ? 4 : 3); } return { type: 'bspline', degree: 3, ctrl, knots, mults }; };
  return [make(first), make(second)];
}
