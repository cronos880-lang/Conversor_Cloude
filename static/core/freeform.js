// Zonas de formas libres: regiones que no encajan en superficies analíticas (y que de otro modo
// acabarían en facetas) se agrupan por vecindad y se sustituyen por una única cara B-spline.
import { fitBspline } from './bspline.js';
import { eigSym3 } from './fit.js';

const MAX_TRIS = 30000;

/**
 * Sustituye por caras B-spline los grupos conexos de `regions` que admiten una superficie
 * dentro de la tolerancia. Devuelve las regiones originales que quedaron cubiertas.
 */
export function toBspline(mesh, seg, regions) {
  const { T, adj, nt } = mesh, { reg, prims, tol } = seg, done = new Set();
  if (!regions.size || globalThis.process?.env?.NOBSPLINE) return done;
  const tris = new Map(); for (const r of regions) tris.set(r, []);
  for (let t = 0; t < nt; t++) { const l = tris.get(reg[t]); if (l) l.push(t); }
  const nb = new Map(); for (const r of regions) nb.set(r, new Set());
  for (const [r, list] of tris) for (const t of list) for (let k = 0; k < 3; k++) { const q = reg[(adj[t * 3 + k] / 3) | 0]; if (q !== r && regions.has(q)) nb.get(r).add(q); }
  const groups = (set) => {
    const seen = new Set(), out = [];
    for (const r0 of set) {
      if (seen.has(r0)) continue;
      const g = [r0]; seen.add(r0);
      for (let i = 0; i < g.length; i++) for (const q of nb.get(g[i])) if (set.has(q) && !seen.has(q)) { seen.add(q); g.push(q); }
      out.push(g);
    }
    return out;
  };
  // Triángulos de fuera de la zona rodeados por completo por ella (agujeros), hasta `cap`.
  const enclosed = (zoneSet, cap) => {
    const seen = new Set(), out = [];
    for (const t of zoneSet) for (let k = 0; k < 3; k++) {
      const w = (adj[t * 3 + k] / 3) | 0; if (zoneSet.has(w) || seen.has(w)) continue;
      const comp = [w]; seen.add(w); let open = false;
      for (let i = 0; i < comp.length && !open; i++) for (let j = 0; j < 3; j++) {
        const u = (adj[comp[i] * 3 + j] / 3) | 0; if (zoneSet.has(u) || seen.has(u)) continue;
        seen.add(u); comp.push(u); if (comp.length > cap) { open = true; break; }
      }
      if (!open) out.push(...comp);
    }
    return out;
  };
  // Ajuste de un conjunto de triángulos: true si queda cubierto por caras B-spline.
  const fitZone = (zone, inZone, group) => {
    // Esquinas del contorno: vértices donde cambia la cara vecina.
    const outNext = new Map(), outReg = new Map(), zoneSet = new Set(zone);
    for (const t of zone) for (let k = 0; k < 3; k++) {
      const h = t * 3 + k, w = (adj[h] / 3) | 0; if (zoneSet.has(w)) continue;
      outNext.set(T[h], T[t * 3 + (k + 1) % 3]); outReg.set(T[h], inZone.has(reg[w]) ? -1 : reg[w]);
    }
    const corners = new Set();
    for (const [a, b] of outNext) if (outReg.has(b) && outReg.get(b) !== outReg.get(a)) corners.add(b);
    let fit = fitBspline(mesh, zone, tol, { corners });
    // Zona con agujeros (p. ej. un anillo alrededor de una cara pequeña): la superficie se ajusta
    // sobre la zona con los agujeros rellenos; la cara conserva su contorno interior.
    if (!fit && !globalThis.process?.env?.NOHOLEFILL) {
      const holes = enclosed(zoneSet, zone.length);
      if (holes.length) fit = fitBspline(mesh, zone.concat(holes), tol, { corners });
    }
    if (!fit) return null;
    return { S: fit.S, alt: fit.alt, sign: fit.sign, res: fit.res, bspline: true, from: group.map(r => prims[r].S.type) };
  };
  const commit = (parts, group) => {
    for (const { zone, prim } of parts) { const id = prims.length; prims.push(prim); for (const t of zone) reg[t] = id; }
    for (const r of group) done.add(r);
    return true;
  };
  // Zona en anillo o tubo (no es un disco): se corta en sectores alrededor de su eje.
  const sectors = (zone, inZone, group) => {
    const { V, N, A } = mesh, c = [0, 0, 0]; let w = 0;
    const cen = t => { const a = T[t * 3] * 3, b = T[t * 3 + 1] * 3, d = T[t * 3 + 2] * 3; return [(V[a] + V[b] + V[d]) / 3, (V[a + 1] + V[b + 1] + V[d + 1]) / 3, (V[a + 2] + V[b + 2] + V[d + 2]) / 3]; };
    for (const t of zone) { const p = cen(t); for (let i = 0; i < 3; i++) c[i] += A[t] * p[i]; w += A[t]; }
    for (let i = 0; i < 3; i++) c[i] /= w;
    // Eje: dirección en la que menos varían las normales (como en un cilindro).
    const M = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (const t of zone) for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) M[i][j] += A[t] * N[t * 3 + i] * N[t * 3 + j];
    const e = eigSym3(M).vectors, ax = e[0], e1 = e[2], e2 = [ax[1] * e1[2] - ax[2] * e1[1], ax[2] * e1[0] - ax[0] * e1[2], ax[0] * e1[1] - ax[1] * e1[0]];
    const ang = zone.map(t => { const p = cen(t), d = [p[0] - c[0], p[1] - c[1], p[2] - c[2]]; return Math.atan2(d[0] * e2[0] + d[1] * e2[1] + d[2] * e2[2], d[0] * e1[0] + d[1] * e1[1] + d[2] * e1[2]); });
    for (const k of [2, 3, 4, 6]) for (const off of [0, Math.PI / k]) {
      const parts = [];
      for (let s = 0; s < k; s++) {
        const sub = zone.filter((t, i) => { let a = ang[i] + Math.PI - off; a = ((a % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI); return Math.floor(a / (2 * Math.PI / k)) === s; });
        const prim = sub.length >= 8 ? fitZone(sub, inZone, group) : null;
        if (!prim) break;
        parts.push({ zone: sub, prim });
      }
      if (parts.length === k) return parts;
    }
    return null;
  };
  const tryGroup = group => {
    const zone = group.flatMap(r => tris.get(r)); if (zone.length < 8 || zone.length > MAX_TRIS) return false;
    const inZone = new Set(group), prim = fitZone(zone, inZone, group);
    if (prim) return commit([{ zone, prim }], group);
    const parts = sectors(zone, inZone, group);
    return parts ? commit(parts, group) : false;
  };
  // Primero cada grupo conexo entero; si no admite una superficie, sus partes curvas y, por
  // último, cada región por separado.
  for (const g of groups(regions)) {
    if (tryGroup(g) || g.length === 1) continue;
    const curved = new Set(g.filter(r => prims[r].S.type !== 'plane'));
    for (const c of groups(curved)) if (!tryGroup(c) && c.length > 1) for (const r of c) tryGroup([r]);
    for (const r of g) if (!done.has(r) && !curved.has(r)) tryGroup([r]);
  }
  // Región curva que sigue sin superficie: unida a una cara curva vecina (que también se
  // sustituye), empezando por la que comparte más borde.
  if (!globalThis.process?.env?.NOBSUNION) for (const r of regions) {
    if (done.has(r) || prims[r].S.type === 'plane') continue;
    const share = new Map();
    for (const t of tris.get(r)) for (let k = 0; k < 3; k++) { const q = reg[(adj[t * 3 + k] / 3) | 0]; if (q !== r) share.set(q, (share.get(q) || 0) + 1); }
    const near = [...share].filter(([q]) => !done.has(q) && prims[q] && !prims[q].facet && !prims[q].bspline && !['plane', 'bspline'].includes(prims[q].S.type)).sort((a, b) => b[1] - a[1]).slice(0, 3);
    for (const [q] of near) {
      if (!tris.has(q)) { const l = []; for (let t = 0; t < nt; t++) if (reg[t] === q) l.push(t); tris.set(q, l); }
      if (tris.get(q).length + tris.get(r).length > MAX_TRIS) continue;
      if (tryGroup([r, q])) break;
    }
  }
  return done;
}
