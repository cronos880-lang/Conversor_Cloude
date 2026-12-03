// Zonas de formas libres: regiones que no encajan en superficies analíticas (y que de otro modo
// acabarían en facetas) se agrupan por vecindad y se sustituyen por una única cara B-spline.
import { fitBspline } from './bspline.js';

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
  const tryGroup = group => {
    const zone = group.flatMap(r => tris.get(r)); if (zone.length < 8 || zone.length > MAX_TRIS) return false;
    const inZone = new Set(group);
    // Esquinas del contorno: vértices donde cambia la cara vecina.
    const outNext = new Map(), outReg = new Map();
    for (const t of zone) for (let k = 0; k < 3; k++) {
      const h = t * 3 + k, o = reg[(adj[h] / 3) | 0]; if (inZone.has(o)) continue;
      outNext.set(T[h], T[t * 3 + (k + 1) % 3]); outReg.set(T[h], o);
    }
    const corners = new Set();
    for (const [a, b] of outNext) if (outReg.has(b) && outReg.get(b) !== outReg.get(a)) corners.add(b);
    const fit = fitBspline(mesh, zone, tol, { corners });
    if (!fit) return false;
    const id = prims.length;
    prims.push({ S: fit.S, sign: fit.sign, res: fit.res, bspline: true, from: group.map(r => prims[r].S.type) });
    for (const t of zone) reg[t] = id;
    for (const r of group) done.add(r);
    return true;
  };
  // Primero cada grupo conexo entero; si no admite una superficie, sus partes curvas y, por
  // último, cada región por separado.
  for (const g of groups(regions)) {
    if (tryGroup(g) || g.length === 1) continue;
    const curved = new Set(g.filter(r => prims[r].S.type !== 'plane'));
    for (const c of groups(curved)) if (!tryGroup(c) && c.length > 1) for (const r of c) tryGroup([r]);
  }
  return done;
}
