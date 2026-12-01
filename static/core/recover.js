// Segunda oportunidad para las zonas sin reconocer. El reconocedor crece regiones a partir de
// triángulos semilla; con mallas de triángulos largos (paredes de un aro con vértices solo arriba
// y abajo) puede no llegar a detectar una superficie simple y la deja en facetas. Aquí cada zona
// conexa de facetas se ajusta entera a un cilindro, una esfera o un cono, y si encaja pasa a ser
// esa superficie.
import { fitCylinder, fitSphere, fitConeFromNormals, refine, dist, normalAt, cross, sub, norm, dot, mul } from './fit.js';

/** Mejor cilindro, esfera o cono para un conjunto de triángulos (o null). */
export function fitSimple(mesh, comp, tol) {
  const { V, T } = mesh, P = v => [V[v * 3], V[v * 3 + 1], V[v * 3 + 2]];
    const vs = new Set(); for (const t of comp) for (let j = 0; j < 3; j++) vs.add(T[t * 3 + j]);
    const pts = [...vs].map(P), nrm = [], cen = [];
    for (const t of comp) { const a = P(T[t * 3]), b = P(T[t * 3 + 1]), c = P(T[t * 3 + 2]), n = cross(sub(b, a), sub(c, a)), l = norm(n); if (l > 0) { nrm.push(mul(n, 1 / l)); cen.push(mul([a[0] + b[0] + c[0], a[1] + b[1] + c[1], a[2] + b[2] + c[2]], 1 / 3)); } }
    // Una zona casi plana no es una superficie curva: se deja como está.
    let spread = 0; for (const n of nrm) spread = Math.max(spread, 1 - Math.abs(dot(n, nrm[0])));
    if (spread < 1e-3) return null;
    const cands = [];
    try { const C = fitCylinder(pts, nrm); if (C) cands.push(refine(C, pts, 1)); } catch { /* sin ajuste */ }
    try { const Sp = fitSphere(pts); if (Sp) cands.push(refine(Sp, pts, 1)); } catch { /* sin ajuste */ }
    try { const Co = fitConeFromNormals(pts, nrm); if (Co) cands.push(refine(Co, pts, 1)); } catch { /* sin ajuste */ }
    let best = null;
    for (const S of cands) {
      if (!S || !['cylinder', 'sphere', 'cone'].includes(S.type)) continue;
      const w = pts.reduce((m, p) => Math.max(m, Math.abs(dist(S, p))), 0);
      // Las normales de los triángulos deben seguir a la superficie.
      let agree = 0; for (let k = 0; k < nrm.length; k++) agree += Math.abs(dot(nrm[k], normalAt(S, cen[k]))) > 0.9 ? 1 : 0;
      if (w <= 1.5 * tol && agree >= 0.95 * nrm.length && (!best || w < best.w)) best = { S, w };
    }
    if (!best) return null;
    let s = 0; for (let k = 0; k < nrm.length; k++) s += dot(nrm[k], normalAt(best.S, cen[k]));
    return { S: best.S, w: best.w, sign: s >= 0 ? 1 : -1 };
}

export function recoverFacets(mesh, seg, minTris = 12) {
  const { V, T, adj, nt } = mesh, { reg, prims, tol } = seg;
  const isF = t => prims[reg[t]].facet;
  const P = v => [V[v * 3], V[v * 3 + 1], V[v * 3 + 2]];
  const seen = new Uint8Array(nt); let made = 0;
  for (let t0 = 0; t0 < nt; t0++) {
    if (seen[t0] || !isF(t0)) continue;
    const comp = [t0]; seen[t0] = 1;
    for (let k = 0; k < comp.length; k++) { const t = comp[k]; for (let j = 0; j < 3; j++) { const u = (adj[t * 3 + j] / 3) | 0; if (adj[t * 3 + j] >= 0 && !seen[u] && isF(u)) { seen[u] = 1; comp.push(u); } } }
    if (comp.length < minTris) continue;
    const fit = fitSimple(mesh, comp, tol); if (!fit) continue;
    const id = prims.length; prims.push({ S: fit.S, sign: fit.sign, res: fit.w, recovered: true });
    for (const t of comp) reg[t] = id;
    made++;
  }
  return made;
}
