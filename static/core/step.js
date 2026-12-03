// Escritura de STEP (AP214) con caras analíticas a partir del B-rep.
import { perp, dot, sub, mul, add, cross, unit, eigSym3 } from './fit.js';

function num(x) {
  if (!Number.isFinite(x)) throw new Error('Número no válido en la geometría.');
  let s = String(+x.toPrecision(15));
  if (s.includes('e')) { let [m, e] = s.split('e'); if (!m.includes('.')) m += '.'; return m + 'E' + e; }
  return s.includes('.') ? s : s + '.';
}

export function writeStep(brep, name = 'pieza', uncertainty = 1e-6, options = {}) {
  const lines = []; let id = 0;
  const add_ = text => { lines.push(`#${++id}=${text};`); return id; };
  const pt = p => add_(`CARTESIAN_POINT('',(${num(p[0])},${num(p[1])},${num(p[2])}))`);
  const dir = d => add_(`DIRECTION('',(${num(d[0])},${num(d[1])},${num(d[2])}))`);
  const axis2 = (o, z, x) => add_(`AXIS2_PLACEMENT_3D('',#${pt(o)},#${dir(z)},#${dir(x)})`);
  const safe = String(name).replace(/[^A-Za-z0-9_ .-]/g, '_');

  const appCtx = add_(`APPLICATION_CONTEXT('core data for automotive mechanical design processes')`);
  add_(`APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#${appCtx})`);
  const prodCtx = add_(`PRODUCT_CONTEXT('',#${appCtx},'mechanical')`);
  const product = add_(`PRODUCT('${safe}','${safe}','',(#${prodCtx}))`);
  add_(`PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#${product}))`);
  const formation = add_(`PRODUCT_DEFINITION_FORMATION('','',#${product})`);
  const defCtx = add_(`PRODUCT_DEFINITION_CONTEXT('part definition',#${appCtx},'design')`);
  const definition = add_(`PRODUCT_DEFINITION('design','',#${formation},#${defCtx})`);
  const shape = add_(`PRODUCT_DEFINITION_SHAPE('','',#${definition})`);
  const mm = add_(`(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))`);
  const rad = add_(`(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))`);
  const sr = add_(`(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())`);
  const unc = add_(`UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(${num(uncertainty)}),#${mm},'distance_accuracy_value','confusion accuracy')`);
  const ctx = add_(`(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#${unc}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#${mm},#${rad},#${sr}))REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'))`);
  const origin = axis2([0, 0, 0], [0, 0, 1], [1, 0, 0]);

  const vertexIds = brep.vertices.map(p => add_(`VERTEX_POINT('',#${pt(p)})`));
  const edgeIds = brep.edges.map(e => {
    const c = e.curve; let curve;
    if (c.type === 'line') curve = add_(`LINE('',#${pt(c.p)},#${add_(`VECTOR('',#${dir(c.d)},1.)`)})`);
    else if (c.type === 'circle') curve = add_(`CIRCLE('',#${axis2(c.c, c.a, c.x)},${num(c.r)})`);
    else if (c.type === 'bspline') {
      const pts = c.ctrl.map(p => '#' + pt(p)).join(',');
      curve = add_(`B_SPLINE_CURVE_WITH_KNOTS('',${c.degree},(${pts}),.UNSPECIFIED.,.F.,.F.,(${c.mults.join(',')}),(${c.knots.map(num).join(',')}),.UNSPECIFIED.)`);
    } else throw new Error('Curva no admitida.');
    return add_(`EDGE_CURVE('',#${vertexIds[e.v0]},#${vertexIds[e.v1]},#${curve},.T.)`);
  });

  // Costura de las superficies de revolución (ángulo 0) en el lado opuesto a la cara, para que
  // su contorno no la cruce: dirección radial contraria al centro de los vértices de la cara.
  const seamAway = (o, a, f) => {
    let m = [0, 0, 0];
    for (const loop of f.loops) for (const ref of loop) for (const v of [brep.edges[ref.edge].v0, brep.edges[ref.edge].v1]) {
      const d = sub(brep.vertices[v], o), r = sub(d, mul(a, dot(d, a))), l = Math.hypot(r[0], r[1], r[2]);
      if (l > 0) m = add(m, mul(r, 1 / l));
    }
    const l = Math.hypot(m[0], m[1], m[2]);
    return l > 1e-6 ? mul(m, -1 / l) : perp(a);
  };
  // Caras que solo ocupan un sector (redondeos, medias cañas): la costura en el centro del
  // mayor hueco angular, fuera de la cara; una costura que la atraviesa la parte en dos al
  // leerla y deja aristas diminutas.
  const edgeSamples = e => {
    const c = e.curve, P0 = brep.vertices[e.v0], P1 = brep.vertices[e.v1];
    if (c.type === 'circle') {
      const y = cross(c.a, c.x), ang = p => { const d = sub(p, c.c); return Math.atan2(dot(d, y), dot(d, c.x)); };
      let t0 = ang(P0), t1 = ang(P1); if (e.v0 === e.v1) t1 = t0 + 2 * Math.PI; while (t1 <= t0) t1 += 2 * Math.PI;
      const out = []; for (let k = 0; k <= 24; k++) { const t = t0 + (t1 - t0) * k / 24; out.push(add(c.c, add(mul(c.x, c.r * Math.cos(t)), mul(y, c.r * Math.sin(t))))); }
      return out;
    }
    if (c.type === 'bspline') return c.ctrl;
    return [P0, P1];
  };
  const seamGap = (o, a, f) => {
    const e1 = perp(a), e2 = cross(a, e1), angs = [];
    for (const loop of f.loops) for (const ref of loop) for (const p of edgeSamples(brep.edges[ref.edge])) {
      const d = sub(p, o), x = dot(d, e1), y = dot(d, e2); if (Math.hypot(x, y) > 1e-9) angs.push(Math.atan2(y, x));
    }
    if (angs.length < 2) return null;
    angs.sort((p, q) => p - q);
    let best = 2 * Math.PI - (angs[angs.length - 1] - angs[0]), at = angs[angs.length - 1] + best / 2;
    for (let i = 0; i + 1 < angs.length; i++) { const g = angs[i + 1] - angs[i]; if (g > best) { best = g; at = angs[i] + g / 2; } }
    return best > 30 * Math.PI / 180 ? add(mul(e1, Math.cos(at)), mul(e2, Math.sin(at))) : null;
  };
  const seamDir = (o, a, f) => (f.seamAway ? seamAway(o, a, f) : (!globalThis.process?.env?.NOSEAM && seamGap(o, a, f)) || perp(a));
  // Toro en huso (tubo mayor que el radio del anillo): la superficie completa se corta a sí misma
  // y otros CAD la rechazan. Se escribe como superficie de revolución del arco del perfil que la
  // cara usa de verdad (misma geometría), con el arco como B-spline cúbica (tramos de Bézier).
  const spindle = (S, x, f) => {
    const a = S.a, phis = [];
    for (const loop of f.loops) for (const ref of loop) for (const p of edgeSamples(brep.edges[ref.edge])) {
      const d = sub(p, S.c), h = dot(d, a), rho = Math.hypot(...sub(d, mul(a, h)));
      phis.push(Math.atan2(h, rho - S.R));
    }
    if (phis.length < 2) return null;
    phis.sort((p, q) => p - q);
    let gap = 2 * Math.PI - (phis[phis.length - 1] - phis[0]), from = phis[0], to = phis[phis.length - 1];
    for (let i = 0; i + 1 < phis.length; i++) { const g = phis[i + 1] - phis[i]; if (g > gap) { gap = g; from = phis[i + 1]; to = phis[i] + 2 * Math.PI; } }
    // Margen de 3° a cada lado, sin llegar al eje (radio del perfil > 0).
    const m = 3 * Math.PI / 180;
    from -= m; to += m;
    // El perfil (R + r cos φ) no debe llegar al eje: recortar el arco antes de tocarlo.
    const safe = phi => S.R + S.r * Math.cos(phi) > 1e-3 * S.r;
    while (!safe(from) && from < to) from += 0.5 * Math.PI / 180;
    while (!safe(to) && to > from) to -= 0.5 * Math.PI / 180;
    for (let k = 1; k < 64; k++) if (!safe(from + (to - from) * k / 64)) return null;
    if (!(to - from > 1e-3)) return null;
    const n = Math.max(2, Math.ceil((to - from) / (15 * Math.PI / 180))), dphi = (to - from) / n, k = (4 / 3) * Math.tan(dphi / 4) * S.r;
    const P = phi => add(S.c, add(mul(x, S.R + S.r * Math.cos(phi)), mul(a, S.r * Math.sin(phi))));
    const Tg = phi => add(mul(x, -Math.sin(phi)), mul(a, Math.cos(phi)));
    const ctrl = [P(from)], knots = [0], mults = [4];
    for (let i = 0; i < n; i++) {
      const p0 = from + i * dphi, p1 = p0 + dphi;
      ctrl.push(add(P(p0), mul(Tg(p0), k)), sub(P(p1), mul(Tg(p1), k)), P(p1));
      knots.push(i + 1); mults.push(i + 1 === n ? 4 : 3);
    }
    const curve = add_(`B_SPLINE_CURVE_WITH_KNOTS('',3,(${ctrl.map(p => '#' + pt(p)).join(',')}),.UNSPECIFIED.,.F.,.F.,(${mults.join(',')}),(${knots.map(num).join(',')}),.UNSPECIFIED.)`);
    return add_(`SURFACE_OF_REVOLUTION('',#${curve},#${add_(`AXIS1_PLACEMENT('',#${pt(S.c)},#${dir(a)})`)})`);
  };
  const surface = (S, f) => {
    switch (S.type) {
      case 'plane': { const o = mul(S.n, S.d); return add_(`PLANE('',#${axis2(o, S.n, perp(S.n))})`); }
      case 'cylinder': return add_(`CYLINDRICAL_SURFACE('',#${axis2(S.p, S.a, seamDir(S.p, S.a, f))},${num(S.r)})`);
      case 'sphere': {
        // Orientación propia de cada cara esférica: casquete -> polo en su centro; anillo -> eje
        // perpendicular al anillo; la costura (meridiano 0) en el lado contrario a la cara.
        let a = [0, 0, 1], x = [1, 0, 0];
        if (!globalThis.process?.env?.NOSPHFRAME) {
          const pts = []; for (const loop of f.loops) for (const ref of loop) for (const p of edgeSamples(brep.edges[ref.edge])) pts.push(sub(p, S.c));
          let m = [0, 0, 0]; for (const p of pts) { const l = Math.hypot(...p); if (l > 0) m = add(m, mul(p, 1 / l)); }
          const lm = Math.hypot(...m);
          if (pts.length && lm > 0.3 * pts.length) a = mul(m, 1 / lm);
          else if (pts.length >= 3) {
            // Anillo: normal del plano medio de los puntos del borde.
            const o = pts.reduce((q, p) => add(q, mul(p, 1 / pts.length)), [0, 0, 0]), M3 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
            for (const p of pts) { const d = sub(p, o); for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) M3[i][j] += d[i] * d[j]; }
            a = eigSym3(M3).vectors[0];
          }
          x = perp(a);
          const g = seamGap(S.c, a, f); if (g) x = g;
        }
        return add_(`SPHERICAL_SURFACE('',#${axis2(S.c, a, x)},${num(S.r)})`);
      }
      case 'torus': {
        const x = seamDir(S.c, S.a, f);
        if (S.r > (Number(globalThis.process?.env?.SPINDLEK) || 0.98) * S.R && !globalThis.process?.env?.NOSPINDLE) { const rev = spindle(S, x, f); if (rev) return rev; }
        return add_(`TOROIDAL_SURFACE('',#${axis2(S.c, S.a, x)},${num(S.R)},${num(S.r)})`);
      }
      case 'extrusion': {
        const c = S.curve, pts = c.ctrl.map(p => '#' + pt(p)).join(',');
        const curve = add_(`B_SPLINE_CURVE_WITH_KNOTS('',${c.degree},(${pts}),.UNSPECIFIED.,.F.,.F.,(${c.mults.join(',')}),(${c.knots.map(num).join(',')}),.UNSPECIFIED.)`);
        return add_(`SURFACE_OF_LINEAR_EXTRUSION('',#${curve},#${add_(`VECTOR('',#${dir(S.d)},1.)`)})`);
      }
      case 'bspline': {
        const rows = [];
        for (let i = 0; i < S.nu; i++) { const row = []; for (let j = 0; j < S.nv; j++) { const k = (i * S.nv + j) * 3; row.push('#' + pt([S.ctrl[k], S.ctrl[k + 1], S.ctrl[k + 2]])); } rows.push('(' + row.join(',') + ')'); }
        return add_(`B_SPLINE_SURFACE_WITH_KNOTS('',${S.degree},${S.degree},(${rows.join(',')}),.UNSPECIFIED.,.F.,.F.,.F.,(${S.mu.join(',')}),(${S.mv.join(',')}),(${S.ku.map(num).join(',')}),(${S.kv.map(num).join(',')}),.UNSPECIFIED.)`);
      }
      case 'cone': {
        // Situar el origen en el extremo ancho de la cara para que el radio sea positivo.
        let h = 0;
        for (const loop of f.loops) for (const ref of loop) for (const v of [brep.edges[ref.edge].v0, brep.edges[ref.edge].v1]) h = Math.max(h, dot(sub(brep.vertices[v], S.apex), S.a));
        if (!(h > 0)) h = 1;
        return add_(`CONICAL_SURFACE('',#${axis2(add(S.apex, mul(S.a, h)), S.a, seamDir(S.apex, S.a, f))},${num(h * Math.tan(S.alpha))},${num(S.alpha)})`);
      }
    }
    throw new Error('Superficie no admitida.');
  };

  const faceIds = brep.faces.map(f => {
    if (!f.loops.length) return 0;
    const bounds = f.loops.map((loop, i) => {
      const oriented = loop.map(r => '#' + add_(`ORIENTED_EDGE('',*,*,#${edgeIds[r.edge]},${r.forward ? '.T.' : '.F.'})`)).join(',');
      const el = add_(`EDGE_LOOP('',(${oriented}))`);
      return '#' + add_(`${i === (f.outer || 0) ? 'FACE_OUTER_BOUND' : 'FACE_BOUND'}('',#${el},.T.)`);
    });
    return add_(`ADVANCED_FACE('',(${bounds.join(',')}),#${surface(f.S, f)},${f.sign > 0 ? '.T.' : '.F.'})`);
  });

  const solids = [], shellIds = brep.shells.map(shell => (shell.faces.length ? add_(`CLOSED_SHELL('',(${shell.faces.map(i => '#' + faceIds[i]).join(',')}))`) : 0));
  const voidFlag = options.voidFlag ?? '.F.';
  brep.shells.forEach((shell, c) => {
    if (!shellIds[c] || shell.parent >= 0) return;
    const voids = brep.shells.map((x, i) => (x.parent === c && shellIds[i] ? i : -1)).filter(i => i >= 0);
    if (!voids.length) { solids.push(add_(`MANIFOLD_SOLID_BREP('',#${shellIds[c]})`)); return; }
    const oriented = voids.map(i => '#' + add_(`ORIENTED_CLOSED_SHELL('',*,#${shellIds[i]},${voidFlag})`)).join(',');
    solids.push(add_(`BREP_WITH_VOIDS('',#${shellIds[c]},(${oriented}))`));
  });
  const rep = add_(`ADVANCED_BREP_SHAPE_REPRESENTATION('',(#${origin},${solids.map(s => '#' + s).join(',')}),#${ctx})`);
  add_(`SHAPE_DEFINITION_REPRESENTATION(#${shape},#${rep})`);

  const stamp = new Date().toISOString().slice(0, 19);
  return `ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('STL convertido a STEP con superficies analiticas'),'2;1');\nFILE_NAME('${safe}.step','${stamp}',(''),(''),'Conversor 3D','Conversor 3D','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n${lines.join('\n')}\nENDSEC;\nEND-ISO-10303-21;\n`;
}
void cross; void unit;
