// Validación del STEP con Open CASCADE (WebAssembly): solidez, volumen y caras defectuosas.

const PLAIN = !!globalThis.process?.env?.PLAINGPROP;
/** Volumen o área con integración adaptativa (más lenta, pero fiable con contornos complejos). */
function precise(oc, shape, volume) {
  const g = new oc.GProp_GProps();
  try {
    if (volume) oc.BRepGProp.VolumePropertiesGK(shape, g, 1e-4, true, true, false, false, false);
    else oc.BRepGProp.SurfaceProperties(shape, g, 1e-4, false);
    return g.Mass();
  } finally { g.delete(); }
}

const key = p => `${Math.round(p[0] * 1e5)},${Math.round(p[1] * 1e5)},${Math.round(p[2] * 1e5)}`;

/**
 * Lee el STEP con Open CASCADE y lo compara con el B-rep generado.
 * Devuelve { valid, volume, area, faces, bad } donde `bad` es el conjunto de
 * regiones cuya cara no es válida, falta o no tiene el área esperada.
 */
export function validate(oc, stepText, brep, regionArea, ref = null) {
  const E = oc.TopAbs_ShapeEnum, done = oc.IFSelect_ReturnStatus.IFSelect_RetDone;
  oc.FS.writeFile('/check.step', stepText);
  const reader = new oc.STEPControl_Reader(), progress = new oc.Message_ProgressRange();
  let shape = null, edgeUse = new Map();
  const result = { valid: false, volume: 0, area: 0, faces: 0, bad: new Set(), reason: new Map(), readable: false };
  try {
    if (reader.ReadFile('/check.step') !== done || !reader.TransferRoots(progress)) return result;
    shape = reader.OneShape();
    result.readable = true;
    const check = new oc.BRepCheck_Analyzer(shape, true, false, false);
    result.valid = check.IsValid(); check.delete();
    const props = new oc.GProp_GProps();
    oc.BRepGProp.VolumeProperties(shape, props, true, false, false); result.volume = props.Mass();
    oc.BRepGProp.SurfaceProperties(shape, props, false, false); result.area = props.Mass();
    props.delete();
    // La integración rápida de Open CASCADE se equivoca con caras de contorno complejo (bordes
    // B-spline largos): si no cuadra con la malla, se repite con integración adaptativa.
    if (ref && !PLAIN && Math.abs(result.volume - ref.volume) > 0.02 * Math.abs(ref.volume)) result.volume = precise(oc, shape, true);
    if (ref && !PLAIN && Math.abs(result.area - ref.area) > 0.02 * ref.area) result.area = precise(oc, shape, false);

    // Vértices del B-rep -> caras que los usan.
    const vertexFaces = new Map();
    brep.faces.forEach((f, i) => { for (const loop of f.loops) for (const ref of loop) for (const v of [brep.edges[ref.edge].v0, brep.edges[ref.edge].v1]) {
      const k = key(brep.vertices[v]); let set = vertexFaces.get(k); if (!set) vertexFaces.set(k, set = new Set()); set.add(i);
    } });
    const got = new Float64Array(brep.faces.length), seen = new Uint8Array(brep.faces.length);
    // Aristas libres: las que solo usa una cara indican que la envolvente no cierra.
    edgeUse = new Map(); // hash -> [{ edge, count, faces }]
    const useEdge = (edge, faceIndex, reversedFace) => {
      const asEdge = oc.TopoDS.Edge(edge), degenerated = oc.BRep_Tool.Degenerated(asEdge); asEdge.delete();
      if (degenerated) { edge.delete(); return; }
      const ends = []; const ev = new oc.TopExp_Explorer(edge, E.TopAbs_VERTEX, E.TopAbs_SHAPE);
      for (; ev.More(); ev.Next()) { const cur = ev.Current(), vert = oc.TopoDS.Vertex(cur), p = oc.BRep_Tool.Pnt(vert); ends.push(key([p.X(), p.Y(), p.Z()])); p.delete(); vert.delete(); cur.delete(); }
      ev.delete();
      const h = ends.sort().join('|'); let list = edgeUse.get(h); if (!list) edgeUse.set(h, list = []);
      const o = edge.Orientation().value; void reversedFace;
      for (const item of list) if (item.edge.IsSame(edge)) { item.count++; item.faces.add(faceIndex); item.orients.push(o); edge.delete(); return; }
      list.push({ edge, count: 1, faces: new Set([faceIndex]), orients: [o] });
    };
    const faceRegion = [];
    let slack0 = 0.02; for (const a of regionArea) slack0 += 5e-4 * a;
    const ex = new oc.TopExp_Explorer(shape, E.TopAbs_FACE, E.TopAbs_SHAPE);
    let index = 0; const unmatched = [];
    for (; ex.More(); ex.Next(), index++) {
      const curFace = ex.Current(), face = oc.TopoDS.Face(curFace); curFace.delete();
      const g = new oc.GProp_GProps(); oc.BRepGProp.SurfaceProperties(face, g, false, false);
      let area = g.Mass(); g.delete();
      const fc = new oc.BRepCheck_Analyzer(face, true, false, false), ok = fc.IsValid(); fc.delete();
      const ee = new oc.TopExp_Explorer(face, E.TopAbs_EDGE, E.TopAbs_SHAPE);
      const rev = face.Orientation().value === 1;
      for (; ee.More(); ee.Next()) useEdge(ee.Current(), index, rev);
      ee.delete();
      const votes = new Map(); let nv = 0;
      const vx = new oc.TopExp_Explorer(face, E.TopAbs_VERTEX, E.TopAbs_SHAPE);
      for (; vx.More(); vx.Next()) {
        const cur = vx.Current(), vert = oc.TopoDS.Vertex(cur), p = oc.BRep_Tool.Pnt(vert); vert.delete(); cur.delete(); nv++;
        const set = vertexFaces.get(key([p.X(), p.Y(), p.Z()])); p.delete();
        if (set) for (const i of set) votes.set(i, (votes.get(i) || 0) + 1);
      }
      vx.delete();
      let best = -1, score = 0, tie = false;
      for (const [i, c] of votes) { if (c > score) { best = i; score = c; tie = false; } else if (c === score) tie = true; }
      if (tie) {
        // Desempate: la cara candidata con área más parecida.
        let diff = Infinity;
        for (const [i, c] of votes) if (c === score) { const d = Math.abs(regionArea[brep.faces[i].region] - area) + (seen[i] ? 1e30 : 0); if (d < diff) { diff = d; best = i; } }
      }
      if (best >= 0 && !PLAIN) { const want = regionArea[brep.faces[best].region]; if (Math.abs(area - want) > 0.03 * want + slack0) area = precise(oc, face, false); }
      face.delete();
      if (best < 0) { unmatched.push({ ok, area }); continue; }
      faceRegion[index] = brep.faces[best].region;
      seen[best] = 1; got[best] += area;
      if (!ok) { result.bad.add(brep.faces[best].region); result.reason.set(brep.faces[best].region, 'cara'); }
    }
    ex.delete();
    result.faces = index; result.free = 0;
    for (const list of edgeUse.values()) for (const item of list) if (item.count === 1) {
      result.free++;
      // Solo se señala la cara más pequeña de las que tocan la arista libre: suele ser la defectuosa,
      // y así no se degradan superficies grandes sanas.
      let pick = -1;
      for (const f of item.faces) if (faceRegion[f] !== undefined && (pick < 0 || regionArea[faceRegion[f]] < regionArea[pick])) pick = faceRegion[f];
      if (pick >= 0) { result.bad.add(pick); if (!result.reason.has(pick)) result.reason.set(pick, 'libre'); }
    }
    // Las aristas libres solo sirven para localizar caras; la validez la deciden el
    // analizador y el volumen (una envolvente abierta da volumen nulo).
    // Área por región (las dos mitades de una esfera o toro completos comparten región).
    let total = 0; for (const a of regionArea) total += a;
    const slack = 5e-4 * total + 0.02;
    const byRegion = new Map();
    brep.faces.forEach((f, i) => { if (!f.loops.length) return; const e = byRegion.get(f.region) || { area: 0, seen: true }; e.area += got[i]; e.seen = e.seen && !!seen[i]; byRegion.set(f.region, e); });
    // Caras cuyos bordes son todos curvas exactas (arcos y rectas): su área real puede diferir más de
    // la de sus triángulos (en un contacto tangente la malla reparte la franja con las vecinas).
    const exactRegion = new Map();
    for (const f of brep.faces) { if (!f.loops.length) continue; const ok = f.loops.every(l => l.every(r => { const e = brep.edges[r.edge]; return !e.poly && (e.curve.type === 'circle' || e.curve.type === 'line'); })); exactRegion.set(f.region, (exactRegion.get(f.region) ?? true) && ok); }
    // Diferencias de área menores (por debajo del margen), de mayor a menor: si el volumen no
    // cuadra sin ninguna cara señalada, son las sospechosas.
    result.mismatch = [...byRegion].filter(([r, e]) => e.seen && Math.abs(e.area - regionArea[r]) > 0.03 * regionArea[r] + slack)
      .map(([r, e]) => [r, e.area - regionArea[r]]).sort((a, b) => Math.abs(b[1]) - Math.abs(a[1]));
    for (const [region, e] of byRegion) {
      const want = regionArea[region], rel = exactRegion.get(region) ? 0.5 : 0.2;
      if (e.seen && (e.area < 0 || e.area > 2.5 * want + slack)) (result.gross = result.gross || new Set()).add(region);
      // Área negativa: la cara se lee al revés (Onshape la interpreta como su complemento).
      if (!e.seen || e.area < -1e-9 || Math.abs(e.area - want) > rel * want + slack) { result.bad.add(region); if (!result.reason.has(region)) result.reason.set(region, 'area'); (result.why = result.why || []).push([region, e.seen, +want.toFixed(4), +e.area.toFixed(4)]); }
    }
    result.unmatched = unmatched.length;
    return result;
  } catch (error) {
    result.error = typeof error === 'number' ? 'excepción del motor CAD' : String(error.message || error);
    return result;
  } finally {
    for (const list of edgeUse.values()) for (const item of list) item.edge.delete();
    if (shape) shape.delete();
    reader.delete(); progress.delete();
    try { oc.FS.unlink('/check.step'); } catch { /* ya eliminado */ }
  }
}

/**
 * Reescribe el STEP con el escritor de Open CASCADE. Añade las curvas en el espacio de
 * parámetros y las costuras de las superficies periódicas (toros, esferas, cilindros), que
 * otros CAD (Parasolid/Onshape) necesitan para interpretar bien el contorno de esas caras.
 * Devuelve el texto nuevo o null si falla.
 */
export function reexport(oc, stepText) {
  const done = oc.IFSelect_ReturnStatus.IFSelect_RetDone;
  const reader = new oc.STEPControl_Reader(), writer = new oc.STEPControl_Writer(), progress = new oc.Message_ProgressRange();
  try {
    oc.FS.writeFile('/final_in.step', stepText);
    if (reader.ReadFile('/final_in.step') !== done || !reader.TransferRoots(progress)) return null;
    const shape = reader.OneShape();
    const ok = writer.Transfer(shape, oc.STEPControl_StepModelType.STEPControl_AsIs, true, progress) === done && writer.Write('/final_out.step') === done;
    shape.delete();
    if (!ok) return null;
    // El STEP reescrito debe volver a leerse como sólido válido; si no, se conserva el original.
    const back = new oc.STEPControl_Reader();
    try {
      if (back.ReadFile('/final_out.step') !== done || !back.TransferRoots(progress)) return null;
      const s2 = back.OneShape(), check = new oc.BRepCheck_Analyzer(s2, true, false, false), valid = check.IsValid();
      check.delete(); s2.delete();
      if (!valid) return null;
    } finally { back.delete(); }
    return oc.FS.readFile('/final_out.step', { encoding: 'utf8' });
  } catch { return null; } finally {
    reader.delete(); writer.delete(); progress.delete();
    for (const f of ['/final_in.step', '/final_out.step']) { try { oc.FS.unlink(f); } catch { /* no existe */ } }
  }
}
