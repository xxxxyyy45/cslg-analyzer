const identity = [[1, 0], [0, 1]];
const epsilon = 1e-8;
const modulo = (x) => x - Math.floor(x);
const periodic = (x) => x - Math.round(x);
const dot = (u, v) => u.reduce((sum, x, i) => sum + x * v[i], 0);
const norm = (u) => Math.hypot(...u);
const scale = (u, s) => u.map((x) => x * s);
const add = (u, v) => u.map((x, i) => x + v[i]);
const sub = (u, v) => u.map((x, i) => x - v[i]);
const cross = ([x, y, z], [a, b, c]) => [y*c-z*b, z*a-x*c, x*b-y*a];
const determinant = ([[a, b], [c, d]]) => a*d-b*c;
const inverse = ([[a, b], [c, d]]) => {
  const det = a*d-b*c;
  return [[d/det, -b/det], [-c/det, a/det]];
};
const transform = (matrix, u) => matrix.map((row) => dot(row, u));
const matmul = (a, b) => a.map((r) => b[0].map((_, j) =>
  r.reduce((sum, x, i) => sum + x*b[i][j], 0)));
const transpose = (a) => a[0].map((_, i) => a.map((row) => row[i]));
const basisVector = (a, b, [x, y]) => add(scale(a, x), scale(b, y));
const numberPattern = /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?$/;
const fields = (line = "") => line.split(/[!#]/, 1)[0].trim().split(/\s+/).filter(Boolean);
function numeric(text) {
  if (!numberPattern.test(text || "")) throw new Error(`无效数值 ${text ?? "（缺失）"}`);
  const value = Number(text.replace(/[dD]/, "e"));
  if (!Number.isFinite(value)) throw new Error("数值超出范围。");
  return value;
}

export function parsePoscar(text, legacyElements = "") {
  const lines = text.replace(/^\uFEFF/, "").replace(/\r/g, "").split("\n");
  const header = fields(lines[1]).map(numeric);
  if (![1, 3].includes(header.length) || header.includes(0) ||
      (header.length === 3 && header.some((x) => x < 0))) {
    throw new Error("POSCAR 缩放行须为一个非零数值，或三个正的笛卡尔缩放因子。");
  }
  const raw = lines.slice(2, 5).map((line) => fields(line).slice(0, 3).map(numeric));
  if (raw.length !== 3 || raw.some((row) => row.length !== 3)) {
    throw new Error("POSCAR 须包含三行晶格矢量。");
  }
  const volume = Math.abs(dot(raw[0], cross(raw[1], raw[2])));
  if (volume < epsilon) throw new Error("POSCAR 晶胞体积为零。");
  const factor = header.length === 3 ? header : Array(3).fill(
    header[0] > 0 ? header[0] : Math.cbrt(-header[0] / volume));
  const lattice = raw.map((row) => row.map((v, i) => v * factor[i]));
  let cursor = 5;
  let labels = fields(lines[cursor++]);
  let counts = fields(lines[cursor]);
  if (labels.length && labels.every((x) => /^\d+$/.test(x))) {
    counts = labels;
    labels = legacyElements.trim().split(/[\s,，]+/).filter(Boolean);
  } else {
    cursor++;
  }
  if (labels.length !== counts.length || !labels.length ||
      labels.some((x) => !/^[A-Za-z][\w+-]*$/.test(x)) ||
      !counts.every((x) => /^\d+$/.test(x))) {
    throw new Error("请检查元素及原子数。VASP 4 格式须按原子数行的顺序另填元素。");
  }
  const size = counts.reduce((sum, x) => sum + Number(x), 0);
  if (size < 1 || size > 3000) throw new Error("当前支持每个输入晶胞 1–3000 个原子。");
  if (/^s/i.test(fields(lines[cursor])[0] || "")) cursor++;
  const mode = fields(lines[cursor++])[0] || "";
  if (!/^(d|c|k)/i.test(mode)) throw new Error("请指定 Direct 或 Cartesian 坐标。");
  const species = counts.flatMap((count, i) => Array(Number(count)).fill(labels[i]));
  const reciprocal = [
    cross(lattice[1], lattice[2]),
    cross(lattice[2], lattice[0]),
    cross(lattice[0], lattice[1]),
  ].map((row) => scale(row, 1 / dot(lattice[0], cross(lattice[1], lattice[2]))));
  const positions = species.map((_, i) => {
    const row = fields(lines[cursor + i]).slice(0, 3).map(numeric);
    if (row.length !== 3) throw new Error(`第 ${i + 1} 个原子的坐标缺失。`);
    if (/^d/i.test(mode)) return row;
    const cartesian = row.map((x, j) => x * factor[j]);
    return reciprocal.map((vector) => dot(vector, cartesian));
  });
  return { title: lines[0]?.trim() || "POSCAR", lattice, species, positions };
}

export function parseMoments(text, size) {
  const values = text.split(/\r?\n/).map((line) => line.split(/[!#]/, 1)[0]).join(" ")
    .replace(/^\s*MAGMOM\s*=\s*/i, "").trim().split(/[\s,，]+/).filter(Boolean);
  const moments = [];
  for (const token of values) {
    const repeated = /^(\d+)\*(.+)$/.exec(token);
    const count = repeated ? Number(repeated[1]) : 1;
    if (!Number.isSafeInteger(count) || count < 1 || moments.length + count > size) {
      throw new Error(`请填写与 POSCAR 的 ${size} 个原子一一对应的标量磁矩。`);
    }
    const value = numeric(repeated ? repeated[2] : token);
    for (let i = 0; i < count; i++) moments.push(value);
  }
  if (moments.length !== size) throw new Error(`POSCAR 有 ${size} 个原子，共读到 ${moments.length} 个磁矩。`);
  return moments;
}

function reduceBasis(a, b) {
  let u = a, v = b, i = [1, 0], j = [0, 1];
  for (let step = 0; step < 96; step++) {
    if (dot(v, v) < dot(u, u) - epsilon) {
      [u, v] = [v, u];
      [i, j] = [j, i];
    }
    const ratio = dot(u, v) / dot(u, u);
    if (Math.abs(ratio) <= 0.5 + epsilon) return { a: u, b: v, basis: transpose([i, j]) };
    const shift = Math.round(ratio);
    v = sub(v, scale(u, shift));
    j = sub(j, scale(i, shift));
  }
  throw new Error("无法约化面内晶格，请检查晶胞。");
}

function changeBasis(cell, basis) {
  const back = inverse(basis);
  const [a, b] = transpose(basis).map((v) => basisVector(cell.a, cell.b, v));
  const atoms = cell.atoms.map((atom) => {
    const [x, y] = transform(back, atom.p.slice(0, 2));
    return { ...atom, p: [modulo(x), modulo(y), atom.p[2]] };
  });
  return { ...cell, a, b, atoms, basis: matmul(cell.basis, basis) };
}

function makeSlab(structure, moments, zero) {
  const [a, b, c] = structure.lattice;
  const normal = scale(cross(a, b), 1 / norm(cross(a, b)));
  const height = dot(c, normal);
  const parallel = sub(c, scale(normal, height));
  const tilt = transform(inverse([[dot(a, a), dot(a, b)], [dot(a, b), dot(b, b)]]),
    [dot(a, parallel), dot(b, parallel)]);
  const sorted = structure.positions.map((p) => modulo(p[2])).sort((x, y) => x - y);
  let start = sorted[0], biggestGap = -1;
  for (let i = 0; i < sorted.length; i++) {
    const next = sorted[i + 1] ?? sorted[0] + 1;
    if (next - sorted[i] > biggestGap) {
      biggestGap = next - sorted[i];
      start = sorted[(i + 1) % sorted.length];
    }
  }
  const middle = start + (1 - biggestGap) / 2;
  const atoms = structure.positions.map(([x, y, z], i) => {
    let image = modulo(z);
    if (image < start - epsilon) image += 1;
    return {
      p: [modulo(x + image * tilt[0]), modulo(y + image * tilt[1]), image - middle],
      element: structure.species[i],
      moment: Math.abs(moments[i]) <= zero ? 0 : moments[i],
    };
  });
  const cell = { a, b, c: scale(normal, height), atoms, basis: identity, start, middle, tilt,
    vacuumGap: Math.abs(height) * biggestGap };
  return changeBasis(cell, reduceBasis(a, b).basis);
}

function distance(cell, delta) {
  const x = periodic(delta[0]), y = periodic(delta[1]);
  let best = Infinity;
  for (let i = -1; i <= 1; i++) {
    for (let j = -1; j <= 1; j++) {
      const v = basisVector(cell.a, cell.b, [x+i,y+j]);
      best = Math.min(best, dot(v, v));
    }
  }
  return Math.sqrt(best + (delta[2] * norm(cell.c))**2);
}

function structureIndex(cell) {
  const byElement = new Map();
  cell.atoms.forEach((atom, i) => {
    if (!byElement.has(atom.element)) byElement.set(atom.element, []);
    byElement.get(atom.element).push(i);
  });
  const anchorGroup = [...byElement.values()].sort((a, b) => a.length - b.length)[0];
  return { byElement, anchorGroup, anchor: cell.atoms[anchorGroup[0]] };
}

function compatible(left, right, sign, tol) {
  if (tol === Infinity) return true;
  if (Math.sign(left) * sign !== Math.sign(right)) return false;
  return Math.abs(sign * left - right) <= tol + epsilon;
}

function perfectMatching(edges) {
  const assigned = Array(edges.length).fill(-1);
  const order = Array.from(edges.keys()).sort((a, b) => edges[a].length - edges[b].length);
  function visit(i, seen) {
    for (const candidate of edges[i]) {
      const j = candidate.index;
      if (seen.has(j)) continue;
      seen.add(j);
      if (assigned[j] === -1 || visit(assigned[j], seen)) {
        assigned[j] = i;
        return true;
      }
    }
    return false;
  }
  for (const i of order) if (!visit(i, new Set())) return null;
  const result = Array(edges.length);
  assigned.forEach((i, j) => { result[i] = j; });
  return result;
}

function mapAtoms(cell, index, transformed, t, sign, posTol, momentTol) {
  const edges = [];
  for (let i = 0; i < cell.atoms.length; i++) {
    const atom = cell.atoms[i];
    const position = add(transformed[i], t);
    const matches = [];
    for (const j of index.byElement.get(atom.element)) {
      const target = cell.atoms[j];
      if (!compatible(atom.moment, target.moment, sign, momentTol)) continue;
      const delta = sub(position, target.p);
      if (Math.abs(delta[2]) * norm(cell.c) > posTol + epsilon) continue;
      const d = distance(cell, delta);
      if (d <= posTol + epsilon) matches.push({ index: j, d });
    }
    if (!matches.length) return null;
    matches.sort((a, b) => a.d - b.d);
    edges.push(matches);
  }
  return perfectMatching(edges);
}

function translations(cell, index, W, sign, posTol, momentTol) {
  const transformed = cell.atoms.map((atom) => transform(W, atom.p));
  const mappedAnchor = transform(W, index.anchor.p);
  const results = [];
  for (const j of index.anchorGroup) {
    const target = cell.atoms[j];
    if (!compatible(index.anchor.moment, target.moment, sign, momentTol)) continue;
    let t = sub(target.p, mappedAnchor);
    let permutation = mapAtoms(cell, index, transformed, t, sign, 2*posTol, momentTol);
    if (!permutation) continue;
    for (let k = 0; k < 2; k++) {
      let offset = [0, 0, 0];
      permutation.forEach((p, i) => {
        const d = sub(cell.atoms[p].p, add(transformed[i], t));
        offset = add(offset, [periodic(d[0]), periodic(d[1]), d[2]]);
      });
      t = add(t, scale(offset, 1 / cell.atoms.length));
      permutation = mapAtoms(cell, index, transformed, t, sign, posTol, momentTol);
      if (!permutation) break;
    }
    if (!permutation) continue;
    t = [modulo(t[0]), modulo(t[1]), t[2]];
    if (results.some((op) => distance(cell, sub(op.t, t)) <= posTol)) continue;
    let positionError = 0, momentError = 0;
    permutation.forEach((p, i) => {
      positionError = Math.max(positionError, distance(cell, sub(add(transformed[i], t), cell.atoms[p].p)));
      momentError = Math.max(momentError, Math.abs(sign * cell.atoms[i].moment - cell.atoms[p].moment));
    });
    results.push({ chi: sign, W, t, positionError, momentError });
  }
  return results;
}

const embed = (B, z) => [[...B[0], 0], [...B[1], 0], [0, 0, z]];

function primitiveCell(cell, posTol, momentTol) {
  const tr = translations(cell, structureIndex(cell), embed(identity, 1), 1, posTol, momentTol);
  const n = tr.length;
  if (n <= 1) return { ...cell, primitiveIndex: 1 };
  if (cell.atoms.length % n) throw new Error("当前容差下平移不闭合，请调整位置或磁矩容差。");
  const snapped = tr.map(({ t }) => {
    const test = t.slice(0, 2).map((x) => Math.round(x*n) / n);
    if (distance(cell, sub([...test, 0], t)) > posTol) {
      throw new Error("当前容差下平移无法约化成一致的本原晶胞。");
    }
    return test.map((x) => Math.round(modulo(x) * n));
  });
  const first = Math.min(n, ...snapped.filter(([x, y]) => y === 0 && x > 0).map(([x]) => x));
  const second = snapped.filter(([, y]) => y > 0).sort((a, b) => a[1] - b[1])[0] || [0, n];
  const B = [[first/n, second[0]/n], [0, second[1]/n]];
  if (Math.abs(determinant(B)*n - 1) > epsilon) {
    throw new Error("当前容差下平移无法约化成一致的本原晶胞。");
  }
  let reduced = changeBasis(cell, B);
  reduced = changeBasis(reduced, reduceBasis(reduced.a, reduced.b).basis);
  const unique = [];
  for (const atom of reduced.atoms) {
    if (!unique.some((other) => atom.element === other.element &&
        compatible(atom.moment, other.moment, 1, momentTol) &&
        distance(reduced, sub(atom.p, other.p)) <= posTol)) unique.push(atom);
  }
  if (unique.length * n !== cell.atoms.length) {
    throw new Error("本原晶胞中的原子轨道数与平移指数不一致，请调整容差。");
  }
  return { ...reduced, atoms: unique, primitiveIndex: n };
}

function rotations(cell, tol) {
  const a = norm(cell.a), b = norm(cell.b);
  const area = norm(cross(cell.a, cell.b));
  function vectors(length) {
    const xMax = Math.ceil((length + tol)*b / area);
    const yMax = Math.ceil((length + tol)*a / area);
    if (xMax > 160 || yMax > 160) throw new Error("晶胞面内长宽比过大，建议先约化输入晶胞。");
    const ans = [];
    for (let x = -xMax; x <= xMax; x++) {
      for (let y = -yMax; y <= yMax; y++) {
        const v = basisVector(cell.a, cell.b, [x, y]);
        if (Math.abs(norm(v) - length) <= tol) ans.push({ x, y, v });
      }
    }
    return ans;
  }
  const diagonal = norm(add(cell.a, cell.b));
  const rotations = [];
  const second = vectors(b);
  for (const u of vectors(a)) {
    for (const v of second) {
      if (Math.abs(u.x*v.y-u.y*v.x) !== 1) continue;
      if (Math.abs(norm(add(u.v, v.v)) - diagonal) > tol) continue;
      rotations.push([[u.x, v.x], [u.y, v.y]]);
    }
  }
  return rotations;
}

function operations(cell, posTol, momentTol, nonmagnetic = false) {
  const index = structureIndex(cell);
  const out = [];
  for (const B of rotations(cell, posTol)) {
    for (const z of [1, -1]) {
      const W = embed(B, z);
      out.push(...translations(cell, index, W, 1, posTol, momentTol));
      if (!nonmagnetic) out.push(...translations(cell, index, W, -1, posTol, momentTol));
    }
  }
  return out;
}

function closed(cell, operations, tol) {
  const lookup = new Map();
  const key = (sign, W) => `${sign}:${W.flat().join(",")}`;
  for (const op of operations) {
    const id = key(op.chi, op.W);
    if (!lookup.has(id)) lookup.set(id, []);
    lookup.get(id).push(op.t);
  }
  for (const u of operations) {
    for (const v of operations) {
      const translations = lookup.get(key(u.chi*v.chi, matmul(u.W, v.W)));
      if (!translations) return false;
      const composed = add(transform(u.W, v.t), u.t);
      if (!translations.some((t) => distance(cell, sub(t, composed)) <= 2*tol + epsilon)) return false;
    }
  }
  return true;
}

export function operationName(W) {
  const A = W.slice(0, 2).map((row) => row.slice(0, 2));
  const tr = A[0][0] + A[1][1], det = determinant(A), z = W[2][2];
  if (tr === 2 && det === 1) return z === 1 ? "E / τ" : "M_z";
  if (tr === -2 && det === 1) return z === 1 ? "C₂z" : "P";
  if (det === -1) return z === 1 ? "M_⊥z" : "C₂∥";
  const order = { "-1": 3, 0: 4, 1: 6 }[tr];
  if (!order) return "W";
  return z === 1 ? `C${order}z` : `M_z C${order}z`;
}

export function classify(operations) {
  const flips = operations.filter((op) => op.chi === -1).map((op) => operationName(op.W));
  if (!flips.length) return "FM/FIM";
  if (flips.includes("E / τ")) return "Tτ AFM";
  if (flips.includes("P")) return "PT AFM";
  if (flips.includes("C₂z") || flips.includes("M_z")) return "Type-IV";
  return "AM";
}

function nullSpace(rows, width) {
  const reduced = rows.map((r) => [...r]), pivots = [];
  for (let col = 0; col < width; col++) {
    const pivot = reduced.findIndex((r, i) => i >= pivots.length && Math.abs(r[col]) > 1e-7);
    if (pivot < 0) continue;
    const i = pivots.length;
    [reduced[i], reduced[pivot]] = [reduced[pivot], reduced[i]];
    reduced[i] = scale(reduced[i], 1/reduced[i][col]);
    reduced.forEach((row, j) => {
      if (j !== i) reduced[j] = sub(row, scale(reduced[i], row[col]));
    });
    pivots.push(col);
  }
  return Array.from({ length: width }, (_, i) => i).filter((i) => !pivots.includes(i)).map((free) => {
    const v = Array(width).fill(0);
    v[free] = 1;
    pivots.forEach((p, i) => { v[p] = Math.abs(reduced[i][free]) > 1e-7 ? -reduced[i][free] : 0; });
    return v;
  });
}

function transport(cell, operations) {
  const ex = scale(cell.a, 1/norm(cell.a));
  const perpendicular = sub(cell.b, scale(ex, dot(cell.b, ex)));
  const ey = scale(perpendicular, 1/norm(perpendicular));
  const H = [[dot(cell.a, ex), dot(cell.b, ex)], [dot(cell.a, ey), dot(cell.b, ey)]];
  const Hinv = inverse(H);
  const components = [[[1, 0], [0, 0]], [[0, 1], [0, 0]], [[0, 0], [1, 0]], [[0, 0], [0, 1]]];
  const rows = operations.flatMap(({ W, chi }) => {
    const R = matmul(matmul(H, W.slice(0, 2).map((row) => row.slice(0, 2))), Hinv);
    // Project each near-isometry onto O(2) before solving the exact tensor constraints.
    const det = determinant(R) > 0 ? 1 : -1;
    const x = R[0][0] + det * R[1][1], y = R[1][0] - det * R[0][1];
    const len = Math.hypot(x, y);
    const Q = [[x/len, -det*y/len], [y/len, det*x/len]];
    return transpose(components.map((tensor) => {
      const mapped = matmul(matmul(Q, tensor), transpose(Q));
      return sub(scale(mapped.flat(), chi), tensor.flat());
    }));
  });
  function tensorResult(basis) {
    const nonzero = (terms) => terms.some((x) => Math.abs(x) > 1e-7);
    return {
      sse: basis.some(([a,b,c,d]) => nonzero([a, d, b+c])),
      sne: basis.some(([a,b,c,d]) => nonzero([a-d, b, c])),
      basis,
    };
  }
  const symmetric = tensorResult(nullSpace([...rows, [0, 1, -1, 0]], 4));
  const general = tensorResult(nullSpace(rows, 4));
  return { ...symmetric, general, componentOrder: ["xx", "xy", "yx", "yy"] };
}

export function analyzeSymmetry(structure, moments, options = {}) {
  const { positionTolerance = 0.01, momentTolerance = 0.05, zeroThreshold = 0.01,
    netTolerance = 0.05 } = options;
  if (moments.length !== structure.positions.length || moments.some((value) => !Number.isFinite(value))) {
    throw new Error("请为每个原子提供一个有限的标量磁矩。");
  }
  if (![positionTolerance, momentTolerance, zeroThreshold, netTolerance].every((v) => Number.isFinite(v) && v >= 0)
      || positionTolerance <= 0 || positionTolerance > 0.2) {
    throw new Error("位置容差须大于 0 且不超过 0.2 Å。磁矩容差须为非负数。");
  }
  const slab = makeSlab(structure, moments, zeroThreshold);
  const allZero = slab.atoms.every((atom) => atom.moment === 0);
  const cell = primitiveCell(slab, positionTolerance, momentTolerance);
  const ops = operations(cell, positionTolerance, momentTolerance, allZero);
  const netMoment = moments.reduce((sum, m) => sum + m, 0);
  const effectiveNet = slab.atoms.reduce((sum, atom) => sum + atom.moment, 0);
  const compensated = Math.abs(effectiveNet / cell.primitiveIndex) <= netTolerance;
  const isClosed = closed(cell, ops, positionTolerance);
  const category = allZero ? "Nonmagnetic" : classify(ops);
  const groupType = allZero ? null : category === "Tτ AFM" ? "IV" : category === "FM/FIM" ? "I" : "III";
  let field = null;
  if (category === "PT AFM") {
    const surviving = ops.filter((op) => op.W[2][2] === 1);
    const fieldCategory = classify(surviving);
    field = { category: fieldCategory, class: fieldCategory === "Type-IV" ? "I" : fieldCategory === "AM" ? "II" : "III" };
  }
  // Use the group-averaged metric to remove cell strain within the chosen tolerance.
  const lattice = [cell.a, cell.b, cell.c];
  const pointOperations = [...new Map(ops.map((op) => [op.W.flat().join(","), op.W])).values()];
  const gram = [[dot(cell.a, cell.a), dot(cell.a, cell.b)], [dot(cell.a, cell.b), dot(cell.b, cell.b)]];
  let invariant = [[0,0],[0,0]];
  for (const W of pointOperations) {
    const S = W.slice(0,2).map((row) => row.slice(0,2));
    const mapped = matmul(matmul(transpose(S), gram), S);
    invariant = invariant.map((row,i) => add(row, scale(mapped[i], 1/pointOperations.length)));
  }
  const x = Math.sqrt(invariant[0][0]), y = invariant[0][1]/x;
  const isometricCell = { a: [x,0,0], b: [y,Math.sqrt(Math.max(0,invariant[1][1]-y*y)),0] };
  return {
    operations: ops, lattice, basis: cell.basis, originShiftZ: cell.middle, cTilt: cell.tilt,
    vacuumGap: cell.vacuumGap, primitiveIndex: cell.primitiveIndex, primitiveAtoms: cell.atoms.length,
    isClosed, category, groupType, allZero, field,
    netMoment, effectiveNet, compensated, moments: slab.atoms.map((a) => a.moment),
    transport: allZero || !isClosed ? null : transport(isometricCell, ops),
  };
}
