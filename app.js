import { analyzeSymmetry, operationName, parseMoments, parsePoscar } from "./symmetry.js";
import { formatSseSne, formatTensor } from "./tensor-format.js";

const byId = (id) => document.getElementById(id);
const form = byId("analysis-form");
const poscar = byId("poscar-text");
const magnetic = byId("moments");
const fileInput = byId("poscar-file");
const legacy = byId("legacy-elements");
const status = byId("analysis-status");
const errorBox = byId("analysis-error");
const submit = byId("analyze-button");
const externalEndpoint = document.querySelector('meta[name="cslg-match-endpoint"]')?.content;
const matchEndpoint = externalEndpoint || "./api/match";
const serverMatching = document.querySelector('meta[name="cslg-matching"]')?.content === "server" &&
  (!externalEndpoint || location.origin === "https://xxxxyyy45.github.io");
byId("matching-privacy").hidden = !serverMatching;
let result = null;
let formRevision = 0;

const example = `交错磁性示例（人工结构）
1.0
5.6 0.0 0.0
0.0 4.1 0.0
0.0 0.0 20.0
Fe O S
2 2 1
Direct
0.180 0.294 0.542
0.180 0.706 0.542
0.680 0.221 0.457
0.680 0.779 0.457
0.376 0.000 0.488`;

const magneticTypes = {
  "FM/FIM": "铁磁 / 亚铁磁对称族",
  "Tτ AFM": "Tτ 反铁磁",
  "PT AFM": "PT 反铁磁",
  "Type-IV": "二维 Type-IV 共线磁性",
  "AM": "交错磁性（AM）",
  "Nonmagnetic": "零磁矩输入",
};
const descriptions = {
  "Tτ AFM": "存在翻转自旋的面内平移。无 SOC 时，全布里渊区自旋简并。",
  "PT AFM": "存在连接相反自旋的空间反演。无 SOC 时，全布里渊区自旋简并。",
  "Type-IV": "存在翻转自旋的 C₂z 或 M_z。无 SOC 时，二维布里渊区自旋简并。",
  "AM": "相反自旋由其他晶体操作连接。无 SOC 时，允许一般动量点出现自旋劈裂。",
  "Nonmagnetic": "输入磁矩在归零阈值内。对结构进行普通层群分析。",
};
const fieldText = {
  I: "Class I · 电场下二维 Type-IV。保留翻转自旋的 C₂z，无 SOC 时自旋简并。",
  II: "Class II · 电场下交错磁性。保留其他翻转自旋的面内定向对称操作。",
  III: "Class III · 电场下为亚铁磁对称族。若体系在电场下仍为半导体，可维持完全补偿。",
};
const rounded = (x, digits = 5) => Math.abs(x) < 10**(-digits)/2 ? "0" : Number(x.toFixed(digits)).toString();
const groupName = (name) => name
  .replace(/\\overline\{([^}]+)\}/g, "−$1")
  .replace(/\^\{?(-?1|2)\}?/g, (_, x) => ({ "-1": "⁻¹", "1": "¹", "2": "²" })[x])
  .replace(/_\{?([123456])\}?/g, (_, x) => "₀₁₂₃₄₅₆"[Number(x)])
  .replace(/[{}$]/g, "").replace(/\\(?:left|right|mathrm|mathbf|,|;|!)/g, "").replace(/\s+/g, " ").trim();

function structureFromForm() {
  return parsePoscar(poscar.value, legacy.value);
}

function updateCount() {
  const label = byId("atom-count");
  if (!poscar.value.trim()) {
    label.textContent = "";
    return;
  }
  try {
    const { species } = structureFromForm();
    const totals = new Map();
    for (const s of species) totals.set(s, (totals.get(s) || 0) + 1);
    label.textContent = `${species.length} 个原子 · ${[...totals].map(([s, n]) => s + n).join(" / ")}`;
  } catch {
    label.textContent = "等待读取完整的 POSCAR";
  }
}

function showError(message = "") {
  errorBox.textContent = message;
  errorBox.hidden = !message;
}

function clearResult() {
  formRevision++;
  byId("analysis-result").hidden = true;
  byId("empty-result").hidden = false;
  status.textContent = "";
  showError();
  result = null;
}

async function matchOnServer(analysis, positionTolerance) {
  if (!serverMatching || !analysis.isClosed) return null;
  const operations = analysis.operations.map(({ chi, W, t }) => ({ chi, W, t }));
  try {
    const response = await fetch(new URL(matchEndpoint, document.baseURI), {
      method: "POST",
      credentials: externalEndpoint ? "omit" : "same-origin",
      referrerPolicy: "no-referrer",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ operations, lattice: analysis.lattice, tolerance: 2 * positionTolerance }),
      signal: AbortSignal.timeout(8000),
    });
    if (response.status === 429) return { status: "rate-limited" };
    if (!response.ok) return { status: "unavailable" };
    const match = await response.json();
    if (match.status === "ambiguous" || match.status === "unmatched") return { status: match.status };
    const { No, project_group_id, display_name, color_MLG } = match.group ?? {};
    if (match.status === "matched" && Number.isInteger(No)
        && [project_group_id, display_name, color_MLG].every((value) => typeof value === "string")) {
      return { status: "matched", group: { No, project_group_id, display_name, color_MLG } };
    }
  } catch {
    // Preserve the locally computed analysis when group matching is unreachable.
  }
  return { status: "unavailable" };
}

function evidence(texts) {
  const nodes = texts.map((text) => {
    const li = document.createElement("li");
    li.textContent = text;
    return li;
  });
  byId("result-evidence").replaceChildren(...nodes);
}

function renderTensorModel(id, basis) {
  const matrix = formatTensor(basis);
  const projections = formatSseSne(basis);
  const rows = matrix.map((entries, i) => {
    const row = document.createElement("tr");
    const header = document.createElement("th");
    header.scope = "row";
    header.textContent = i === 0 ? "x" : "y";
    row.append(header);
    for (const entry of entries) {
      const cell = document.createElement("td");
      cell.textContent = entry;
      row.append(cell);
    }
    return row;
  });
  byId(id).replaceChildren(...rows);
  byId(`${id}-sse`).textContent = projections.sse;
  byId(`${id}-sne`).textContent = projections.sne;
  return { matrix, ...projections };
}

function renderTensors(transport, [a, b]) {
  byId("tensor-panel").hidden = !transport;
  if (!transport) return null;
  const unit = (v) => {
    const length = Math.hypot(...v);
    return v.map((value) => value / length);
  };
  const x = unit(a);
  const projection = b.reduce((sum, value, i) => sum + value * x[i], 0);
  const y = unit(b.map((value, i) => value - projection * x[i]));
  const axis = (v) => `(${v.map((value) => rounded(value, 4)).join(", ")})`;
  byId("tensor-frame").textContent = `x 沿自旋保持本原胞的 a 轴，y 在层内垂直 x 并指向 b 一侧。以输入 POSCAR 的笛卡尔坐标表示，x = ${axis(x)}，y = ${axis(y)}。`;
  return {
    ...transport,
    frame: { x, y },
    forms: {
      general: renderTensorModel("tensor-general", transport.general.basis),
      symmetric: renderTensorModel("tensor-symmetric", transport.basis),
    },
  };
}

function display(analysis, match, structure, options) {
  const { category, allZero, operations, isClosed, compensated, groupType, netMoment,
    primitiveIndex, primitiveAtoms, field, transport } = analysis;
  const group = match?.group;
  const haveSame = analysis.moments.filter((x) => x !== 0).every((x, _, v) => Math.sign(x) === Math.sign(v[0]));
  const observed = haveSame ? "输入的非零磁矩同向，呈铁磁排列。"
    : compensated ? "输入为反向排列，按逐原子磁矩之和判为完全补偿亚铁磁候选。"
      : "输入为反向排列，逐原子磁矩之和未补偿，呈亚铁磁排列。";
  byId("result-group").textContent = group ? groupName(group.display_name) :
    !isClosed ? "需调整容差" : allZero ? "普通层群操作集" : "cSLG 操作集";
  byId("result-parent").textContent = group
    ? allZero ? `普通层群 ${group.color_MLG}`
      : `表内编号 ${group.project_group_id} · 群构造 ${groupType} 型 · 对应色磁层群 ${group.color_MLG}`
    : groupType && isClosed ? `群构造 ${groupType} 型` : "";
  byId("result-category").textContent = isClosed ? magneticTypes[category] : "待确认";
  byId("result-detail").textContent = isClosed
    ? (category === "FM/FIM" ? `没有连接相反自旋的空间操作。${observed}` : descriptions[category])
    : "当前容差下通过的操作未组成闭合群。请调整容差后重新计算。";
  byId("result-net").textContent = `${rounded(netMoment)} μB / 输入胞`;
  byId("result-count").textContent = `${operations.length} 项 · 翻转 ${operations.filter((op) => op.chi < 0).length} 项`;
  byId("result-field").textContent = field && isClosed ? `面外电场  ${fieldText[field.class]}` : "";
  const transportText = (tensor) => `SSE ${tensor.sse ? "允许" : "禁戒"} · SNE ${tensor.sne ? "允许" : "禁戒"}`;
  byId("result-transport").textContent = transport
    ? `一般协变张量 · ${transportText(transport.general)}\n对称输运张量 · ${transportText(transport)}`
    : "";
  const transportResult = renderTensors(transport, analysis.lattice);
  const flips = [...new Set(operations.filter(({ chi }) => chi < 0).map(({ W }) => operationName(W)))];
  const notes = [
    `自旋翻转操作的空间部分  ${flips.join("、") || "无"}`,
    `自旋保持本原胞含 ${primitiveAtoms} 个原子，输入胞为其 ${primitiveIndex} 倍。面外最大原子间空隙 ${rounded(analysis.vacuumGap, 2)} Å。`,
  ];
  if (isClosed && !allZero) notes.push("完整 cSLG 还包含共线自旋的通用自旋子群。");
  if (!serverMatching && isClosed) notes.push("此版本提供输入结构的操作集，标准群名与表内编号需由服务端匹配。");
  if (match?.status === "unavailable") notes.push("暂时无法连接群名匹配服务。以下对称操作和物理分类来自浏览器计算。");
  if (match?.status === "rate-limited") notes.push("群名查询频率已达上限，请稍后重试。对称操作和磁性分类仍可查看。");
  if (match?.status === "ambiguous") notes.push("当前容差下有多个匹配群，请调整容差以确定群名和编号。");
  if (match?.status === "unmatched") notes.push("在当前容差和晶胞变换搜索范围内未找到一致的群代表。");
  evidence(notes);

  const content = document.createElement("pre");
  const columns = "χ   空间操作        W                         t (fractional)                 Δr (Å)   Δm (μB)";
  content.textContent = [columns, ...operations.map((op) => [
    (op.chi === 1 ? "+1" : "−1").padEnd(4), operationName(op.W).padEnd(14),
    op.W.map((row) => row.join(",")).join(" / ").padEnd(26),
    op.t.map((x) => rounded(x, 6)).join(", ").padEnd(29),
    rounded(op.positionError).padEnd(9), rounded(op.momentError),
  ].join(""))].join("\n");
  byId("result-operations").replaceChildren(content);
  byId("empty-result").hidden = true;
  byId("analysis-result").hidden = false;
  result = {
    schema: 1, structure: structure.title, inputAtoms: structure.species.length, tolerances: options,
    ...analysis, transport: transportResult, category: isClosed ? category : null, groupType: isClosed ? groupType : null,
    matching: match ? {
      status: match.status,
      group: group ? { row: group.No, tableId: group.project_group_id, symbol: groupName(group.display_name),
        colorMagneticLayerGroup: group.color_MLG } : null,
    } : null,
  };
}

poscar.addEventListener("input", updateCount);
legacy.addEventListener("input", updateCount);
form.addEventListener("input", () => {
  if (result || submit.disabled) clearResult();
});
fileInput.addEventListener("change", async () => {
  const file = fileInput.files[0];
  if (!file) return;
  clearResult();
  try {
    poscar.value = await file.text();
    byId("file-name").textContent = file.name;
    updateCount();
  } catch {
    showError("无法读取所选文件。");
  }
});
byId("sample-button").addEventListener("click", () => {
  clearResult();
  poscar.value = example;
  magnetic.value = "MAGMOM = 4 -4 3*0";
  fileInput.value = "";
  byId("file-name").textContent = "人工示例";
  updateCount();
});
byId("reset-button").addEventListener("click", () => {
  form.reset();
  clearResult();
  byId("file-name").textContent = "";
  updateCount();
});

form.addEventListener("submit", async (event) => {
  event.preventDefault();
  if (submit.disabled) return;
  clearResult();
  const revision = formRevision;
  submit.disabled = true;
  status.textContent = "正在识别对称操作…";
  try {
    if (!poscar.value.trim()) throw new Error("请先上传或粘贴 POSCAR。");
    const structure = structureFromForm();
    const moments = parseMoments(magnetic.value, structure.species.length);
    const options = {
      positionTolerance: byId("position-tolerance").valueAsNumber,
      momentTolerance: byId("moment-tolerance").valueAsNumber,
      zeroThreshold: byId("zero-threshold").valueAsNumber,
      netTolerance: byId("net-tolerance").valueAsNumber,
    };
    const analysis = analyzeSymmetry(structure, moments, options);
    if (serverMatching && analysis.isClosed) status.textContent = "正在匹配群名…";
    const match = await matchOnServer(analysis, options.positionTolerance);
    if (revision !== formRevision) return;
    display(analysis, match, structure, options);
    status.textContent = "分析完成";
  } catch (error) {
    status.textContent = "";
    showError(error.message);
  } finally {
    submit.disabled = false;
  }
});

byId("download-json").addEventListener("click", () => {
  if (!result) return;
  const url = URL.createObjectURL(new Blob([JSON.stringify(result, null, 2)], { type: "application/json" }));
  const a = document.createElement("a");
  a.href = url;
  a.download = "cslg-result.json";
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
});
