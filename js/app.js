// COPD explorer: views and drawing. Results are asked for in two ways in each tab: by result (a group, then a meta-analysis or
// comparison) or by one gene or gene set across every result. Built on the atlas explorer (autoimmune-atlas explorer/site/js/app.js, read 2026-12-02):
// its helpers, table, CSV download, gene search, UMAP drawing, colour selector, home page, differential expression page
// (table and gene panel), gene set heatmap and composition panels are copied and changed only where this study needs it:
// four tissues instead of one atlas, comparisons and meta-analysis groups instead of three contrasts, and the figures'
// labels, order and colours (explorer/figure_meta.R). Data formats and decoding: data.js; data build: explorer/build_data.py.
import { loadBytes, loadJSON, loadRange, parseCells, parseGene, rowsOf } from "./data.js";

const main = document.getElementById("main");
const S = { meta: null, cells: {}, geneIndex: {}, genes: new Map(), de: {}, rows: {}, comp: null, gsea: null };
const TITLE = "Navigating the scRNA-seq Landscape in COPD: An Integrative Meta-Analysis and Interactive Atlas for Reproducible Research";
const LEAD = "Analysis of 14 single-cell RNA-seq cohorts of chronic obstructive pulmonary disease from lung parenchyma, distal airway, bronchoalveolar lavage and blood. Differential expression, pathway enrichment and cell-type composition for each comparison and for the meta-analyses.";
let ZERO, RAMP, POS, NEG, COMP, COMP_POS; // set from meta.json: the figures' colours (figure_style.R)
const NOT_TESTED = "#e0e0e0";

// ---------- small helpers (atlas) ----------
function el(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v === undefined || v === null) continue;
    if (k === "class") e.className = v;
    else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else e.setAttribute(k, v);
  }
  for (const k of kids.flat()) if (k !== null && k !== undefined && k !== false) e.append(k.nodeType ? k : document.createTextNode(String(k)));
  return e;
}
const svgNS = "http://www.w3.org/2000/svg";
function sv(tag, attrs = {}, text) {
  const e = document.createElementNS(svgNS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text !== undefined) e.textContent = text;
  return e;
}
const missing = (v) => v === null || v === undefined || (typeof v === "number" && Number.isNaN(v));
const sig = (p) => !missing(p) && p < 0.05;
function num(v, d = 3) { return missing(v) ? "" : typeof v === "number" ? v.toFixed(d) : String(v); }
function pval(v) { return missing(v) ? "" : v === 0 ? "0" : v < 1e-3 ? v.toExponential(1) : v.toFixed(3); }
function hex(c) { return [1, 3, 5].map((i) => parseInt(c.slice(i, i + 2), 16)); }
function mix(stops, t) {
  t = Math.max(0, Math.min(1, t));
  const s = stops.map(hex), x = t * (s.length - 1), i = Math.min(s.length - 2, Math.floor(x)), f = x - i;
  return `rgb(${s[i].map((v, j) => Math.round(v + (s[i + 1][j] - v) * f)).join(",")})`;
}
// CHANGED: the diverging scale of the figures (vik without its pale middle, COMP_RAMP at COMP_POS, figure_style.R and
// fig_groups.R) in place of the atlas's white-centred Lab ramp
function divColour(v, lim) {
  const t = (Math.max(-lim, Math.min(lim, v)) + lim) / (2 * lim);
  let i = 0; while (i < COMP_POS.length - 2 && t > COMP_POS[i + 1]) i++;
  const a = hex(COMP[i]), b = hex(COMP[i + 1]), f = Math.max(0, Math.min(1, (t - COMP_POS[i]) / Math.max(1e-9, COMP_POS[i + 1] - COMP_POS[i])));
  return `rgb(${a.map((v, j) => Math.round(v + (b[j] - v) * f)).join(",")})`;
}
const SET_LABEL = new Map();
const prettySet = (s) => SET_LABEL.get(s) || s; // CHANGED: pw_label() of scripts/lib/labels.R, from figure_meta.R
function fail(e) { main.replaceChildren(el("p", { class: "err" }, `Error: ${e.message}`)); console.error(e); }
function setActive(view) { document.querySelectorAll("nav a").forEach((a) => a.classList.toggle("active", a.dataset.view === view)); }
let redraw = null;
window.addEventListener("resize", () => { if (redraw) redraw(); });

// ---------- tissues, comparisons and cell types (CHANGED: four tissues; comparisons from figure_meta.R) ----------
const tissueOf = (t) => S.meta.tissues.find((x) => x.tissue === t);
const columns = () => rowsOf(S.meta.comparisons).map((c, i) => ({ ...c, index: i }));
const columnsOf = (t) => columns().filter((c) => c.tissue === t);
const colName = (c) => (c.kind === "meta" ? `${c.group_label}, meta-analysis` : `${c.group_label}, ${c.label}`);
const isMeta = (c) => c.kind === "meta";
function ctOrder(t, names) { // the tissue's cell types in Fig 3's order, others after them
  const order = tissueOf(t).cell_types, rank = (c) => (order.includes(c) ? order.indexOf(c) : order.length);
  return [...names].sort((a, b) => rank(a) - rank(b) || (a < b ? -1 : 1));
}
const H = { tissue: "parenchyma", colourBy: "Cell type", root: null, maps: null, name: null, de: null, gene: null, seq: 0, redraw: null, filterGene: null };

// ---------- data on demand ----------
async function getCells(t) {
  if (!S.cells[t]) { const [b] = await Promise.all([loadBytes(`data/${t}/cells.bin.gz`), getGeneIndex(t)]); S.cells[t] = parseCells(b); }
  return S.cells[t];
}
// CHANGED (COPD, 2026-12-03): the tissue's gene index, loaded with its cells: gene i is bytes off[i] to off[i + 1] - 1 of the
// parts genes_<k>.bin laid end to end, in the part k with parts[k] <= off[i] < parts[k + 1] (genes.parts)
function getGeneIndex(t) {
  const u64 = (b) => Array.from(new BigUint64Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)), Number);
  if (!S.geneIndex[t]) S.geneIndex[t] = Promise.all([loadBytes(`data/${t}/genes.idx`), loadBytes(`data/${t}/genes.parts`)]).then(([a, b]) => ({ off: u64(a), parts: u64(b) }));
  return S.geneIndex[t];
}
async function getDE(t) { // CHANGED: one file per tissue, every column of the tissue (build_data.py)
  if (!S.de[t]) {
    const d = await loadJSON(`data/${t}/de.json.gz`);
    const cols = columnsOf(t), rows = d.row_gene.map((g, i) => ({ gene: d.genes[g], cell_type: d.cell_types[d.row_ct[i]] }));
    const rank = new Map(ctOrder(t, d.cell_types).map((c, i) => [c, i]));
    rows.forEach((r) => { r.ct_rank = rank.get(r.cell_type); });
    cols.forEach((c, j) => {
      const x = d.columns[String(c.index)]; if (!x) return;
      x.row.forEach((ri, k) => { rows[ri][`a${j}`] = x.a[k]; rows[ri][`p${j}`] = x.p[k]; });
    });
    const byGene = new Map(); rows.forEach((r, i) => { if (!byGene.has(r.gene)) byGene.set(r.gene, []); byGene.get(r.gene).push(i); });
    S.de[t] = { rows, cols, byGene, cellTypes: ctOrder(t, d.cell_types), genes: d.genes, lower: new Map(d.genes.map((g) => [g.toLowerCase(), g])) };
  }
  return S.de[t];
}
async function getComposition() { if (!S.comp) S.comp = rowsOf(await loadJSON("data/composition.json.gz")); return S.comp; }
async function getGSEA() { if (!S.gsea) S.gsea = rowsOf(await loadJSON("data/gsea.json.gz")); return S.gsea; }
async function getGene(t, i) {
  const k = `${t}/${i}`;
  if (!S.genes.has(k)) {
    const { off, parts } = await getGeneIndex(t);   // CHANGED (COPD, 2026-12-03): one record of its part by a range request
    let pk = 0; while (pk + 1 < parts.length - 1 && parts[pk + 1] <= off[i]) pk++;   // the part holding the record
    const g = parseGene(await loadRange(`data/${t}/genes_${pk}.bin`, off[i] - parts[pk], off[i + 1] - parts[pk]));
    const sorted = Float32Array.from(g.val).sort();
    g.cap = sorted.length ? sorted[Math.max(0, Math.ceil(0.99 * sorted.length) - 1)] : 0; // 99th percentile of expressing cells
    if (!(g.cap > 0)) g.cap = g.vmax;
    g.order = Array.from(g.val.keys()).sort((a, b) => g.val[a] - g.val[b]);
    g.unmeasured = new Set((tissueOf(t).gene_unmeasured || {})[String(i)] || []); // cohort codes that did not measure the gene (2026-12-03)
    S.genes.set(k, g);
  }
  return S.genes.get(k);
}
function geneIndex(t, symbol) { // CHANGED: per tissue
  const tt = tissueOf(t);
  if (!tt.lower) tt.lower = new Map(tt.genes.map((g, i) => [g.toLowerCase(), i]));
  return tt.lower.get(symbol.toLowerCase());
}
const dn = (g) => (S.meta.gene_symbols && S.meta.gene_symbols[g]) || g; // CHANGED: the HGNC symbol of a gene named by its Ensembl ID
function allGenes() { if (!S.allGenes) S.allGenes = [...new Set(S.meta.tissues.flatMap((t) => t.genes))].sort(); return S.allGenes; }

// ---------- tables (atlas; CHANGED: groups may hold several header rows) ----------
function table(columns, rows, { limit = 2000, sortKey = null, sortDir = 1, compact = false, tall = false, height = null, maxHeight = null, fill = false, rank = null, onRowClick = null, isSelected = null, groups = null, onSort = null } = {}) {
  let key = sortKey, dir = sortDir, trs = [];
  const wrap = el("div");
  const rowClass = (row) => (onRowClick ? (isSelected && isSelected(row) ? "click sel" : "click") : null);
  wrap.highlight = () => { for (const [tr, row] of trs) tr.className = rowClass(row); };
  const groupRows = !groups ? [] : Array.isArray(groups[0]) ? groups : [groups];
  function draw() {
    let r = rows;
    if (key || rank) {
      r = rows.slice().sort((a, b) => {
        if (rank) { const d = rank(a) - rank(b); if (d) return d; }
        if (!key) return 0;
        const x = a[key], y = b[key];
        if (x === y) return 0;
        if (missing(x)) return 1;
        if (missing(y)) return -1;
        return (x < y ? -1 : 1) * dir;
      });
    }
    const head = el("tr", {}, columns.map((c) => el("th", {
      class: [c.left ? "l" : "", c.gs ? "gs" : "", c.colClass || ""].filter(Boolean).join(" "), title: "Click to sort",
      onclick: () => { if (key === c.key) dir = -dir; else { key = c.key; dir = 1; } draw(); if (onSort) onSort(trs.map(([, row]) => row)); },
    }, c.label.split("\n").flatMap((line, i) => (i ? [el("br"), line] : [line])), key === c.key ? (dir > 0 ? " ▲" : " ▼") : "")));
    trs = [];
    const body = r.slice(0, limit).map((row) => {
      const tr = el("tr", { class: rowClass(row), tabindex: onRowClick ? 0 : null, onclick: onRowClick ? () => onRowClick(row) : null,
        onkeydown: onRowClick ? (e) => { if (e.key === "Enter") onRowClick(row); } : null }, columns.map((c) =>
        el("td", { class: [c.left ? "l" : "", c.gs ? "gs" : "", c.colClass || "", c.cls ? c.cls(row) : ""].filter(Boolean).join(" ") || null, title: c.title ? c.title(row) : null },
          c.fmt ? c.fmt(row[c.key], row) : row[c.key])));
      trs.push([tr, row]);
      return tr;
    });
    wrap.replaceChildren(el("div", { class: ["tablewrap", compact && !fill ? "fit" : "", tall ? "tall" : ""].filter(Boolean).join(" "), style: height ? `height:${height}px;max-height:none` : maxHeight ? `max-height:${maxHeight}px` : null },
      el("table", { class: [compact ? "compact" : "", fill ? "fill" : ""].filter(Boolean).join(" ") || null },
        el("thead", {}, groupRows.map((gr) => el("tr", { class: "group" }, gr.map((g) => el("th", { colspan: g.span, class: ["group", g.label ? "" : "blank", g.label ? "gs" : ""].filter(Boolean).join(" ") }, g.label)))), head),
        el("tbody", {}, body))));
  }
  draw();
  return wrap;
}
function downloadCSV(name, columns, rows) {
  const q = (v) => {
    if (missing(v)) return "";
    const s = String(v);
    return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const text = [columns.map((c) => q(c.label)).join(","), ...rows.map((r) => columns.map((c) => q(c.get ? c.get(r) : r[c.key])).join(","))].join("\n");
  const a = el("a", { href: URL.createObjectURL(new Blob([text], { type: "text/csv" })), download: name });
  document.body.append(a); a.click(); a.remove();
}

// ---------- gene search (atlas; CHANGED: the genes of every tissue) ----------
function searchBox(initial, onPick, { items = null, show = null, label = "Gene symbol", placeholder = null, onClear = null } = {}) {
  // CHANGED: the example comes from the data (meta.examples, build_data.py part results)
  placeholder = placeholder || `Gene symbol, e.g. ${dn(S.meta.examples.gene)}`;
  show = show || (items ? (x) => x : dn);
  // CHANGED: any list (genes, or gene sets shown by their labels); an empty box calls onClear (back to the result view)
  const genes = items || allGenes(), lower = new Map(genes.map((g) => [show(g).toLowerCase(), g]));
  const input = el("input", { type: "text", placeholder, value: initial ? show(initial) : "", autocomplete: "off", spellcheck: "false", "aria-label": label });
  const box = el("div", { class: "suggest", style: "display:none" });
  const go = (g) => { box.style.display = "none"; onPick(g); };
  const submit = () => {
    const q = input.value.trim();
    if (!q) { if (onClear) onClear(); return; }
    if (lower.has(q.toLowerCase())) return go(lower.get(q.toLowerCase()));
    const h = box.querySelector("div");
    go(h ? lower.get(h.textContent.toLowerCase()) || h.textContent : q);
  };
  input.addEventListener("input", () => {
    const q = input.value.trim().toLowerCase();
    if (!q) { box.style.display = "none"; if (onClear) onClear(); return; }
    const rank = (g) => { const x = show(g).toLowerCase(); return x === q ? 0 : x.startsWith(q) ? 1 : 2; };
    const hits = genes.filter((g) => show(g).toLowerCase().includes(q)).sort((a, b) => rank(a) - rank(b) || (show(a) < show(b) ? -1 : show(a) > show(b) ? 1 : 0)).slice(0, 30);
    box.replaceChildren(...hits.map((g) => el("div", { onmousedown: () => go(g) }, show(g))));
    box.style.display = hits.length ? "block" : "none";
  });
  input.addEventListener("keydown", (e) => { if (e.key === "Enter") submit(); });
  input.addEventListener("blur", () => setTimeout(() => { box.style.display = "none"; }, 150));
  const node = el("div", { class: "searchbox" }, input, box, el("button", { onclick: submit }, "Show"));
  node.input = input;
  return node;
}

// ---------- UMAP drawing (atlas; CHANGED: one drawing order and bounds per tissue) ----------
const ORDER = {};
function perm(n) {
  const p = new Uint32Array(n); for (let i = 0; i < n; i++) p[i] = i;
  let s = 42;
  for (let i = n - 1; i > 0; i--) { s = (Math.imul(s, 1664525) + 1013904223) >>> 0; const j = s % (i + 1); [p[i], p[j]] = [p[j], p[i]]; }
  return p;
}
function frame(canvas, cells) {
  const dpr = window.devicePixelRatio || 1, w = canvas.clientWidth || 500;
  canvas.width = Math.round(w * dpr); canvas.height = Math.round(w * dpr);
  const ctx = canvas.getContext("2d");
  ctx.fillStyle = "#fff"; ctx.fillRect(0, 0, canvas.width, canvas.height);
  if (!cells.bounds) {
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let i = 0; i < cells.n; i++) { x0 = Math.min(x0, cells.x[i]); x1 = Math.max(x1, cells.x[i]); y0 = Math.min(y0, cells.y[i]); y1 = Math.max(y1, cells.y[i]); }
    cells.bounds = { x0, x1, y0, y1 };
  }
  const { x0, x1, y0, y1 } = cells.bounds;
  const pad = 0.03 * canvas.width, sc = (canvas.width - 2 * pad) / Math.max(x1 - x0, y1 - y0);
  const ox = (canvas.width - 2 * pad - (x1 - x0) * sc) / 2, oy = (canvas.height - 2 * pad - (y1 - y0) * sc) / 2;
  const r = Math.max(1.5, 1.7 * dpr * Math.min(1, w / 600) + 0.3);
  if (!cells.order) cells.order = perm(cells.n);
  const f = { ctx, r, order: cells.order, px: (i) => pad + ox + (cells.x[i] - x0) * sc - r / 2, py: (i) => canvas.height - pad - oy - (cells.y[i] - y0) * sc - r / 2 };
  canvas._frame = f;   // CHANGED 2026-12-03: kept for the hover label
  return f;
}
const FADE = "#f3f3f3";
function drawCategories(canvas, cells, codes, colors, focus = -1, hi = -1) {
  // focus: a cell type (the Cell type filter); hi: one category of the colouring (the legend entry under the pointer, 2026-12-03);
  // cells outside either are drawn grey
  const { ctx, px, py, r, order } = frame(canvas, cells);
  const on = (i) => (focus < 0 || cells.cellType[i] === focus) && (hi < 0 || codes[i] === hi);
  if (focus >= 0 || hi >= 0) { ctx.fillStyle = FADE; for (const i of order) if (!on(i)) ctx.fillRect(px(i), py(i), r, r); }
  for (const i of order) {
    if (!on(i)) continue;
    ctx.fillStyle = colors[codes[i]]; ctx.fillRect(px(i), py(i), r, r);
  }
}
// CHANGED 2026-12-03: the hover label of a UMAP: the cell type of the cell under the pointer, with its colour
function attachHover(canvas, tArg, cellsArg, labelOf = null) {   // labelOf(i): [colour, text] of cell i (home UMAP: the Colour by choice)
  let tip = null, pending = false;
  const hide = () => { if (tip) tip.style.display = "none"; };
  canvas.addEventListener("mouseleave", hide);
  canvas.addEventListener("mousemove", (e) => {
    if (pending) return; pending = true;
    requestAnimationFrame(() => {
      pending = false;
      const f = canvas._frame; if (!f) return;
      const t = typeof tArg === "function" ? tArg() : tArg, cells = typeof cellsArg === "function" ? cellsArg() : cellsArg;   // getters: the home UMAP's tissue changes
      if (!cells) return;
      const b = canvas.getBoundingClientRect(), k = canvas.width / b.width;
      const mx = (e.clientX - b.left) * k, my = (e.clientY - b.top) * k, lim = (6 * k) ** 2;
      let best = -1, bd = lim;
      for (let i = 0; i < cells.n; i++) { const dx = f.px(i) + f.r / 2 - mx, dy = f.py(i) + f.r / 2 - my, d = dx * dx + dy * dy; if (d < bd) { bd = d; best = i; } }
      if (best < 0) return hide();
      const tt = tissueOf(t), ct = cells.cellType[best], [col, txt] = labelOf ? labelOf(best) : [tt.cell_type_colors[ct], tt.cell_types[ct]];
      if (!tip) { tip = el("div", { class: "umaptip" }); canvas.parentNode.style.position = "relative"; canvas.parentNode.append(tip); }
      tip.replaceChildren(el("span", { class: "key", style: `background:${col}` }), txt);
      tip.style.left = `${canvas.offsetLeft + (e.clientX - b.left) + 12}px`; tip.style.top = `${canvas.offsetTop + (e.clientY - b.top) + 12}px`;
      tip.style.display = "block";
    });
  });
}
function drawExpression(canvas, cells, gene, focus = -1) {
  const { ctx, px, py, r, order } = frame(canvas, cells);
  const un = gene.unmeasured || new Set();   // CHANGED (COPD, 2026-12-03): cells of cohorts that did not measure the gene are not drawn
  const inFocus = (i) => !un.has(cells.dataset[i]) && (focus < 0 || cells.cellType[i] === focus);
  if (focus >= 0) { ctx.fillStyle = FADE; for (const i of order) if (!inFocus(i) && !un.has(cells.dataset[i])) ctx.fillRect(px(i), py(i), r, r); }
  ctx.fillStyle = ZERO;
  for (const i of order) if (inFocus(i)) ctx.fillRect(px(i), py(i), r, r);
  const lut = Array.from({ length: 101 }, (_, k) => mix(RAMP, k / 100));
  for (const k of gene.order) {
    const i = gene.idx[k];
    if (!inFocus(i)) continue;
    ctx.fillStyle = lut[Math.round(Math.min(1, gene.val[k] / gene.cap) * 100)];
    ctx.fillRect(px(i), py(i), r, r);
  }
}
function legend(labels, colors) {
  return el("div", { class: "legend" }, labels.map((l, i) => el("span", {}, el("span", { class: "key", style: `background:${colors[i]}` }), l)));
}
function categoryChoice(t, cells, v) { // CHANGED: cohorts in place of datasets; the tissue's own lists
  const tt = tissueOf(t);
  return v === "Condition" ? [cells.condition, S.meta.conditions, S.meta.condition_colors]
    : v === "Cohort" ? [cells.dataset, tt.cohorts, tt.cohort_colors] : [cells.cellType, tt.cell_types, tt.cell_type_colors];
}
// a UMAP by category and its legend (the categories present), on Differential expression and Home
function paintCategories(canvas, leg, t, cells, v, focus = () => -1) {
  const [codes, labels, colors] = categoryChoice(t, cells, v);
  drawCategories(canvas, cells, codes, colors, focus());
  const present = new Set(codes), idx = labels.map((_, i) => i).filter((i) => present.has(i));
  const lg = legend(idx.map((i) => labels[i]), idx.map((i) => colors[i]));
  // CHANGED 2026-12-03: hovering a legend entry highlights that category, the other cells grey; leaving restores the colours
  Array.from(lg.children).forEach((item, q) => {
    item.addEventListener("mouseenter", () => drawCategories(canvas, cells, codes, colors, focus(), idx[q]));
    item.addEventListener("mouseleave", () => drawCategories(canvas, cells, codes, colors, focus()));
  });
  leg.replaceChildren(lg);
}
function colourChoice(canvas, t, cells, focus = () => -1) {
  const select = el("select", { "aria-label": "Colour by" }, ["Cell type", "Cohort", "Condition"].map((v) => el("option", { value: v }, v)));
  select.value = H.colourBy;
  const leg = el("div", { class: "legendbox" });
  const draw = () => paintCategories(canvas, leg, t, cells, select.value, focus);
  select.addEventListener("change", () => { H.colourBy = select.value; draw(); });
  return { select, leg, draw };
}
function tissueSelect(onChange) { // CHANGED (new): the tissue, kept across pages
  const s = el("select", { "aria-label": "Tissue" }, S.meta.tissues.map((t) => el("option", { value: t.tissue }, t.label)));
  s.value = H.tissue;
  s.addEventListener("change", () => { H.tissue = s.value; onChange(s.value); });
  return s;
}

// ---------- home (atlas; CHANGED: cohorts in place of datasets, a tissue selector over the UMAP) ----------
const PREVIEW_H = 154;
function accessionLinks(acc) {
  const out = [];
  for (const m of acc.matchAll(/GSE\d+/g)) out.push(el("a", { href: `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${m[0]}`, target: "_blank", rel: "noopener" }, m[0]));
  const z = acc.match(/Zenodo (\d+)/); if (z) out.push(el("a", { href: `https://doi.org/10.5281/zenodo.${z[1]}`, target: "_blank", rel: "noopener" }, `Zenodo ${z[1]}`));
  const x = acc.match(/CELLxGENE collection ([0-9a-f-]+)/); if (x) out.push(el("a", { href: `https://cellxgene.cziscience.com/collections/${x[1]}`, target: "_blank", rel: "noopener" }, "CELLxGENE"));
  return out.length ? out.flatMap((a, i) => (i ? [", ", a] : [a])) : acc;
}
// CHANGED (2026-12-02): one table of the studies in place of the atlas's summary numbers, UMAP and datasets table: a row per
// comparison of a cohort, by tissue and comparison in the figures' order, a comparison's meta-analysis first; Tissue and
// Comparison once per block; every row opens Differential expression with that tissue, study and comparison
const designHref = (t, study, key) => `#/de/${encodeURIComponent(t)}/${encodeURIComponent(study)}/${encodeURIComponent(key)}`;
function studiesTable() {
  const coh = new Map(S.meta.cohort_table.map((r) => [r.label, r])), nd = S.meta.comparison_donors;
  const ext = (href, text) => el("a", { href, target: "_blank", rel: "noopener", onclick: (e) => e.stopPropagation() }, text);
  const accLinks = (acc) => { const a = accessionLinks(acc); return Array.isArray(a) ? a.map((x) => (typeof x === "string" ? x : (x.addEventListener("click", (e) => e.stopPropagation()), x))) : a; };
  const head = el("tr", {}, ["Tissue", "Comparison", "Cohort", "Cases", "Controls", "Accession"].map((h, k) => el("th", { class: k < 3 || k > 4 ? "l" : null }, h)));   // no Reference column: the cohort links to its article (2026-12-03)
  const groups = groupsOf("comparisons"), rows = [];
  // cohorts contributing to more than one comparison get a superscript a (2026-12-03), with a note under the table
  const nCmp = new Map();
  for (const c of rowsOf(S.meta.comparisons)) if (c.kind === "comparison") nCmp.set(c.label, (nCmp.get(c.label) || 0) + 1);
  const cohortName = (label) => (nCmp.get(label) > 1 ? [label, el("sup", {}, "a")] : label);
  // blocks: each tissue once, its comparisons in the figures' order (the control vs control comparison last)
  for (const t of S.meta.tissues.map((x) => x.tissue)) {
    groups.filter((g) => g.tissues.includes(t)).forEach((g, gi) => {
      const cs = g.cols.filter((c) => c.tissue === t), metas = cs.filter((c) => c.kind !== "comparison"), cmps = cs.filter((c) => c.kind === "comparison");
      let ri = 0;
      const row = (study, cohortCell, cases, controls, acc, meta = false) => {
        // the separator starts at the first column whose value changes: a new tissue (full width, darker), a new comparison
        // (from Comparison), a new cohort (from Cohort); none under the Tissue and Comparison cells inside a block
        // (from Comparison), a new cohort (from Cohort); none under the Tissue and Comparison cells inside a block; the
        // meta-analysis row, last in its block, under a slightly darker line from Cohort (2026-12-03)
        const level = gi === 0 && ri === 0 ? (rows.length ? "tissue" : "") : ri === 0 ? "comparison" : meta ? "meta" : "cohort";
        const from = level === "tissue" ? 0 : level === "comparison" ? 1 : level === "cohort" || level === "meta" ? 2 : 99;
        const cls = (k, base) => [base, k >= from ? (level === "tissue" ? "sep2" : "sep") : ""].filter(Boolean).join(" ");   // the meta-analysis row: the same thin line (2026-12-03)
        const cells = [gi === 0 && ri === 0 ? tissueOf(t).label : "", ri === 0 ? g.label : "", meta ? el("a", { href: designHref(t, study, g.key) }, cohortCell) : cohortCell, cases, controls, acc];
        // the meta-analysis label spans Cohort to Accession (2026-12-03), so it never widens the Cohort column; it wraps
        const tds = meta ? [...cells.slice(0, 2).map((v, k) => el("td", { class: cls(k, k === 1 ? "l cmp" : "l") || null }, v)), el("td", { class: cls(2, "l metalabel"), colspan: 4 }, cells[2])]
          : cells.map((v, k) => el("td", { class: cls(k, k === 3 || k === 4 ? "" : k === 1 ? "l cmp" : "l") || null }, v));
        rows.push(el("tr", { class: "click", tabindex: 0, onclick: () => { location.hash = designHref(t, study, g.key); },
          onkeydown: (e) => { if (e.key === "Enter") location.hash = designHref(t, study, g.key); } }, tds));
        ri++;
      };
      for (const c of cmps) {
        const r = coh.get(c.label), n = nd[c.id] || ["", ""];
        // a control vs control comparison (panel B): no cases; its two control groups in the order of its label (2026-12-03)
        const ctrl = c.panel === "B";
        // the cohort's name links to its article (DOI), in a new tab (2026-12-03)
        const name = cohortName(c.label);
        row(c.label, r && r.doi ? ext(`https://doi.org/${r.doi}`, name) : name, ctrl ? "–" : n[0], ctrl ? `${n[0]} vs ${n[1]}` : n[1], r ? el("span", {}, accLinks(r.accession)) : "");
      }
      for (const m of metas) row("meta", `Meta-analysis of ${cmps.length} cohorts: ${cmps.map((c) => c.label).join(", ")}`, "", "", "", true);
    });
  }
  return el("div", { class: "studies" }, el("div", {}, el("table", {}, el("thead", {}, head), el("tbody", {}, rows)),
    el("div", { class: "tablenote" }, el("sup", {}, "a"), " Cohort contributing to more than one comparison.")));
}
// the home UMAP (2026-12-03): one map of about 420 px, its legend under it (2026-12-21, as on Differential expression); Tissue and Colour by; the hover label names the cell's
// category in the chosen colouring; the gene page's cell data (data/<tissue>/cells)
function homeUmap() {
  const canvas = el("canvas", { class: "umap homeumap", "aria-label": "UMAP of the tissue's cells" });
  const tSel = el("select", { "aria-label": "Tissue" }, S.meta.tissues.map((x) => el("option", { value: x.tissue }, x.label)));
  const cSel = el("select", { "aria-label": "Colour by" }, ["Cell type", "Cohort", "Condition"].map((v) => el("option", { value: v }, v)));
  tSel.value = H.tissue;
  let cur = null, seq = 0;
  const leg = el("div", { class: "legendbox" }), paint = () => { if (cur) paintCategories(canvas, leg, cur.t, cur.cells, cSel.value); };
  attachHover(canvas, () => cur && cur.t, () => cur && cur.cells, (i) => { const [codes, labels, colors] = categoryChoice(cur.t, cur.cells, cSel.value); return [colors[codes[i]], labels[codes[i]]]; });
  const load = async () => {
    const t = tSel.value, k = ++seq, cells = await getCells(t);
    if (k !== seq) return;
    cur = { t, cells }; paint();
  };
  tSel.addEventListener("change", load); cSel.addEventListener("change", paint);
  const node = el("div", { class: "homeumapblock" }, el("div", { class: "optrow" }, el("label", {}, "Tissue ", tSel), el("label", {}, "Colour by ", cSel)),
    el("div", { class: "umapwrap" }, canvas), leg);
  return { node, load, paint };
}
async function viewHome() {
  const pDE = el("canvas", { class: "previewumap", "aria-label": "Preview of Differential expression" });
  const pGS = el("div", { class: "previewplot" }), pCO = el("div", { class: "previewplot" });
  const hu = homeUmap();
  const card = (href, name, preview) => el("a", { class: "card", href },
    el("div", { class: "preview" }, preview), el("div", { class: "cardname" }, el("span", {}, name), el("span", { class: "arrow" }, "→")));
  main.replaceChildren(
    el("h1", { class: "hometitle" }, TITLE),
    el("p", { class: "homelead" }, LEAD),
    el("div", { class: "hometable" }, studiesTable(), hu.node),   // the table and, on its right, the UMAP (2026-12-03)
    el("div", { class: "cards" },
      card("#/de", "Differential expression", pDE), card("#/gene-sets", "Pathway enrichment", pGS), card("#/composition", "Cell-type composition", pCO)));
  const t0 = S.meta.tissues[0].tissue, cells = await getCells(t0);
  redraw = () => { drawCategories(pDE, cells, cells.cellType, tissueOf(t0).cell_type_colors); hu.paint(); };
  redraw();
  await hu.load();
  const [gsea, comp] = await Promise.all([getGSEA(), getComposition()]);
  // the first column, and the first group of composition panels, that has results (an empty one drew nothing, 2026-12-03)
  const c0 = groupsOf("comparisons").flatMap((g) => g.cols).find((c) => gsea.some((r) => r.column === c.index));
  const g0 = groupsOf("composition_columns").find((g) => g.cols.some((p) => compDrawn(comp, p).length));
  if (!c0 || !g0) console.error(`home previews: no ${!c0 ? "gene set" : "composition"} results match data/meta.json`);
  if (!c0) return;
  const hm = heatmapSVG(gsea, c0, { labels: false });
  hm.setAttribute("class", "previewsvg"); hm.setAttribute("width", "100%"); hm.setAttribute("height", PREVIEW_H); hm.setAttribute("preserveAspectRatio", "none");
  pGS.replaceChildren(hm);
  if (g0) pCO.replaceChildren(compositionSVG(comp, g0.cols, { height: PREVIEW_H, labels: false }));
}

// ---------- comparisons and studies (CHANGED, new: the figures' groups of comparisons in place of the atlas's three contrasts) ----------
// A group: the columns of meta.comparisons (or meta.composition_columns) that share panel and group, in the figures' order.
// Its results: the meta-analysis (or combined fit) first, then the comparisons by cohort label.
function groupsOf(key) {
  const out = [];
  rowsOf(S.meta[key]).forEach((c, i) => {
    const k = `${c.panel}|${c.group}`;
    let g = out.find((x) => x.key === k);
    if (!g) { g = { key: k, label: c.group_label, cols: [] }; out.push(g); }
    g.cols.push({ ...c, index: i });
  });
  out.forEach((g) => { g.tissues = [...new Set(g.cols.map((c) => c.tissue))]; });
  return out;
}
const resultName = (c) => (c.kind === "meta" ? "Meta-analysis" : c.kind === "combined" ? "Combined" : c.label);
const effectName = (c) => (isMeta(c) ? "Hedges' g" : "log2FC");
const P = { tissue: null, study: {}, comparison: {} }; // the choice, kept across pages
const ALLV = "*", METAV = "meta";
// CHANGED (2026-12-02): selectors that stay on screen. With a study (allowAll, Differential expression and Gene sets): Tissue,
// then Study ("All", "Meta-analysis", each cohort of the tissue), then Comparison ("All" and the comparisons available for that
// study, with the figures' labels). Without (Composition): Tissue, then Comparison.
function resultPicker(key, onChange, { withResult = true, allowAll = false } = {}) {
  const groups = groupsOf(key), all = groups.flatMap((g) => g.cols);
  const tissues = S.meta.tissues.map((t) => t.tissue).filter((t) => all.some((c) => c.tissue === t));
  const tSel = el("select", { "aria-label": "Tissue" }, tissues.map((t) => el("option", { value: t }, tissueOf(t).label)));
  const sSel = el("select", { "aria-label": "Study" }), cSel = el("select", { "aria-label": "Comparison" });
  const inTissue = () => groups.filter((g) => g.tissues.includes(tSel.value));
  const tcols = () => inTissue().flatMap((g) => g.cols.filter((c) => c.tissue === tSel.value));
  const cohortOf = (c) => (c.kind === "comparison" ? c.label : null);
  const ofStudy = (cs) => (!withResult || sSel.value === ALLV ? cs : sSel.value === METAV ? cs.filter((c) => c.kind !== "comparison") : cs.filter((c) => cohortOf(c) === sSel.value));
  const ordered = (cs) => [...cs.filter((c) => c.kind !== "comparison"), ...cs.filter((c) => c.kind === "comparison")];
  const cols = () => { // the selected columns, in the figures' order (each comparison's meta-analysis first)
    const gs = !withResult ? [groups.find((g) => g.key === cSel.value)] : cSel.value === ALLV ? inTissue() : inTissue().filter((g) => g.key === cSel.value);
    return gs.flatMap((g) => ordered(ofStudy(g.cols.filter((c) => c.tissue === tSel.value))));
  };
  const fillStudies = () => {
    const cs = tcols(), metas = cs.some((c) => c.kind !== "comparison"), cohorts = [...new Set(cs.map(cohortOf).filter(Boolean))];
    const own = [...(metas ? [[METAV, "Meta-analysis"]] : []), ...cohorts.map((x) => [x, x])];
    const withAll = own.length > 1; // "All" only with more than one other option (2026-12-02)
    sSel.replaceChildren(...(withAll ? [el("option", { value: ALLV }, "All")] : []), ...own.map(([v, l]) => el("option", { value: v }, l)));
    const keep = P.study[tSel.value], opts = [...(withAll ? [ALLV] : []), ...own.map((x) => x[0])];
    sSel.value = opts.includes(keep) ? keep : metas ? METAV : cohorts[0];
  };
  const fillComparisons = () => {
    const gs = withResult ? inTissue().filter((g) => ofStudy(g.cols.filter((c) => c.tissue === tSel.value)).length) : inTissue();
    const withAll = withResult && allowAll && gs.length > 1; // "All" only with more than one other option
    cSel.replaceChildren(...(withAll ? [el("option", { value: ALLV }, "All")] : []), ...gs.map((g) => el("option", { value: g.key }, g.label)));
    const keep = P.comparison[`${tSel.value}|${sSel.value}`];
    cSel.value = (keep === ALLV && withAll) || gs.some((g) => g.key === keep) ? keep : gs[0].key;
  };
  tSel.value = tissues.includes(P.tissue) ? P.tissue : tissues[0];
  if (withResult) fillStudies();
  fillComparisons();
  const changed = () => { P.tissue = tSel.value; if (withResult) P.study[tSel.value] = sSel.value; P.comparison[`${tSel.value}|${sSel.value}`] = cSel.value; onChange(); };
  tSel.addEventListener("change", () => { if (withResult) fillStudies(); fillComparisons(); changed(); });
  sSel.addEventListener("change", () => { fillComparisons(); changed(); });
  cSel.addEventListener("change", changed);
  return { node: el("span", { class: "picker" }, el("label", {}, "Tissue ", tSel), withResult ? el("label", {}, "Study ", sSel) : null, el("label", {}, "Comparison ", cSel)),
    cols, tissue: () => tSel.value, group: () => groups.find((g) => g.key === cSel.value),
    study: () => (withResult ? sSel.value : ALLV), comparison: () => cSel.value,
    isAll: () => withResult && (sSel.value === ALLV || cSel.value === ALLV),
    select: (t, st, ck) => { // a selection from an address (the home page's study design table)
      if (!tissues.includes(t)) return;
      tSel.value = t; if (withResult) { fillStudies(); if ([...sSel.children].some((o) => o.value === st || (o.attrs && o.attrs.value === st))) sSel.value = st; }
      fillComparisons(); if ([...cSel.children].some((o) => o.value === ck || (o.attrs && o.attrs.value === ck))) cSel.value = ck;
      changed(); },
    reset: () => { tSel.value = tissues[0]; P.study = {}; P.comparison = {}; if (withResult) fillStudies(); fillComparisons(); changed(); } };
}

// ---------- heatmap of one gene or gene set: comparisons (rows) by cell types (columns) (CHANGED from the atlas's deHeatmap) ----------
// Heatmap of one gene or gene set (CHANGED 2026-12-03, user's layout): one panel per comparison group, its title above it; in
// each panel the cohorts are rows (names on the left) and the group's meta-analysis is the last row, under a line; the cell
// types are columns, their names above at 90 degrees, the same columns in every panel. Panels in a grid of two columns (in
// parenchyma: explant and resection on top, organ donor and the control comparison below), every title and column label at the
// same height. A cell is coloured where adjusted P < 0.05, white otherwise, light grey where not tested. The scale keys
// (log2FC and Hedges' g, or NES) under the grid.
const PH_CS = 13, PH_LAB = 9, PH_GAP = 28;   // cell size and cell type label size (px): at 45 degrees neighbouring labels are 13 x 0.71 = 9.2 px apart, so 9 px text never touches
let TW = null;   // a canvas context to measure text; an estimate where there is none (Node checks)
function textWidth(t, px, bold = false) {
  if (TW === null) { const c = document.createElement("canvas"), x = c.getContext && c.getContext("2d"); TW = x && x.measureText ? x : false; }
  if (!TW) return 0.6 * px * t.length;
  TW.font = `${bold ? "bold " : ""}${px}px Helvetica, Arial, sans-serif`;
  const m = TW.measureText(t); return m && m.width > 0 ? m.width : 0.6 * px * t.length;
}
// CHANGED 2026-12-03 (second round): cell type labels at 45 degrees; key titles that name the rows they apply to (keys[].title);
// one column of panels (columns: 1) beside a table; sel = { study, comparison } frames, as the atlas frames its selection, the
// rows of the selected study (a cohort, or the meta-analysis) and the panel of the selected comparison ("All": no frame)
function panelHeatmap(cts, cols, value, keys, { columns = 2, sel = null, width = 1280, all = cts } = {}) {
  const main = cols.filter((c) => c.panel === "A" && !isMeta(c)), ctrl = cols.filter((c) => c.panel === "B" && !isMeta(c)), metas = cols.filter(isMeta);
  const groups = [];
  for (const c of [...main, ...ctrl]) { let g = groups.find((y) => y.k === `${c.panel}|${c.group}`); if (!g) groups.push(g = { k: `${c.panel}|${c.group}`, label: c.group_label, cols: [] }); g.cols.push(c); }
  for (const g of groups) { const m = metas.find((c) => `${c.panel}|${c.group}` === g.k); if (m) g.cols.push(m); }
  const keyOf = (c) => (isMeta(c) ? keys.meta : c.panel === "B" ? keys.control : keys.main);
  const tw = (t, px = 10.5) => 0.6 * px * t.length;   // text width estimate (Helvetica), for the keys
  const rowName = (c) => (isMeta(c) ? "Meta-analysis" : c.label);
  // CHANGED 2026-12-21 (user's request, third round): the size of a panel does not depend on the gene. all = the tissue's cell types:
  // the row height cs is the square cell with which two panels per row, PH_GAP px apart, fill the page's width for a gene tested in
  // all of them; every gene keeps that row height and that grid width, and its own columns share the width (cw). The text goes with
  // the row height (at most 1.2 times); each column of panels has the width of its own row labels. Text is measured, not estimated.
  // One panel alone (the other tissues): PH_CS px rows, and the width one of two panels would have.
  const two = groups.length > 1 && columns === 2, nC = two ? 2 : 1, N = all.length;
  const size = (cs) => {
    const f = Math.min(1.2, cs / PH_CS), gw = N * cs, inCol = (q) => groups.filter((_, i) => i % nC === q), lab = (ct) => 0.71 * textWidth(ct, PH_LAB * f) + 4;
    // room right of the grid for labels at 45 degrees: on the page's right edge, for whichever cell type is a gene's last column (cell
    // type j is last of at most j + 1 columns); between the panels, for the gene with every cell type
    const room = (last) => Math.max(0, ...all.map((ct, j) => lab(ct) - (last ? gw / (j + 1) / 2 : (N - j - 0.5) * cs)));
    const colsW = Array.from({ length: nC }, (_, q) => { const g = inCol(q), left = 8 + Math.max(...g.flatMap((x) => x.cols.map((c) => textWidth(rowName(c), 10.5 * f))));
      return { left, W: left + Math.max(gw + room(q === nC - 1), ...g.map((x) => textWidth(x.label, 11.5 * f, true) + 2)) }; });
    return { cs, f, gw, colsW, total: colsW.reduce((a, c) => a + c.W, 0) + (nC - 1) * PH_GAP };
  };
  let Z = size(PH_CS);
  if (two) {
    let lo = 4, hi = width;
    for (let k = 0; k < 40; k++) { const m = (lo + hi) / 2; if (size(m).total <= width) lo = m; else hi = m; }
    Z = size(lo);
  } else { const add = Math.max(0, (width - PH_GAP) / 2 - Z.total); Z.gw += add; Z.colsW[0].W += add; }
  const { cs, f, gw: gridW } = Z, cw = gridW / cts.length, titleH = 20 * f;
  const top = titleH + 8 + 0.71 * (Math.max(...all.map((ct) => textWidth(ct, PH_LAB * f))) + PH_LAB * f);
  // the frame (2026-12-03, third rule): only the cells matching every active filter: Study and Cell type, two frames (below); Study, its
  // row; Cell type, its column; always within the chosen comparison's panel (every panel with Comparison All); never a whole
  // panel; Comparison alone, or every filter All, no frame
  const selStudy = sel && sel.study !== ALLV ? sel.study : null, selCmp = sel && sel.comparison !== ALLV ? sel.comparison : null;
  const selCt = sel && sel.ct && sel.ct !== "all" ? sel.ct : null;
  const rowSel = (c) => selStudy && (selStudy === METAV ? isMeta(c) : !isMeta(c) && c.label === selStudy);
  const panel = (g, q) => {
    const n = g.cols.length, { left, W } = Z.colsW[q % nC], Hh = top + n * cs + 4;   // the title starts at the grid
    const svg = sv("svg", { class: "plot ph", role: "img", viewBox: `0 0 ${W} ${Hh}`, width: W, height: Hh });
    svg.append(sv("text", { class: "phtitle", x: left, y: 14 * f, "font-size": 11.5 * f, "font-weight": "bold" }, g.label));
    cts.forEach((ct, j) => { const x = left + (j + 0.5) * cw;
      svg.append(sv("text", { class: "collab", x, y: top - 5, "font-size": PH_LAB * f, transform: `rotate(-45 ${x} ${top - 5})` }, ct)); });
    g.cols.forEach((c, k) => {
      const y = top + k * cs, key = keyOf(c);
      svg.append(sv("text", { class: "rowlab", x: left - 6, y: y + cs / 2 + 3.5 * f, "text-anchor": "end", "font-size": 10.5 * f }, rowName(c)));
      cts.forEach((ct, j) => {
        const r = value(c, ct), fill = !r || missing(r.v) ? NOT_TESTED : sig(r.p) ? divColour(r.v, key.lim) : "#ffffff";
        const rect = sv("rect", { class: "decell", x: left + j * cw, y, width: cw, height: cs, fill, stroke: "#ffffff", "stroke-width": 0.6 });
        rect.append(sv("title", {}, !r || missing(r.v) ? `${ct}, ${colName(c)}: not tested` : `${ct}, ${colName(c)}: ${key.label} ${num(r.v, 2)}, adjusted P ${pval(r.p)}`));
        svg.append(rect);
      });
      if (isMeta(c)) svg.append(sv("line", { class: "metaline", x1: left, x2: left + gridW, y1: y, y2: y, stroke: "#000", "stroke-width": 1.5 }));
    });
    svg.append(sv("rect", { x: left, y: top, width: gridW, height: n * cs, fill: "none", stroke: "#000", "stroke-width": 1 }));
    // one frame around what matches every active filter (2026-12-03): Study and Comparison, that study's row in that panel;
    // Comparison alone, the panel; Study alone, the study's row in every panel; both All, none
    const jc = selCt ? cts.indexOf(selCt) : -1, fr = (x, y, w, h) => svg.append(sv("rect", { class: "rowsel", x, y, width: w, height: h, fill: "none", stroke: "#000", "stroke-width": 2.5 }));
    if (!selCmp || selCmp === g.k) {
      // Study and Cell type (2026-12-03, fourth rule): two frames, the study's row and the cell type's column, crossing at the
      // combination; Study alone, its row; Cell type alone, its column
      const rows = selStudy ? g.cols.map((c, k) => (rowSel(c) ? k : -1)).filter((k) => k >= 0) : [];
      rows.forEach((k) => fr(left - 1, top + k * cs - 1, gridW + 2, cs + 2));
      if (jc >= 0 && (!selStudy || rows.length)) fr(left + jc * cw - 1, top - 1, cw + 2, n * cs + 2);
    }
    svg.plotWidth = W; svg.plotHeight = Hh;
    return svg;
  };
  // the keys: one per measure shown, then "not tested"
  const shown = [];
  for (const c of cols) { const k = keyOf(c); if (!shown.some((y) => (y.title || y.label) === (k.title || k.label) && y.lim === k.lim)) shown.push(k); }
  const bw = 100, kgap = Math.max(50, ...shown.map((k) => tw(k.title || k.label) - bw + 24));
  const kW = shown.length * (bw + kgap) + 100;
  const ks = sv("svg", { class: "plot phkeys", role: "img", viewBox: `0 0 ${kW} 40`, width: kW, height: 40 });
  shown.forEach((key, q) => {
    const kx = 6 + q * (bw + kgap);
    ks.append(sv("text", { x: kx, y: 10, "font-size": 10.5, "font-weight": "bold" }, key.title || key.label));
    for (let k = 0; k < 40; k++) ks.append(sv("rect", { class: "keybar", x: kx + (k * bw) / 40, y: 15, width: bw / 40 + 0.5, height: 9, fill: divColour(-key.lim + (2 * key.lim * k) / 39, key.lim) }));
    [[0, `≤ −${key.lim}`], [0.5, "0"], [1, `≥ ${key.lim}`]].forEach(([f, t]) => ks.append(sv("text", { class: "key", x: kx + f * bw + (f === 0 ? 8 : f === 1 ? -8 : 0), y: 36, "font-size": 10, "text-anchor": "middle" }, t)));
  });
  const nx = 6 + shown.length * (bw + kgap);
  ks.append(sv("rect", { class: "keybox", x: nx, y: 15, width: 14, height: 9, fill: NOT_TESTED, stroke: "#bbb", "stroke-width": 0.5 }));
  ks.append(sv("text", { class: "key", x: nx + 19, y: 23.5, "font-size": 10.5 }, "not tested"));
  const grid = el("div", { class: two ? "phgrid two" : "phgrid" }, groups.map(panel));
  return el("div", { class: "panelheat" }, grid, ks);
}
// The gene set view's heatmap (2026-12-03): the panels side by side, cell types as rows sharing one column of names on the left,
// each panel's cohorts as columns (labels at 45 degrees; the meta-analysis column last, after a line), each title wrapped to its
// panel and every title at one height; the selection framed as in panelHeatmap; the key below
function panelHeatmapT(cts, cols, value, keys, { sel = null } = {}) {
  const main = cols.filter((c) => c.panel === "A" && !isMeta(c)), ctrl = cols.filter((c) => c.panel === "B" && !isMeta(c)), metas = cols.filter(isMeta);
  const groups = [];
  for (const c of [...main, ...ctrl]) { let g = groups.find((y) => y.k === `${c.panel}|${c.group}`); if (!g) groups.push(g = { k: `${c.panel}|${c.group}`, label: c.group_label, cols: [] }); g.cols.push(c); }
  for (const g of groups) { const m = metas.find((c) => `${c.panel}|${c.group}` === g.k); if (m) g.cols.push(m); }
  const keyOf = (c) => (isMeta(c) ? keys.meta : c.panel === "B" ? keys.control : keys.main);
  const tw = (t, px, bold = false) => textWidth(t, px, bold);
  const colName = (c) => (isMeta(c) ? "Meta-analysis" : c.label);
  // 2026-12-22 (user's request): the cells (16 x 13 px) and the 10.5 px labels of the study heatmap beside the same table, never scaled down
  const cw = 16, cs = 13, gap = 14, FT = 11.5, FL = 10.5;
  const left = 10 + Math.max(...cts.map((ct) => tw(ct, FL)));
  // each title wrapped to the width of its panel (at least its longest word); the panel's slot is the wider of the two
  const wrap = (t, w) => { const L = []; for (const x of t.split(" ")) { if (L.length && tw(`${L[L.length - 1]} ${x}`, FT, true) <= w) L[L.length - 1] += ` ${x}`; else L.push(x); } return L; };
  const lay = groups.map((g) => { const gw = g.cols.length * cw, lines = wrap(g.label, Math.max(gw, 150, ...g.label.split(" ").map((x) => tw(x, FT, true))));   // few title lines (2026-12-03)
    return { g, gw, lines, slot: Math.max(gw, ...lines.map((l) => tw(l, FT, true))) }; });
  const titleH = 2 + 13 * Math.max(...lay.map((l) => l.lines.length));
  const labH = 6 + 0.71 * Math.max(...cols.map((c) => tw(colName(c), FL))), top = titleH + labH;
  let x = left; lay.forEach((l) => { l.x = x + (l.slot - l.gw) / 2; l.tx = x + l.slot / 2; x += l.slot + gap; });
  const last = lay[lay.length - 1], gridH = cts.length * cs;
  const labR = Math.max(0, ...last.g.cols.map((c, k) => last.x + (k + 0.5) * cw + 0.71 * tw(colName(c), FL) + 6 - (x - gap)));
  const W = x - gap + labR + 8, Hh = top + gridH + 4;
  const svg = sv("svg", { class: "plot pht", role: "img", viewBox: `0 0 ${W} ${Hh}`, width: W, height: Hh });
  const selStudy = sel && sel.study !== ALLV ? sel.study : null, selCmp = sel && sel.comparison !== ALLV ? sel.comparison : null;
  const selCt = sel && sel.ct && sel.ct !== "all" ? sel.ct : null, ic = selCt ? cts.indexOf(selCt) : -1;   // the frame rule of panelHeatmap, except Study and Cell type: here that one cell
  const colSel = (c) => selStudy && (selStudy === METAV ? isMeta(c) : !isMeta(c) && c.label === selStudy);
  const fr = (x, y, w, h) => svg.append(sv("rect", { class: "rowsel", x, y, width: w, height: h, fill: "none", stroke: "#000", "stroke-width": 2.5 }));
  cts.forEach((ct, i) => svg.append(sv("text", { class: "rowlab", x: left - 6, y: top + i * cs + cs / 2 + 3.5, "text-anchor": "end", "font-size": FL }, ct)));
  lay.forEach((l) => {
    l.lines.forEach((t, q) => svg.append(sv("text", { class: "phtitle", x: l.tx, y: 10 + 13 * q, "text-anchor": "middle", "font-size": FT, "font-weight": "bold" }, t)));
    l.g.cols.forEach((c, k) => {
      const cx = l.x + k * cw, key = keyOf(c);
      cts.forEach((ct, i) => {
        const r = value(c, ct), fill = !r || missing(r.v) ? NOT_TESTED : sig(r.p) ? divColour(r.v, key.lim) : "#ffffff";
        const rect = sv("rect", { class: "decell", x: cx, y: top + i * cs, width: cw, height: cs, fill, stroke: "#ffffff", "stroke-width": 0.6 });
        rect.append(sv("title", {}, !r || missing(r.v) ? `${ct}, ${colName(c)}: not tested` : `${ct}, ${colName(c)}: ${key.label} ${num(r.v, 2)}, adjusted P ${pval(r.p)}`));
        svg.append(rect);
      });
      const lx = cx + cw / 2;
      svg.append(sv("text", { class: "collab", x: lx, y: top - 5, "font-size": FL, transform: `rotate(-45 ${lx} ${top - 5})` }, colName(c)));
      if (isMeta(c)) svg.append(sv("line", { class: "metaline", x1: cx, x2: cx, y1: top, y2: top + gridH, stroke: "#000", "stroke-width": 1.5 }));
      if (colSel(c) && (!selCmp || selCmp === l.g.k)) { if (selCt) { if (ic >= 0) fr(cx - 1, top + ic * cs - 1, cw + 2, cs + 2); } else fr(cx - 1, top - 1, cw + 2, gridH + 2); }
    });
    svg.append(sv("rect", { class: "frame", x: l.x, y: top, width: l.gw, height: gridH, fill: "none", stroke: "#000", "stroke-width": 1 }));
    if (!selStudy && ic >= 0 && (!selCmp || selCmp === l.g.k)) fr(l.x - 1, top + ic * cs - 1, l.gw + 2, cs + 2);
  });
  svg.plotWidth = W; svg.plotHeight = Hh;
  const key = keys.main, bw = 100;
  const ks = sv("svg", { class: "plot phkeys", role: "img", viewBox: "0 0 330 40", width: 330, height: 40 });
  ks.append(sv("text", { x: 6, y: 10, "font-size": 10.5, "font-weight": "bold" }, key.title || key.label));
  for (let k = 0; k < 40; k++) ks.append(sv("rect", { class: "keybar", x: 6 + (k * bw) / 40, y: 15, width: bw / 40 + 0.5, height: 9, fill: divColour(-key.lim + (2 * key.lim * k) / 39, key.lim) }));
  [[0, `≤ −${key.lim}`], [0.5, "0"], [1, `≥ ${key.lim}`]].forEach(([f, t]) => ks.append(sv("text", { class: "key", x: 6 + f * bw + (f === 0 ? 8 : f === 1 ? -8 : 0), y: 36, "font-size": 10, "text-anchor": "middle" }, t)));
  ks.append(sv("rect", { class: "keybox", x: 156, y: 15, width: 14, height: 9, fill: NOT_TESTED, stroke: "#bbb", "stroke-width": 0.5 }));
  ks.append(sv("text", { class: "key", x: 175, y: 23.5, "font-size": 10.5 }, "not tested"));
  return el("div", { class: "panelheat transposed" }, svg, ks);
}
const LFC_LIM = 4, G_LIM = 2;
const DE_KEYS = { main: { label: "log2FC", title: "Cohorts, log2FC", lim: LFC_LIM }, meta: { label: "Hedges' g", title: "Meta-analysis, Hedges' g", lim: G_LIM },
  control: { label: "log2FC", title: "Cohorts, log2FC", lim: LFC_LIM } };

// ---------- differential expression (atlas's page; CHANGED: the selection above, one table, a gene only filters it) ----------
// The controls never change. The table shows the selected study (or every study of a comparison, or every comparison of the
// tissue, with "All"); a gene typed or clicked filters it to that gene and fills the panel at the right (expression UMAP,
// cell type UMAP, heatmap of the tissue's comparisons by cell types); clearing it removes the filter and the panel.
async function viewDE({ gene = "", select = null } = {}) {
  if (!H.root) {
    H.maps = el("div", { class: "genecol" }); H.full = el("div", { class: "fullheat" });
    H.de = deView();
    H.name = el("div", { class: "genename" });
    // the options in two rows across the page, the gene's name, then the table (its key above it) beside the UMAPs, the heatmap below (2026-12-22)
    H.root = el("div", {}, el("h1", {}, "Differential expression"), H.de.options, H.name, el("div", { class: "degrid2" }, H.de.node, H.maps), H.full);
  }
  if (main.children[0] !== H.root) main.replaceChildren(H.root);
  if (H.filterGene) { gene = H.filterGene; H.filterGene = null; }
  redraw = () => { if (H.redraw) H.redraw(); };
  if (select) H.de.select(...select);
  await H.de.show(gene);
  redraw();
}
// one table's columns: Comparison and Study only with "All"; Effect type only when the rows mix log2FC and Hedges' g
function resultColumns(cols, isAll, effect = "a", effectLabel = null, gene = true) {
  const mixed = cols.some(isMeta) && cols.some((c) => !isMeta(c));
  const out = gene ? [{ key: "gene", label: "Gene", left: true, cls: () => "gene", fmt: dn }] : [];
  out.push({ key: "ct_rank", label: "Cell type", left: true, fmt: (v, r) => r.cell_type });
  if (isAll) out.push({ key: "order", label: "Comparison", left: true, fmt: (v, r) => r.comparison }, { key: "study", label: "Study", left: true });
  const label = effectLabel || (mixed ? "Effect" : effectName(cols[0]));
  out.push({ key: effect, label, fmt: (v) => num(v, 2), cls: (r) => (sig(r.p) ? (r[effect] > 0 ? "up" : "down") : "") });
  if (mixed && !effectLabel) out.push({ key: "type", label: "Effect type", left: true });
  out.push({ key: "p", label: "Adjusted P", fmt: pval });
  return out;
}
function deView() {
  const ALL = "all";
  const picker = resultPicker("comparisons", () => update(), { allowAll: true });
  const search = searchBox("", (g) => { location.hash = `#/gene/${encodeURIComponent(g)}`; }, { onClear: () => { if (H.gene) location.hash = "#/de"; } });
  const ctSel = el("select", { "aria-label": "Cell type" });
  const lfcF = el("input", { type: "number", step: "any", min: 0, style: "width:5em", "aria-label": "Minimum absolute effect" });
  const lfcLabel = el("span", {}, "|log2FC| ≥ ");
  const padjF = el("input", { type: "number", step: "any", min: 0, style: "width:6em", "aria-label": "Maximum adjusted P" });
  const sigF = el("input", { type: "checkbox", "aria-label": "Significant only" });
  const dl = el("button", {}, "Download CSV"), reset = el("button", {}, "Reset");
  const out = el("div");
  let shown = [], csv = [], cache = { key: null, rows: [] };
  const fillCellTypes = (names) => {
    const keep = ctSel.value;
    ctSel.replaceChildren(el("option", { value: ALL }, "All cell types"), ...names.map((c) => el("option", { value: c }, c)));
    ctSel.value = names.includes(keep) ? keep : ALL;
  };
  async function rowsOfSelection() { // the rows of the selected columns, built once per selection
    const t = picker.tissue(), cols = picker.cols(), k = `${t}|${cols.map((c) => c.index).join(",")}`;
    if (cache.key === k) return cache;
    const de = await getDE(t), rows = [];
    for (const c of cols) {
      const j = de.cols.findIndex((x) => x.index === c.index), meta = isMeta(c);
      for (const r of de.rows) {
        const a = r[`a${j}`], p = r[`p${j}`];
        if (missing(a) && missing(p)) continue;
        rows.push({ gene: r.gene, cell_type: r.cell_type, ct_rank: r.ct_rank, order: c.index, comparison: c.group_label, study: resultName(c), a, p, type: meta ? "Hedges' g" : "log2FC" });
      }
    }
    cache = { key: k, rows, cols, t, byGene: null };
    return cache;
  }
  async function update() {
    const { rows, cols, t } = await rowsOfSelection();
    const mixed = cols.some(isMeta) && cols.some((c) => !isMeta(c));
    lfcLabel.textContent = mixed ? "|Effect| ≥ " : `|${isMeta(cols[0]) ? "Hedges' g" : "log2FC"}| ≥ `;
    fillCellTypes(ctOrder(t, [...new Set(rows.map((r) => r.cell_type))]));
    const pp = parseFloat(padjF.value), l = parseFloat(lfcF.value);
    shown = rows.filter((r) => (!H.gene || r.gene === H.gene) && (ctSel.value === ALL || r.cell_type === ctSel.value)
      && (Number.isNaN(pp) || (!missing(r.p) && r.p <= pp)) && (Number.isNaN(l) || (!missing(r.a) && Math.abs(r.a) >= l)) && (!sigF.checked || sig(r.p)));
    const tcols = resultColumns(cols, picker.isAll());
    csv = [{ label: "Tissue", get: () => tissueOf(t).label }, { label: "Comparison", get: (r) => r.comparison }, { label: "Study", get: (r) => r.study },
      { label: "Gene", get: (r) => dn(r.gene) }, { label: "Ensembl ID", get: (r) => (r.gene.startsWith("ENSG") ? r.gene : "") }, { label: "Cell type", get: (r) => r.cell_type },
      { label: "Effect", get: (r) => r.a }, { label: "Effect type", get: (r) => r.type }, { label: "Adjusted P", get: (r) => r.p }];
    out.replaceChildren(shown.length ? table(tcols, shown, { sortKey: H.gene ? "order" : "p", compact: true, tall: true,
      onRowClick: (r) => { if (r.gene !== H.gene) location.hash = `#/gene/${encodeURIComponent(r.gene)}`; } })
      : el("div", { class: "empty" }, "No results"));
    await panel(t);
  }
  const focusOf = (t) => () => (ctSel.value === ALL ? -1 : tissueOf(t).cell_types.indexOf(ctSel.value));
  async function panel(t) { // the right column: the cell type UMAP, and with a gene its expression UMAP and heatmap
    const seq = ++H.seq, gi = H.gene ? geneIndex(t, H.gene) : undefined;
    const [cells, gene, de] = await Promise.all([getCells(t), gi !== undefined ? getGene(t, gi) : null, getDE(t)]);
    if (seq !== H.seq) return;
    const cCat = el("canvas", { class: "umap", "aria-label": "UMAP by cell type, cohort or condition" });
    attachHover(cCat, t, cells);
    const cc = colourChoice(cCat, t, cells, focusOf(t));
    const catCell = el("div", { class: "umapcell" }, el("div", { class: "panelhead" }, el("h3", {}, "Cells coloured by"), cc.select), cCat);
    // CHANGED 2026-12-03 (second round): with a gene the two UMAPs side by side, the legend under both
    if (!H.gene) { H.name.replaceChildren(); H.maps.replaceChildren(el("div", { class: "stack one" }, catCell), cc.leg); H.full.replaceChildren(); H.redraw = () => { cc.draw(); alignMaps(out); }; cc.select.addEventListener("change", () => alignMaps(out)); H.redraw(); return; }
    let drawExpr = () => {};
    const exprCell = gene ? (() => {
      const cExpr = el("canvas", { class: "umap", "aria-label": `UMAP coloured by ${dn(H.gene)} expression` });
      attachHover(cExpr, t, cells);
      drawExpr = () => drawExpression(cExpr, cells, gene, focusOf(t)());
      const un = [...gene.unmeasured].map((k) => tissueOf(t).cohorts[k]);
      return el("div", { class: "umapcell" }, el("div", { class: "panelhead" }, el("h3", {}, "Expression")), cExpr,
        el("div", { class: "gradient" }, el("span", { class: "zero", style: `background:${ZERO}` }), "0",
          el("span", { class: "bar", style: `background:linear-gradient(to right, ${RAMP.join(", ")})` }), `≥ ${num(gene.cap, 2)}`),
        un.length ? el("div", { class: "unmeasured" }, `Not measured: ${un.join(", ")}`) : null);
    })() : el("div", { class: "umapcell" }, el("div", { class: "panelhead" }, el("h3", {}, "Expression")),
      el("div", { class: "unmeasured" }, `Not measured: ${tissueOf(t).cohorts.join(", ")}`));   // a gene no cohort of the tissue measured (2026-12-03)
    const byCT = new Map((de.byGene.get(H.gene) || []).map((i) => [de.rows[i].cell_type, de.rows[i]]));
    const pageW = () => main.clientWidth || 1280, heat = (width) => panelHeatmap(de.cellTypes.filter((ct) => byCT.has(ct)), de.cols, (c, ct) => {
      const r = byCT.get(ct), j = de.cols.indexOf(c); return r ? { v: r[`a${j}`], p: r[`p${j}`] } : null;
    }, DE_KEYS, { sel: { study: picker.study(), comparison: picker.comparison(), ct: ctSel.value }, width, all: de.cellTypes });
    let hmW = pageW(); const hm = byCT.size ? el("div", { class: "hmwrap" }, heat(hmW)) : null;
    H.name.replaceChildren(el("h2", {}, dn(H.gene)));
    H.maps.replaceChildren(el("div", { class: "stack" }, exprCell, catCell), cc.leg);
    H.full.replaceChildren(...(hm ? [el("h3", { class: "sub" }, "Differential expression per cell type"), hm] : []));
    cc.select.addEventListener("change", () => alignMaps(out));   // another legend, another height
    H.redraw = () => { drawExpr(); cc.draw(); alignMaps(out); if (hm && pageW() !== hmW) { hmW = pageW(); hm.replaceChildren(heat(hmW)); } }; H.redraw();
  }
  [ctSel, sigF].forEach((e) => e.addEventListener("change", update));
  [padjF, lfcF].forEach((e) => e.addEventListener("input", update));
  reset.addEventListener("click", async () => { ctSel.value = ALL; lfcF.value = ""; padjF.value = ""; sigF.checked = false; if (H.gene) location.hash = "#/de"; picker.reset(); });
  dl.addEventListener("click", () => downloadCSV(`differential_expression_${H.gene ? dn(H.gene) + "_" : ""}${picker.tissue()}.csv`.replace(/[^A-Za-z0-9_.-]+/g, "_"), csv, shown));
  const key = el("div", { class: "legend tablekey" },
    el("span", {}, el("span", { class: "swatch up" }), "adjusted P < 0.05, increased"),
    el("span", {}, el("span", { class: "swatch down" }), "adjusted P < 0.05, decreased"));
  // the options in two rows across the page (2026-12-22), as in Pathway enrichment
  const options = el("div", { class: "optblock deopts" },
    el("div", { class: "optrow" }, picker.node, el("label", {}, "Gene ", search)),
    el("div", { class: "optrow" }, el("label", {}, "Cell type ", ctSel), el("label", {}, lfcLabel, lfcF), el("label", {}, "Adjusted P ≤ ", padjF), el("label", {}, sigF, " Significant only"), dl, reset));
  const node = el("div", { class: "detable" }, key, out);   // the key on the line of the UMAPs' labels
  return { node, options, select: (t, st, ck) => picker.select(t, st, ck), show: async (g) => { H.gene = g || null; search.input.value = g ? dn(g) : ""; await update(); } };
}

// ---------- composition (atlas's panels and table; CHANGED: the panels of one group, Figure 5's drawing rule) ----------
// Drawn as Figure 5: a credible effect, with every usable reference (state "every reference"). The panels keep their
// natural width (the atlas's rule svg.plot max-width 100% shrank them to nothing beside a wide table).
const COMP_CSV = [{ key: "group", label: "Comparison" }, { key: "result", label: "Study" }, { key: "cell_type", label: "Cell type" },
  { key: "lfc", label: "log2 fold change" }, { key: "state", label: "State" }];
const compDrawn = (rows, p) => rows.filter((r) => r.drawn && r.state === "every reference" && r.fit === p.id && r.panel === p.panel);
function compositionSVG(rows, panels, { height = null, labels = true, order = null } = {}) {   // order: the cell types as the table beside it is sorted
  const t = panels[0].tissue, shown = panels.flatMap((p) => compDrawn(rows, p));
  const cts = order || ctOrder(t, [...new Set(shown.map((r) => r.cell_type))]);
  // CHANGED 2026-12-03: a 34 px gap between panels, so neighbouring tick labels never touch, and row lines that stop at each
  // panel's edges, so each panel reads as separate
  // CHANGED 2026-12-03 (rebalance with the table): the left margin from the longest cell type name, panels 80 px with 28 px
  // between them (tick labels still apart), so the plot keeps its 11 px labels beside a table showing four cohort columns
  const left = labels ? Math.ceil(14 + 0.56 * 11 * Math.max(8, ...cts.map((c) => c.length))) : 6, gap = labels ? 28 : 6, rowS = 22, top = labels ? 110 + rowS : 4, bottom = labels ? 40 : 4, pw = labels ? 80 : 24;
  const rowH = height ? (height - top - bottom) / Math.max(1, cts.length) : rowS;   // 22 px rows (2026-12-21): the table beside the plot has the same (alignRows())
  // CHANGED 2026-12-03: room on the right for the last panel's label at 45 degrees ("Jiménez-Gracia 2026" was cut)
  const lastLab = labels ? 0.71 * 0.6 * 11 * resultName(panels[panels.length - 1]).length - pw / 2 : 0;
  const width = left + panels.length * (pw + gap) - gap + (labels ? Math.max(12, lastLab + 6) : 0);
  // CHANGED 2026-12-03: the axis just beyond the largest absolute value of this plot (8% margin, at least 0.05), not rounded up
  // to 0.5 steps; the ticks at 0 and at the largest round value (1, 2, 2.5 or 5 times a power of ten) inside the limit
  const mx = Math.max(0, ...shown.map((r) => Math.abs(r.lfc)));
  const lim = mx > 0 ? mx + Math.max(0.05, 0.08 * mx) : 0.5;
  const tick = (() => { const p = 10 ** Math.floor(Math.log10(lim)); return [5, 2.5, 2, 1].map((k) => k * p).find((v) => v <= lim) || p; })();
  const tickText = (v) => String(+v.toFixed(3));
  const H_ = height || top + Math.max(1, cts.length) * rowH + bottom;
  const svg = sv("svg", { viewBox: `0 0 ${width} ${H_}`, width: labels ? width : "100%", height: H_, class: labels ? "plot compplot" : "previewsvg", role: "img" });
  svg.plotHeight = H_; svg.plotWidth = width; svg.rowTop = top; svg.rowH = rowH;
  cts.forEach((ct, i) => {
    const y = top + i * rowH + rowH / 2;
    if (labels) svg.append(sv("text", { x: left - 8, y: y + 4, "text-anchor": "end", "font-size": 11 }, ct));
    panels.forEach((p, j) => { const x0 = left + j * (pw + gap); svg.append(sv("line", { x1: x0, x2: x0 + pw, y1: y, y2: y, stroke: "#f0f0f0", "stroke-width": 1 })); });
  });
  panels.forEach((p, j) => {
    const x0 = left + j * (pw + gap), sx = (v) => x0 + pw / 2 + (v / lim) * (pw / 2), yA = top + Math.max(1, cts.length) * rowH + (labels ? 1 : 2);
    svg.append(sv("line", { class: "frame", x1: sx(0), x2: sx(0), y1: top - (labels ? rowS + 1 : 0), y2: yA, stroke: "#000", "stroke-width": 0.8 }));
    if (labels) {
      const xl = x0 + pw / 2, yl = top - rowS - 5;
      svg.append(sv("text", { x: xl, y: yl, "font-size": 11, "font-weight": p.kind === "combined" ? "bold" : "normal", transform: `rotate(-45 ${xl} ${yl})` }, resultName(p)));
      svg.append(sv("line", { x1: x0, x2: x0 + pw, y1: yA, y2: yA, stroke: "#000", "stroke-width": 0.8 }));
      [-tick, 0, tick].forEach((v) => {
        svg.append(sv("line", { x1: sx(v), x2: sx(v), y1: yA, y2: yA + 4, stroke: "#000", "stroke-width": 0.8 }));
        svg.append(sv("text", { x: sx(v), y: yA + 15, "text-anchor": "middle", "font-size": 10 }, tickText(v)));
      });
    }
    compDrawn(rows, p).forEach((r) => {
      const i = cts.indexOf(r.cell_type);
      const c = sv("circle", { cx: sx(r.lfc), cy: top + i * rowH + rowH / 2, r: labels ? 5 : 2.5, fill: r.lfc > 0 ? POS : NEG });
      if (labels) c.append(sv("title", {}, `${r.cell_type}, ${resultName(p)}: log2 fold change ${num(r.lfc, 2)}`));
      svg.append(c);
    });
  });
  if (labels) svg.append(sv("text", { x: left + (width - left) / 2, y: H_ - 6, "text-anchor": "middle", "font-size": 11 }, "log2 fold change"));
  return svg;
}
async function viewComposition() {
  const rows = await getComposition();
  const plot = el("div", { class: "compwrap" }), tab = el("div");
  const picker = resultPicker("composition_columns", () => draw(), { withResult: false });
  let shown = [];
  const align = () => { const svg = plot.querySelector && plot.querySelector("svg.plot"); if (svg && svg.getBoundingClientRect) alignRows(tab, svg); };   // on every draw and resize
  function draw() {
    const cs = picker.cols(), panels = [...cs.filter((c) => c.kind === "comparison"), ...cs.filter((c) => c.kind !== "comparison")]; // the figure's order: the combined fit last
    const paint = (order = null) => { const g = compositionSVG(rows, panels, { order }); plot.replaceChildren(g, legend(["increased", "decreased"], [POS, NEG])); return g; };
    const svg = paint();
    plot.style.maxWidth = `${svg.plotWidth}px`; plot.style.flexBasis = `${svg.plotWidth}px`;   // CHANGED 2026-12-03: the plot at its natural size; the table takes the rest and scrolls sideways
    const drawn = panels.flatMap((p) => compDrawn(rows, p));
    const cts = ctOrder(panels[0].tissue, [...new Set(drawn.map((r) => r.cell_type))]);
    const byCT = cts.map((ct) => {
      const r = { cell_type: ct };
      panels.forEach((p, j) => { const x = drawn.find((y) => y.fit === p.id && y.panel === p.panel && y.cell_type === ct); r[`l${j}`] = x ? x.lfc : null; });
      return r;
    });
    const cols = [{ key: "cell_type", label: "Cell type", left: true }, ...panels.map((p, j) => ({ key: `l${j}`, label: resultName(p), gs: true, fmt: (v) => (missing(v) ? "–" : num(v, 2)) }))];
    tab.replaceChildren(byCT.length ? table(cols, byCT, { limit: 80, compact: true, onSort: (sorted) => { paint(sorted.map((r) => r.cell_type)); align(); } }) : el("div", { class: "empty" }, "No results"));
    // CHANGED 2026-12-03: the table's column no wider than the table (a narrow table, a narrow box); at most 400 px kept from the plot
    const tb = tab.querySelector && tab.querySelector("table");
    tab.style.minWidth = tb && tb.getBoundingClientRect ? `${Math.min(400, Math.ceil(tb.getBoundingClientRect().width) + 2)}px` : "";
    align();
    shown = panels.flatMap((p) => rows.filter((r) => r.fit === p.id && r.panel === p.panel).map((r) => ({ ...r, group: p.group_label, result: resultName(p) })));
  }
  main.replaceChildren(el("h1", {}, "Cell-type composition"),
    el("div", { class: "controls" }, picker.node, el("button", { onclick: () => downloadCSV(`composition_${picker.group().label}.csv`.replace(/[^A-Za-z0-9_.-]+/g, "_"), COMP_CSV, shown) }, "Download CSV")),
    el("div", { class: "cols composition" }, plot, tab));
  redraw = align;
  draw();
}

// ---------- gene sets (atlas's pathway page; CHANGED: A, one result; B, one gene set across all results) ----------
const setMatch = (g, f) => !f || prettySet(g).toLowerCase().includes(f) || g.toLowerCase().includes(f);
// CHANGED 2026-12-03: trims the empty space above the 45-degree labels, measured in the page (the label estimate is
// generous); titles (gene set panels) move down to just above the labels. No-op outside a browser (Node checks).
function fitTop(svg) {
  if (!svg || !svg.isConnected || typeof svg.getBBox !== "function") return;
  const labs = Array.from(svg.querySelectorAll("text.collab")), tits = Array.from(svg.querySelectorAll("text.phtitle"));
  if (!labs.length) return;
  const [vx, vy, vw, vh] = svg.getAttribute("viewBox").split(/\s+/).map(Number), R = svg.getBoundingClientRect(), f = vh / R.height;
  if (!(f > 0) || !isFinite(f)) return;
  const yOf = (t) => vy + (t.getBoundingClientRect().top - R.top) * f, y2Of = (t) => vy + (t.getBoundingClientRect().bottom - R.top) * f;   // page px to user units
  const labTop = Math.min(...labs.map(yOf));
  let y0 = labTop - 3;
  if (tits.length) {
    const dy = Math.max(0, labTop - 6 - Math.max(...tits.map(y2Of)));
    tits.forEach((t) => t.setAttribute("y", +t.getAttribute("y") + dy));
    y0 = Math.min(...tits.map(yOf)) - 2;
  }
  if (!(y0 > vy)) return;
  const H = vh - (y0 - vy);
  svg.setAttribute("viewBox", `${vx} ${y0} ${vw} ${H}`); svg.setAttribute("height", H); svg.plotHeight = H;
}
// 2026-12-21 (user's rules for a table beside a plot; css: .aligned). Pathway enrichment, alignTable(): the table's box starts at
// the top of the heatmap's frame (class "frame"; the labels stay above, the key below) and ends at its last row, at most as low as
// the frame; a longer table scrolls inside. Composition, alignRows(): each cell type's row at the height of its row of points, the
// header in the band above them. Set on the table's column, so sorting keeps them.
const stacked = (a, b) => a.right > b.left && b.right > a.left;   // in a narrow window: nothing to line up
function unalign(col) { col.classList.remove("aligned"); col.style.marginTop = ""; }
function alignTable(col, svg) {
  const f = svg.querySelector(".frame");
  if (!f || !col.querySelector(".tablewrap")) return unalign(col);
  for (let k = 0, last = null; k < 4; k++) {   // again while the plot moves: the table's own scrollbar can narrow the heatmap
    const b = f.getBoundingClientRect();
    if (stacked(col.getBoundingClientRect(), svg.getBoundingClientRect())) return unalign(col);
    const top = b.top - 0.5 - col.parentNode.getBoundingClientRect().top, h = b.height + 1;   // the frame's stroke, half a pixel on each side
    if (last && Math.abs(top - last[0]) < 0.1 && Math.abs(h - last[1]) < 0.1) return;
    col.style.marginTop = `${top}px`; col.style.setProperty("--tab-h", `${h}px`); col.classList.add("aligned"); last = [top, h];
  }
}
// Differential expression: the table's box level with the top edge of the UMAPs' frames (their labels above them, on the line
// of the table's key), ending at its last row, at most at the bottom of the legend under the UMAPs, where a longer table scrolls
function alignMaps(col) {
  const maps = H.maps, cv = maps.querySelectorAll && [...maps.querySelectorAll("canvas.umap")].pop(), box = col.firstElementChild && (col.querySelector(".tablewrap") || col.firstElementChild);
  if (!cv || !cv.getBoundingClientRect || !box) return;
  maps.style.marginTop = ""; unalign(col);
  if (stacked(col.getBoundingClientRect(), maps.getBoundingClientRect())) return;
  const d = box.getBoundingClientRect().top - cv.getBoundingClientRect().top;
  if (d > 0) maps.style.marginTop = `${d}px`; else col.style.marginTop = `${-d}px`;
  col.style.setProperty("--tab-h", `${maps.querySelector(".legendbox").getBoundingClientRect().bottom - box.getBoundingClientRect().top}px`); col.classList.add("aligned");
}
function alignRows(col, svg) {
  const row = col.querySelector(".tablewrap tbody tr"), s = svg.getBoundingClientRect(), f = s.height / svg.plotHeight;
  if (!row || stacked(col.getBoundingClientRect(), s)) return unalign(col);
  col.style.setProperty("--tab-row", `${svg.rowH * f}px`); col.classList.add("aligned"); col.style.marginTop = "0px";
  col.style.marginTop = `${svg.getBoundingClientRect().top + svg.rowTop * f - row.getBoundingClientRect().top}px`;
}
function heatmapSVG(rows, col, { sel = null, labels = true, setSel = null } = {}) {
  const here = rows.filter((r) => r.column === col.index);
  const byKey = new Map(here.map((r) => [`${r.set}|${r.cell_type}`, r]));
  const cts = ctOrder(col.tissue, [...new Set(here.map((r) => r.cell_type))]);
  const sets = S.meta.gene_sets.set;
  const lim = S.meta.nes_lim;
  // CHANGED 2026-12-03: the label area as tall as the longest label at 45 degrees (a fixed 110 px left empty space above)
  const left = labels ? 210 : 0, top = labels ? Math.ceil(8 + 0.71 * 0.69 * 10.5 * Math.max(0, ...cts.map((c) => c.length))) : 0, ch = 13, cw = labels ? 16 : 22;   // 16 px columns (2026-12-03): the heatmap shares the page in halves; 45-degree labels 11 px apart
  // CHANGED 2026-12-03: room on the right for the labels at 45 degrees (the last ones were cut)
  const right = labels ? Math.max(20, ...cts.map((c, j) => (j + 0.5 - cts.length) * cw + 0.71 * 6.3 * c.length + 8)) : 0;
  const W = left + cts.length * cw + right, Hh = top + sets.length * ch + (labels ? 4 : 0);
  const svg = sv("svg", { viewBox: `0 0 ${W} ${Hh}`, width: W, height: Hh, class: "plot", role: "img" });
  if (labels) cts.forEach((c, j) => {
    const x = left + j * cw + cw / 2;
    svg.append(sv("text", { class: "collab", x, y: top - 5, "font-size": 10.5, "font-weight": c === sel ? "bold" : "normal", transform: `rotate(-45 ${x} ${top - 5})` }, c));
  });
  sets.forEach((s, i) => {
    if (labels) svg.append(sv("text", { class: "rowlab", x: left - 6, y: top + i * ch + ch / 2 + 3.5, "text-anchor": "end", "font-size": 10.5, "font-weight": s === setSel ? "bold" : "normal" }, prettySet(s)));
    cts.forEach((c, j) => {
      const r = byKey.get(`${s}|${c}`);
      const fill = r && sig(r.padj) && !missing(r.nes) ? divColour(r.nes, lim) : "#ffffff";
      const rect = sv("rect", { class: "cell", x: left + j * cw, y: top + i * ch, width: cw, height: ch, fill, stroke: "#ffffff", "stroke-width": 0.6 });
      if (labels) rect.append(sv("title", {}, r ? `${prettySet(s)}, ${c}: NES ${num(r.nes, 2)}, adjusted P ${pval(r.padj)}` : `${prettySet(s)}, ${c}: not tested`));
      svg.append(rect);
    });
  });
  svg.append(sv("rect", { class: "frame", x: left, y: top, width: cts.length * cw, height: sets.length * ch, fill: "none", stroke: "#000", "stroke-width": 1 }));
  // the frames (2026-12-03, as the gene page): gene set and cell type, two frames, the set's row and the cell type's column,
  // crossing at their cell; gene set alone, its row; cell type alone, its column
  const iSet = setSel ? sets.indexOf(setSel) : -1, jSel = cts.indexOf(sel);
  if (iSet >= 0) svg.append(sv("rect", { class: "setsel", x: left - 1, y: top + iSet * ch - 1, width: cts.length * cw + 2, height: ch + 2, fill: "none", stroke: "#000", "stroke-width": 2.5 }));
  if (jSel >= 0) svg.append(sv("rect", { class: "colsel", x: left + jSel * cw, y: top - 1, width: cw, height: sets.length * ch + 2, fill: "none", stroke: "#000", "stroke-width": 2.5 }));
  svg.plotHeight = Hh; svg.plotWidth = W;
  return svg;
}
// Gene sets (CHANGED, 2026-12-02): the layout of Differential expression. The controls never change; the table shows the
// selection; a gene set typed or clicked filters it to that set and the panel at the right shows its heatmap of the tissue's
// comparisons by cell types; with no gene set the panel shows the heatmap of the selected study (gene sets by cell types).
async function viewGeneSets({ set = "" } = {}) {
  const rows = await getGSEA();
  const ALL = "all", lim = S.meta.nes_lim, cols = columns();
  const picker = resultPicker("comparisons", () => update(), { allowAll: true });
  // Gene set: a drop-down of the tissue's gene sets, "All gene sets" for none (2026-12-03, in place of the search box)
  const setSel = el("select", { "aria-label": "Gene set" });
  const showSet = () => { location.hash = setSel.value === ALL ? "#/gene-sets" : `#/gene-set/${encodeURIComponent(setSel.value)}`; };
  setSel.addEventListener("change", showSet);
  const showBtn = el("button", { onclick: showSet }, "Show");   // beside the drop-down, as beside Gene in Differential expression (2026-12-03)
  const fillSets = (t) => {
    const here = new Set(rows.filter((r) => cols[r.column].tissue === t).map((r) => r.set));
    const names = S.meta.gene_sets.set.filter((g) => here.has(g)).sort((a, b) => prettySet(a).localeCompare(prettySet(b)));
    setSel.replaceChildren(el("option", { value: ALL }, "All gene sets"), ...names.map((g) => el("option", { value: g }, prettySet(g))));
    setSel.value = set && here.has(set) ? set : ALL;
  };
  const ctSel = el("select", { "aria-label": "Cell type" });
  const padjF = el("input", { type: "number", step: "any", min: 0, style: "width:6em", "aria-label": "Maximum adjusted P" });
  const nesF = el("input", { type: "number", step: "any", min: 0, style: "width:5em", "aria-label": "Minimum absolute NES" });   // as the effect filter of Differential expression (2026-12-03)
  const sigF = el("input", { type: "checkbox", "aria-label": "Significant only" });
  const dl = el("button", {}, "Download CSV"), reset = el("button", {}, "Reset");
  const out = el("div", { class: "ptab" }), side = el("div", { class: "heat" });   // CHANGED 2026-12-03: the atlas's layout, heatmap left, table right
  const nesKey = () => el("div", { class: "gradient" }, el("span", {}, `−${num(lim, 1)}`),
    el("span", { class: "bar", style: `background:linear-gradient(to right, ${[-1, -0.6, -0.2, -0.001, 0.001, 0.5, 1].map((x) => divColour(x * lim, lim)).join(", ")})` }),
    el("span", {}, `+${num(lim, 1)}`), el("span", { class: "keyname" }, "NES"));
  let shown = [];
  const fillCellTypes = (names) => {
    const keep = ctSel.value;
    ctSel.replaceChildren(el("option", { value: ALL }, "All cell types"), ...names.map((x) => el("option", { value: x }, x)));
    ctSel.value = names.includes(keep) ? keep : ALL;
  };
  function update() {
    const sel = picker.cols(), idx = new Set(sel.map((c) => c.index)), t = picker.tissue();
    const here = rows.filter((r) => idx.has(r.column)).map((r) => ({ ...r, a: r.nes, p: r.padj, order: r.column, comparison: cols[r.column].group_label, study: resultName(cols[r.column]),
      ct_rank: tissueOf(t).cell_types.indexOf(r.cell_type) }));
    fillCellTypes(ctOrder(t, [...new Set(here.map((r) => r.cell_type))]));
    fillSets(t);
    const p = parseFloat(padjF.value), nl = parseFloat(nesF.value);
    shown = here.filter((r) => (!set || r.set === set) && (ctSel.value === ALL || r.cell_type === ctSel.value) && (Number.isNaN(p) || r.padj <= p)
      && (Number.isNaN(nl) || (!missing(r.nes) && Math.abs(r.nes) >= nl)) && (!sigF.checked || sig(r.padj)));
    const tcols = [{ key: "set", label: "Gene set", left: true, fmt: prettySet }, ...resultColumns(sel, picker.isAll(), "a", "NES", false)];
    // the heatmap (left)
    const panels = set && picker.study() === ALLV;   // a gene set across every study (Study All); else the chosen study's heatmap (2026-12-03)
    grid.className = panels ? "cols pathways withset" : "cols pathways";
    if (panels) {
      const all = rows.filter((r) => r.set === set && cols[r.column].tissue === t), byKey = new Map(all.map((r) => [`${r.column}|${r.cell_type}`, r]));
      const keys = { main: { label: "NES", lim }, meta: { label: "NES", lim }, control: { label: "NES", lim } };
      // the gene set's name as the title, centred over the heatmap (2026-12-03); the panel titles as they are
      side.replaceChildren(...(all.length ? [el("h3", { class: "heattitle" }, prettySet(set)),
        panelHeatmapT(ctOrder(t, [...new Set(all.map((r) => r.cell_type))]), columnsOf(t),
        (c, ct) => { const r = byKey.get(`${c.index}|${ct}`); return r ? { v: r.nes, p: r.padj } : null; }, keys,
        { sel: { study: picker.study(), comparison: picker.comparison(), ct: ctSel.value } })] : [el("div", { class: "empty" }, "No results")]));
    } else if (sel.length === 1) {
      // no title with one study chosen (2026-12-04, user's rule): the gene set's name titles only the Study "All" panels
      side.replaceChildren(heatmapSVG(rows, sel[0], { sel: ctSel.value, setSel: set || null }), nesKey());
    } else side.replaceChildren();
    if (!side.children.length) grid.className += " tableonly";   // the table alone: a gap under the options (css)
    fitTop(side.querySelector("svg.plot"));
    out.replaceChildren(shown.length ? table(tcols, shown, { sortKey: set ? "order" : "p", limit: 2000, compact: true, fill: false, tall: !side.firstChild,   // the table at its natural width, the box around it (2026-12-03)
      onRowClick: (r) => { if (r.set !== set) location.hash = `#/gene-set/${encodeURIComponent(r.set)}`; } }) : el("div", { class: "empty" }, "No results"));
    // CHANGED 2026-12-03: side by side; the table keeps its natural width, the heatmap scales down to the width left and
    // never above its natural width (css: .cols.pathways)
    mode = panels;
    layout();
  }
  // CHANGED 2026-12-03 (general rule, every tissue, study and comparison): with one study's heatmap, the block scaled so it ends
  // within the window (its width set from the height left under its top, labels never below 8 px); the gene set's panels keep their
  // natural size; the table level with the heatmap's frame (alignTable()), with its own scroll. Measured in the page,
  // after both are laid out, and again on every resize.
  let mode = false;
  function layout() {
    const svg = side.querySelector && side.querySelector("svg.plot");
    // the gene set's panels always at their natural size (2026-12-22): the table takes the width left and scrolls sideways; where that is
    // less than 300 px it goes above them (css: .withset), and a page narrower than the panels scrolls them sideways
    const nat = mode ? Math.max(0, ...Array.from(side.querySelectorAll ? side.querySelectorAll("svg.pht, svg.phkeys") : []).map((x) => x.plotWidth || +x.getAttribute("width"))) : svg && svg.plotWidth;
    side.style.maxWidth = nat ? `${nat}px` : ""; side.style.width = nat ? `${nat}px` : "";   // the width it needs (2026-12-03); the table takes the rest
    if (!side.getBoundingClientRect) return;
    if (!svg) return unalign(out);
    if (!mode) {
      const vb = svg.getAttribute("viewBox").split(/\s+/).map(Number), r = svg.getBoundingClientRect(), hb = side.getBoundingClientRect();
      const avail = window.innerHeight - (hb.top + window.scrollY) - 28, keyH = hb.height - r.height;
      const wFit = ((avail - keyH) / (vb[3] / vb[2])), wMin = (8 / 10.5) * vb[2];   // the width that makes the svg end at the window's bottom; 8 px labels at least
      if (r.height + keyH > avail) { const w = `${Math.max(wMin, Math.min(nat, wFit))}px`; side.style.maxWidth = w; side.style.width = w; }
    }
    if (mode) side.style.overflowX = nat > grid.clientWidth ? "auto" : "";
    alignTable(out, svg);
    if (mode && !out.classList.contains("aligned")) {   // above the panels: the same maximum height, and the gap under the options
      out.style.setProperty("--tab-h", `${svg.querySelector(".frame").getBoundingClientRect().height + 1}px`); out.style.marginTop = "calc(var(--opt-gap) - 10px)";
    }
  }
  // no gene set: the heatmap of the selection beside its table; a gene set: its table, then its heatmap below (2026-12-03)
  // CHANGED 2026-12-03 (second round): the table on the left, the heatmap on the right, with or without a gene set
  // CHANGED 2026-12-03: two halves, the options and the table on the left, the heatmap on the right from the top of the options
  // CHANGED 2026-12-03 (eleventh round): the options in two rows across the page, then the table (left) and the heatmap (right),
  // tops level (replaces the two halves of the tenth round)
  const optblock = el("div", { class: "optblock" },
    el("div", { class: "optrow" }, picker.node, el("label", {}, "Gene set ", setSel), showBtn),
    el("div", { class: "optrow" }, el("label", {}, "Cell type ", ctSel), el("label", {}, "|NES| ≥ ", nesF), el("label", {}, "Adjusted P ≤ ", padjF), el("label", {}, sigF, " Significant only"), dl, reset));
  const grid = el("div", { class: "cols pathways" }, out, side);   // its class follows the view (update())
  ctSel.addEventListener("change", update); padjF.addEventListener("input", update); nesF.addEventListener("input", update); sigF.addEventListener("change", update);
  dl.addEventListener("click", () => downloadCSV(`gene_sets_${set ? prettySet(set) + "_" : ""}${picker.tissue()}.csv`.replace(/[^A-Za-z0-9_.-]+/g, "_"),
    [{ label: "Tissue", get: () => tissueOf(picker.tissue()).label }, { key: "comparison", label: "Comparison" }, { key: "study", label: "Study" },
      { label: "Gene set", get: (r) => prettySet(r.set) }, { key: "cell_type", label: "Cell type" }, { key: "nes", label: "NES" }, { key: "padj", label: "Adjusted P" }], shown));
  reset.addEventListener("click", () => { ctSel.value = ALL; padjF.value = ""; nesF.value = ""; sigF.checked = false; if (set) location.hash = "#/gene-sets"; picker.reset(); });
  main.replaceChildren(el("h1", {}, "Pathway enrichment"), optblock, grid);
  redraw = layout;
  update();   // CHANGED 2026-12-03: a gene set keeps the current Study and Comparison (it set both to All until then)
}

// ---------- routing (atlas) ----------
// Addresses: #/home, #/de, #/gene/<symbol>, #/gene-sets, #/gene-set/<set>, #/composition; any other address opens the home page.
let lastHash = null, lastGroup = null;
async function route(force = false) {
  if (location.hash === lastHash && force !== true) return;
  lastHash = location.hash;
  const [view, ...params] = (location.hash.replace(/^#\/?/, "") || "home").split("/");
  const group = view === "composition" ? view : ["gene-sets", "gene-set"].includes(view) ? "gene-sets" : ["de", "gene"].includes(view) ? "de" : "home";
  setActive(group);
  if (group !== lastGroup && window.scrollTo) window.scrollTo(0, 0);
  lastGroup = group;
  main.className = group;
  redraw = null;
  try {
    if (view === "composition") await viewComposition();
    else if (view === "gene-sets") await viewGeneSets();
    else if (view === "gene-set") await viewGeneSets({ set: params[0] ? decodeURIComponent(params[0]) : "" });
    else if (view === "de") await viewDE(params.length === 3 ? { select: params.map(decodeURIComponent) } : {});
    else if (view === "gene") await viewDE({ gene: params[0] ? decodeURIComponent(params[0]) : "" });
    else await viewHome();
  } catch (e) { fail(e); }
}

(async () => {
  try { S.meta = await loadJSON("data/meta.json"); } catch (e) { fail(new Error(`could not load data/meta.json (${e.message})`)); return; }
  const R = S.meta.ramps;
  ZERO = R.not_testable; RAMP = R.count; POS = R.up; NEG = R.down; COMP = R.comp; COMP_POS = R.comp_pos;
  S.meta.gene_sets.set.forEach((s, i) => SET_LABEL.set(s, S.meta.gene_sets.label[i]));
  if (main.style && main.style.setProperty) { main.style.setProperty("--up", mix(["#ffffff", POS], 0.3)); main.style.setProperty("--down", mix(["#ffffff", NEG], 0.3)); }
  const ns = document.getElementById("navsearch");   // CHANGED (COPD, 2026-12-03): the gene search in the top bar, on every page
  if (ns && ns !== main) ns.replaceChildren(searchBox("", (g) => { H.filterGene = g; location.hash = `#/gene/${encodeURIComponent(g)}`; }));
  window.addEventListener("hashchange", () => route());
  window.addEventListener("popstate", () => route());
  route();
})();
