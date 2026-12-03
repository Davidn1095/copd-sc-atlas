// Copied unchanged from the atlas explorer (autoimmune-atlas explorer/site/js/data.js, read 2026-12-02); formats: explorer/build_data.py.
// Data loading and decoding for the atlas explorer. No DOM, so the same module can also run outside a browser.
// File formats: see explorer/build_data.py.

let fetcher = async (path) => {
  const r = await fetch(path, { cache: "no-cache" }); // CHANGED (COPD, 2026-12-03): revalidate every file, so a page never mixes files of two builds
  if (!r.ok) throw new Error(`${path}: HTTP ${r.status}`);
  return new Uint8Array(await r.arrayBuffer());
};

// The fetcher can be replaced, for example by one that reads the files from disk.
export function setFetcher(fn) { fetcher = fn; }

// gzip files are decompressed here unless the server already did (Content-Encoding): check the gzip magic bytes.
export async function gunzipIfNeeded(u8) {
  if (u8.length < 2 || u8[0] !== 0x1f || u8[1] !== 0x8b) return u8;
  const stream = new Blob([u8]).stream().pipeThrough(new DecompressionStream("gzip"));
  return new Uint8Array(await new Response(stream).arrayBuffer());
}

export async function loadBytes(path) { return gunzipIfNeeded(await fetcher(path)); }

// CHANGED (COPD, 2026-12-03): bytes start to end - 1 of a file, by an HTTP range request (genes.bin: one gene's gzip record).
// A server that ignores the Range header answers 200 with the whole file: it is kept, so later records of the same file
// are sliced from it without another request.
const whole = new Map();
let ranger = async (path, start, end) => {
  if (whole.has(path)) return (await whole.get(path)).subarray(start, end);
  const r = await fetch(path, { cache: "no-cache", headers: { Range: `bytes=${start}-${end - 1}` } });
  if (!r.ok) throw new Error(`${path}: HTTP ${r.status}`);
  const u8 = new Uint8Array(await r.arrayBuffer());
  if (r.status === 206) return u8;
  whole.set(path, Promise.resolve(u8));
  return u8.subarray(start, end);
};
export function setRanger(fn) { ranger = fn; }
export async function loadRange(path, start, end) { return gunzipIfNeeded(await ranger(path, start, end)); }

export async function loadJSON(path) { return JSON.parse(new TextDecoder().decode(await loadBytes(path))); }

// cells.bin.gz: uint32 n | f32 UMAP_1 x n | f32 UMAP_2 x n | u8 cell type x n | u8 dataset x n | u8 condition x n
export function parseCells(u8) {
  const dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);
  const n = dv.getUint32(0, true);
  const x = new Float32Array(n), y = new Float32Array(n);
  for (let i = 0; i < n; i++) { x[i] = dv.getFloat32(4 + 4 * i, true); y[i] = dv.getFloat32(4 + 4 * n + 4 * i, true); }
  const o = 4 + 8 * n;
  return { n, x, y, cellType: u8.slice(o, o + n), dataset: u8.slice(o + n, o + 2 * n), condition: u8.slice(o + 2 * n, o + 3 * n) };
}

// a gene record of genes.bin (genes/<i>.bin.gz in the atlas): uint32 n | f32 vmax | u32 delta-encoded cell indices x n | u8 quantised values x n
// value = q * vmax / 255 (error at most vmax / 510)
export function parseGene(u8) {
  const dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);
  const n = dv.getUint32(0, true), vmax = dv.getFloat32(4, true);
  const idx = new Uint32Array(n), val = new Float32Array(n);
  let acc = 0;
  for (let i = 0; i < n; i++) { acc += dv.getUint32(8 + 4 * i, true); idx[i] = acc; }
  const o = 8 + 4 * n;
  for (let i = 0; i < n; i++) val[i] = (u8[o + i] * vmax) / 255;
  return { n, vmax, idx, val };
}

// Column-oriented results (one array per column) to row objects
export function rowsOf(cols) {
  const keys = Object.keys(cols).filter((k) => Array.isArray(cols[k]));
  const n = cols[keys[0]].length;
  const rows = new Array(n);
  for (let i = 0; i < n; i++) { const r = {}; for (const k of keys) r[k] = cols[k][i]; rows[i] = r; }
  return rows;
}
