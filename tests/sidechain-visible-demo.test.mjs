// Sidechain dynamic EQ visibility + demo kick key oracle (2026-12-17).
// Presence/efficacy/leak. Run: node website/tests/sidechain-visible-demo.test.mjs
import { readFileSync } from "node:fs";
import { createRequire } from "node:module";
const Q = createRequire(import.meta.url)("../qleebo-dsp.js");
const html = readFileSync(new URL("../index.html", import.meta.url), "utf8");
let pass = 0, fail = 0;
const check = (n, c, d = "") => { if (c) { pass++; console.log("ok  ", n, d); } else { fail++; console.log("FAIL", n, d); } };

// ---- presence: impossible to miss, one workstation ----
check("sticky nav link to panel", /href="#scDynPanel"[^>]*>[^<]*Sidechain dynamic EQ/.test(html));
check("banner names sidechain panel + jump link",
  html.includes('id="newBanner"') && /SIDECHAIN DYNAMIC EQ/.test(html.slice(html.indexOf('id="newBanner"'), html.indexOf('id="newBanner"') + 700)));
check("AUTO card prominent jump box", html.includes('id="scJumpBox"') && html.indexOf('id="scJumpBox"') < html.indexOf('id="scDynPanel"'));
check("panel heading", html.includes('id="scDynHead"') && /SIDECHAIN DYNAMIC EQ — 4 bands/.test(html));
check("demo key button + honest label", html.includes('id="scDemoKeyBtn"') && /demo kick key/i.test(html) && /not your stem/i.test(html));
check("GR canvas + peak-only caption (no fake curve)",
  html.includes('id="scGrCanvas"') && html.includes('id="scGrRead"') && /peak/i.test(html) && /no time curve invented/i.test(html));
check("freq+Q editable x4 (DSP supports freq/Q)",
  (html.match(/class="sc-freq"/g) || []).length === 4 && (html.match(/class="sc-q"/g) || []).length === 4);
check("readBands wires freq/Q inputs", /sc-freq/.test(html.slice(html.indexOf("function readBands"), html.indexOf("function readBands") + 700)) &&
  /sc-q/.test(html.slice(html.indexOf("function readBands"), html.indexOf("function readBands") + 700)));
check("run uses demo key when no stem", /makeDemoKickKey\(n,src\.sr\)/.test(html));
check("zero FlowDAW refs", !/flowdaw/i.test(html));
check("no split page link", !/href="daw\.html"/.test(html));

// ---- efficacy: extract the exact demo-key generator shipped in the page ----
const m = html.match(/\/\*demo-key-start\*\/([\s\S]*?)\/\*demo-key-end\*\//);
check("demo key generator extractable", !!m);
const makeDemoKickKey = m ? new Function(m[1] + "; return makeDemoKickKey;")() : null;
const sr = 48000, n = sr * 4;
const prog = Float64Array.from({ length: n }, (_, i) =>
  0.5 * Math.sin(2 * Math.PI * 60 * i / sr) + 0.3 * Math.sin(2 * Math.PI * 6000 * i / sr));
const band = (freq, Qv = 1) => ({ freq, Q: Qv, source: "external", thresholdDb: -24, ratio: 4,
  attackMs: 5, releaseMs: 120, rangeDb: -12, kneeDb: 6, gainDb: 0, enabled: true });
if (makeDemoKickKey) {
  const key = makeDemoKickKey(n, sr);
  const key2 = makeDemoKickKey(n, sr);
  check("demo key deterministic + finite + bounded",
    key.L.every((v, i) => v === key2.L[i] && Number.isFinite(v) && Math.abs(v) <= 1.3));
  check("demo key has pulses (not silence/constant)",
    Math.max(...key.L.subarray(0, sr)) > 0.5 && Math.max(...key.L.subarray(sr, sr + 1000)) > 0.3);
  const ducks = [60, 250, 1000, 6000].map(f =>
    Q.sidechainDynamicEqProcess(prog, prog, sr, { bands: [band(f)], sidechainL: key.L, sidechainR: key.R }).evidence[0].peakDuckDb);
  check("demo key ducks 60 Hz external band >6 dB", ducks[0] > 6, ducks.map(d => d.toFixed(2)).join("/"));
  check("demo key ducks all 4 default external bands >2 dB", ducks.every(d => d > 2), ducks.map(d => d.toFixed(2)).join("/"));
  // freq/Q really reach the DSP (evidence freq echoes, Q changes duck)
  const q8 = Q.sidechainDynamicEqProcess(prog, prog, sr, { bands: [band(60, 8)], sidechainL: key.L, sidechainR: key.R });
  check("editable freq/Q reach DSP", q8.evidence[0].freq === 60 && Math.abs(q8.evidence[0].peakDuckDb - ducks[0]) > 0.5,
    `Q1=${ducks[0].toFixed(2)} Q8=${q8.evidence[0].peakDuckDb.toFixed(2)}`);
  // ---- leak: absent external = exactly 0 + bit-identical; distant narrow band barely ducks ----
  const absent = Q.sidechainDynamicEqProcess(prog, prog, sr, { bands: [band(60)] });
  check("absent external duck exactly 0, present=false",
    absent.evidence[0].peakDuckDb === 0 && absent.evidence[0].sidechainPresent === false);
  check("absent external output bit-identical", absent.L.every((v, i) => v === prog[i]));
  const distant = Q.sidechainDynamicEqProcess(prog, prog, sr, { bands: [band(6000, 8)], sidechainL: key.L, sidechainR: key.R });
  check("leak: distant 6 kHz Q8 ducks <1 dB (vs 60 Hz >6)",
    distant.evidence[0].peakDuckDb < 1, distant.evidence[0].peakDuckDb.toFixed(3));
  const off = Q.sidechainDynamicEqProcess(prog, prog, sr, { bands: [{ ...band(60), source: "off" }], sidechainL: key.L, sidechainR: key.R });
  check("off band with demo key duck 0 bit-identical",
    off.evidence[0].peakDuckDb === 0 && off.L.every((v, i) => v === prog[i]));
}
console.log(`${pass}/${pass + fail}`);
process.exit(fail ? 1 : 0);
