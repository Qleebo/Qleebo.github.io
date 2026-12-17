// Oracle: lag queue — chunked async twins bit-identical to sync,
// cancel -> null, deferred test-signal, idle rAF loops stop.
// Run: node website/tests/lag-chunk-idle.test.mjs
import { createRequire } from "node:module";
import fs from "node:fs";
const Q = createRequire(import.meta.url)("../qleebo-dsp.js");
const html = fs.readFileSync(new URL("../index.html", import.meta.url), "utf8");
let pass = 0, fail = 0;
const check = (n, c, d = "") => { if (c) { pass++; console.log("ok  ", n, d); } else { fail++; console.log("FAIL", n, d); } };
const sr = 48000;
function synth(sec, f = 440) {
  const n = sec * sr, L = new Float64Array(n), R = new Float64Array(n);
  for (let i = 0; i < n; i++) { const t = i / sr;
    const v = .5 * Math.sin(2 * Math.PI * 55 * t) + .3 * Math.sin(2 * Math.PI * f * t) + .1 * Math.sin(2 * Math.PI * 3000 * t);
    L[i] = v; R[i] = v * .9 + .2 * Math.sin(2 * Math.PI * 110 * t); }
  return [L, R];
}
const same = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
async function maxGap(fn) {
  let max = 0, last = performance.now();
  const iv = setInterval(() => { const n = performance.now(); max = Math.max(max, n - last); last = n; }, 2);
  const t0 = performance.now(); const r = await fn();
  clearInterval(iv); return { r, max: Math.round(max), tot: Math.round(performance.now() - t0) };
}

// spectralDuckAsync: exported, bit-identical, yields, cancel null
check("spectralDuckAsync exported", typeof Q.spectralDuckAsync === "function");
check("spectralDuck exported (sync twin kept)", typeof Q.spectralDuck === "function");
if (Q.spectralDuckAsync && Q.spectralDuck) {
  const [mL] = synth(4, 660), [pL] = synth(4, 440);
  const sync = Q.spectralDuck(mL, pL, sr, 6);
  let prog = 0;
  const g = await maxGap(() => Q.spectralDuckAsync(mL, pL, sr, 6, { budgetMs: 1, onProgress: () => prog++ }));
  check("spectralDuckAsync bit-identical out", same(g.r.out, sync.out));
  check("spectralDuckAsync identical energies", g.r.duckEnergy === sync.duckEnergy && g.r.totalEnergy === sync.totalEnergy && g.r.reductionDb === sync.reductionDb,
    `red ${g.r.reductionDb.toFixed(3)} dB`);
  check("spectralDuckAsync yields (progress>4, gap<sync/3)", prog > 4 && g.max < 400, `prog ${prog} maxGap ${g.max}ms tot ${g.tot}ms`);
  const c = await Q.spectralDuckAsync(mL, pL, sr, 6, { isCancelled: () => true });
  check("spectralDuckAsync cancel -> null", c === null);
  const sil = await Q.spectralDuckAsync(new Float64Array(4096), new Float64Array(4096), sr, 6, {});
  check("spectralDuckAsync silence finite zero-ish", sil.out.every(v => v === 0) && sil.duckEnergy === 0);
  const hostile = await Q.spectralDuckAsync(Float64Array.from([NaN, Infinity, .5, -.5]), Float64Array.from([.5, NaN, Infinity, 0]), sr, 6, {});
  check("spectralDuckAsync hostile finite", hostile.out.every(isFinite));
}
// translationGuardAsync (phone/mono translation): bit-identical, cancel
check("translationGuardAsync exported", typeof Q.translationGuardAsync === "function");
if (Q.translationGuardAsync) {
  const [L, R] = synth(4);
  const sync = Q.translationGuard(L.slice(), R.slice(), sr, 1);
  let prog = 0;
  const g = await maxGap(() => Q.translationGuardAsync(L.slice(), R.slice(), sr, 1, { budgetMs: 1, onProgress: () => prog++ }));
  check("translationGuardAsync bit-identical", same(g.r[0], sync[0]) && same(g.r[1], sync[1]), `maxGap ${g.max}ms prog ${prog}`);
  check("translationGuardAsync strength0 identity", await (async () => { const z = await Q.translationGuardAsync(L, R, sr, 0, {}); return z[0] === L && z[1] === R; })());
  check("translationGuardAsync cancel -> null", (await Q.translationGuardAsync(L, R, sr, 1, { isCancelled: () => true })) === null);
}
// autoMixStemsAsync uses chunked duck: no >600ms gap on 4s stems (VM-scaled)
{
  const [aL, aR] = synth(4, 440), [bL, bR] = synth(4, 660);
  const g = await maxGap(() => Q.autoMixStemsAsync(
    [{ name: "vox", priority: 10, L: aL, R: aR }, { name: "synth", priority: 0, L: bL, R: bR }], sr, { budgetMs: 4 }));
  check("autoMixStemsAsync 4s finite + gap bounded", !!g.r && g.r.L.every(isFinite) && g.max < 600,
    `maxGap ${g.max}ms tot ${g.tot}ms`);
  check("autoMixStemsAsync cancel -> null",
    (await Q.autoMixStemsAsync([{ name: "a", priority: 1, L: aL, R: aR }], sr, { isCancelled: () => true })) === null);
}
// index: deferred + chunked test signal, idle loops stop, PERFECT chunked
check("index: makeTestSignalAsync chunked exists", /async function makeTestSignalAsync/.test(html));
check("index: init defers test signal (idle/timeout, not sync loadSource(makeTestSignal()))",
  !/loadSource\(makeTestSignal\(\),"Synthetic dance loop generated in code at 48 kHz — kick, sub bass, hats, pad, pluck\. Deliberately imperfect: hot peaks/.test(html)
  && /requestIdleCallback|setTimeout\(.*makeTestSignalAsync|deferTestSignal/.test(html));
check("index: tick stops when not playing", /function tick\(ts\)\{[\s\S]{0,400}if\(!playing\)\{?_tickOn=false/.test(html));
check("index: drawLoop stops when idle/silent", /function drawLoop\(ts\) \{[\s\S]{0,600}_drawOn = false/.test(html));
check("index: bridge stops when no transport playing", /function bridge\(ts\)\{[\s\S]{0,2500}_bridgeOn=false/.test(html));
check("index: watchdog not perpetual (activity-gated)", /watchUntil|_watchOn/.test(html));
check("index: PERFECT excerpt async", /await excerptAsync\(source\.L/.test(html));
check("index: limiter loops chunked (yield in applyLookaheadLimiter)",
  /async function applyLookaheadLimiter[\s\S]{0,3000}await yieldUi\(\)/.test(html));
check("index: zero FlowDAW refs", !/flowdaw/i.test(html));
check("dsp: zero FlowDAW refs", !/flowdaw/i.test(fs.readFileSync(new URL("../qleebo-dsp.js", import.meta.url), "utf8")));
console.log(`\n${pass}/${pass + fail} passed`);
process.exit(fail ? 1 : 0);
