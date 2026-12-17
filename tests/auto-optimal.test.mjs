// Oracle: one-button AUTO OPTIMAL, strict hierarchy [0]..[7], tier
// invariants block later moves, measured only-improving, progress+cancel,
// A/B loudness-matched. Run: node website/tests/auto-optimal.test.mjs
import { createRequire } from "node:module";
const Q = createRequire(import.meta.url)("../qleebo-dsp.js");
let pass = 0, fail = 0;
const check = (n, c, d = "") => { if (c) { pass++; console.log("ok  ", n, d); } else { fail++; console.log("FAIL", n, d); } };
function synth(sec, sr, dc = 0) {
  const n = sec * sr, L = new Float64Array(n), R = new Float64Array(n);
  let seed = 7; const rnd = () => (seed = (seed * 1103515245 + 12345) & 0x7fffffff) / 0x7fffffff;
  for (let i = 0; i < n; i++) {
    const t = i / sr, beat = (t * 124 / 60) % 1;
    const v = 0.5 * Math.sin(2 * Math.PI * 30 * t) + 0.35 * Math.sin(2 * Math.PI * 55 * t) * Math.exp(-beat * 8)
      + 0.2 * Math.sin(2 * Math.PI * 440 * t) + 0.08 * Math.sin(2 * Math.PI * 3200 * t)
      + 0.05 * Math.sin(2 * Math.PI * 16000 * t) + 0.04 * (rnd() * 2 - 1) + dc;
    L[i] = v; R[i] = v * 0.92 + 0.03 * Math.sin(2 * Math.PI * 220 * t);
  }
  return [L, R];
}
const finite = a => { for (const v of a) if (!isFinite(v)) return false; return true; };
const same = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
const sum = a => { let s = 0; for (const v of a) s += v; return s; };

// defaults: optimal preset is the default, noise-add off
check("AUTO_OPTIMAL_DEFAULTS exported", !!Q.AUTO_OPTIMAL_DEFAULTS);
check("default streaming -14/-1", Q.AUTO_OPTIMAL_DEFAULTS?.preset === "streaming" && Q.AUTO_OPTIMAL_DEFAULTS?.targetLufs === -14 && Q.AUTO_OPTIMAL_DEFAULTS?.ceilingDb === -1);
check("default repair on, noise-add off, compensation on", Q.AUTO_OPTIMAL_DEFAULTS?.spectralRepair === true && Q.AUTO_OPTIMAL_DEFAULTS?.noiseAdd === false && Q.AUTO_OPTIMAL_DEFAULTS?.compensation?.sub === true && Q.AUTO_OPTIMAL_DEFAULTS?.compensation?.air === true);

// tier gate judge: violations named, clean pass
{
  const before = { lufs: -14, truePeakDb: -6, monoLossDb: -1, correlation: 0.9, crestDb: 10, dcDb: -80, pinkScore: 80, sideMidRatio: 0.3 };
  const bad = { ...before, monoLossDb: -3, correlation: 0.7, truePeakDb: -2 };
  const g = Q.optimalStageGate(before, bad, { allowance: 0.25, floors: { monoLossMin: -1.5, corrMin: 0.85, peakMaxDb: -5 } });
  check("gate blocks mono/corr/peak tier violations", g.accept === false && g.violations.length >= 3, g.violations.join(";"));
  const good = { ...before, monoLossDb: -0.8 };
  check("gate accepts clean stage", Q.optimalStageGate(before, good, { allowance: 0.25, floors: { monoLossMin: -1.5, corrMin: 0.85, peakMaxDb: -5 } }).accept === true);
}

// removal compensation in dsp core: gate-off identical, no-removal no invention, hostile
{
  const sr = 48000, [L, R] = synth(1, sr);
  const off = Q.removalCompensationProcess(L, R, sr, { sub: false, air: false });
  check("compensation gate-off bit-identical", same(off.L, L) && same(off.R, R));
  const sil = new Float64Array(sr);
  const s = Q.removalCompensationProcess(sil, sil, sr, { sub: true, air: true });
  check("compensation silence invents nothing", s.L.every(v => v === 0) && s.compSubRmsDb < -100 && s.compAirRmsDb < -100, `${s.compSubRmsDb} ${s.compAirRmsDb}`);
  const on = Q.removalCompensationProcess(L, R, sr, { sub: true, air: true });
  check("compensation measured removed+comp RMS", on.removedSubRmsDb > -40 && on.compSubRmsDb > -60 && finite(on.L), `${on.removedSubRmsDb.toFixed(1)} ${on.compSubRmsDb.toFixed(1)} ${on.removedAirRmsDb.toFixed(1)} ${on.compAirRmsDb.toFixed(1)}`);
  const h = Float64Array.from(L); h[10] = NaN; h[11] = Infinity;
  const hr = Q.removalCompensationProcess(h, R, sr, { sub: true, air: false });
  check("compensation hostile finite + counted", finite(hr.L) && hr.hostile >= 2, String(hr.hostile));
}

// A/B loudness matched: attenuate louder only, delta ~0
{
  const sr = 48000, [L, R] = synth(2, sr);
  const loudL = L.map(v => v * 2), loudR = R.map(v => v * 2);
  const ab = await Q.loudnessMatchedABAsync(L, R, loudL, loudR, sr, {});
  check("AB matched delta <0.05 LU", Math.abs(ab.deltaLu) < 0.05, ab.deltaLu.toFixed(4));
  check("AB gains attenuate-only (no clip invention)", ab.gainDbA <= 0.001 && ab.gainDbB <= 0.001 && ab.gainDbB < -5, `${ab.gainDbA.toFixed(2)} ${ab.gainDbB.toFixed(2)}`);
}

// full one-button run
{
  const sr = 48000, [L, R] = synth(3, sr, 0.02);
  const inCopy = Float64Array.from(L);
  const prog = []; const t0 = Date.now();
  const r = await Q.autoOptimalAsync(L, R, sr, { budgetMs: 4, onProgress: f => prog.push(f) });
  const ms = Date.now() - t0;
  check("optimal returns result", !!r, ms + "ms");
  check("input not mutated (leak)", same(L, inCopy));
  check("stage order strict 0..7", r.stages.map(s => s.order).join(",") === "0,1,2,3,4,5,6,7", r.stages.map(s => s.order + ":" + s.status).join(" "));
  check("every stage measured before+after", r.stages.every(s => s.before && s.after && isFinite(s.objectiveBefore) && isFinite(s.objectiveAfter)));
  check("every stage logged in moves", r.stages.every(s => r.moves.some(m => m.stage === s.id)));
  check("final LUFS near -14", Math.abs(r.after.lufs + 14) < 1.5, r.after.lufs.toFixed(2));
  check("final TP within ceiling+0.05 (fast est)", r.after.truePeakDb <= -0.95, r.after.truePeakDb.toFixed(2));
  check("winner is optimal chain on defective synth", r.winner === "optimal", r.winner);
  check("compensation stage measured RMS in log", r.moves.some(m => /removal compensation/.test(m.move) && /removed sub RMS/.test(m.move)));
  check("only-improving vs identity baseline", r.objective <= r.baselineObjective + 0.02, `${r.objective.toFixed(3)} vs ${r.baselineObjective.toFixed(3)} winner=${r.winner}`);
  check("DC removed by stage0", Math.abs(sum(r.L) / r.L.length) < 0.005, (sum(r.L) / r.L.length).toExponential(2));
  check("AB present + matched", r.ab && Math.abs(r.ab.deltaLu) < 0.1, r.ab?.deltaLu.toFixed(4));
  check("progress monotonic to 1", prog.length > 5 && prog.every((f, i) => i === 0 || f >= prog[i - 1]) && prog[prog.length - 1] === 1, prog.length + " ticks");
  check("finite output", finite(r.L) && finite(r.R));
  const r2 = await Q.autoOptimalAsync(L, R, sr, { budgetMs: 4 });
  check("deterministic repeat", sum(r.L) === sum(r2.L) && sum(r.R) === sum(r2.R), sum(r.L).toPrecision(15));
  console.log("stages:", r.stages.map(s => `[${s.order}]${s.id}=${s.status} obj ${s.objectiveBefore.toFixed(2)}->${s.objectiveAfter.toFixed(2)}`).join(" "));
  console.log("moves:", r.moves.map(m => m.stage).join(","));
}

// cancel, silence, strength 0, hostile, external sidechain label
{
  const sr = 48000, [L, R] = synth(1.5, sr);
  let ticks = 0;
  const c = await Q.autoOptimalAsync(L, R, sr, { budgetMs: 1, isCancelled: () => ++ticks > 3 });
  check("cancel returns null, no partial", c === null);
  const sil = new Float64Array(sr);
  const s = await Q.autoOptimalAsync(sil, sil, sr, {});
  check("silence: nothing invented, stages skipped", s.L.every(v => v === 0) && s.stages.every(x => x.status === "skipped"));
  const z = await Q.autoOptimalAsync(L, R, sr, { strength: 0 });
  check("strength 0 bit-identical bypass", same(z.L, L) && same(z.R, R));
  const h = Float64Array.from(L); h[100] = NaN; h[200] = Infinity;
  const hr = await Q.autoOptimalAsync(h, R, sr, {});
  check("hostile input finite output", finite(hr.L) && finite(hr.R));
  const kick = new Float64Array(L.length);
  for (let i = 0; i < kick.length; i++) { const beat = (i / sr * 124 / 60) % 1; kick[i] = Math.sin(2 * Math.PI * 55 * i / sr) * Math.exp(-beat * 10); }
  const ext = await Q.autoOptimalAsync(L, R, sr, { sidechainL: kick, sidechainR: kick, bpm: 124 });
  check("external sidechain labelled external", ext.moves.some(m => /external sidechain/i.test(m.move || m.reason || "")));
  const int = await Q.autoOptimalAsync(L, R, sr, {});
  const hostileOpts = await Q.autoOptimalAsync(L, R, sr, { strength: NaN, macros: { warmth: NaN, punch: 99 }, targetLufs: NaN, ceilingDb: Infinity });
  check("hostile opts sanitised to defaults, finite", finite(hostileOpts.L) && hostileOpts.targetLufs === -14 && hostileOpts.ceilingDb === -1);
  check("absent sidechain labelled internal-derived, never external", int.moves.some(m => /internal-derived/i.test(m.move || m.reason || "")) && !int.moves.some(m => /external sidechain stem/i.test(m.move || m.reason || "")));
}

// index wiring: one button, progress/cancel, A/B, defaults = optimal
{
  const { readFileSync } = await import("node:fs");
  const html = readFileSync(new URL("../index.html", import.meta.url), "utf8");
  check("index AUTO OPTIMAL button", html.includes('id="autoOptimalBtn"') && html.includes("AUTO OPTIMAL — one button"));
  check("index progress+cancel+A/B", html.includes('id="autoOptimalProgBar"') && html.includes('id="autoOptimalCancelBtn"') && html.includes('id="abOriginalBtn"') && html.includes('id="abOptimalBtn"'));
  check("index handler calls autoOptimalAsync", html.includes("Q.autoOptimalAsync(L,R,sr"));
  check("index defaults optimal (streaming first, repair checked, noise off)",
    html.indexOf('value="streaming"') < html.indexOf('value="club"') &&
    /id="spectralRepairToggle" checked/.test(html) && !/id="noiseAddToggle" checked/.test(html));
  check("index hierarchy order text [0]..[7]", /\[0\] trim\/DC/.test(html) && /\[7\] glue/.test(html));
  check("no FlowDAW refs in optimal wiring", !/autoOptimal[^<]{0,200}FlowDAW/i.test(html));
}
console.log(`\n${pass}/${pass + fail} auto-optimal oracle`);
process.exit(fail ? 1 : 0);
