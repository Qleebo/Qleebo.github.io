// QLEEBO web DSP oracle tests. Generated signals only. Run: node website/tests/qleebo-dsp.test.mjs
import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const Q = require("../qleebo-dsp.js");
let pass = 0, fail = 0; const fails = [];
function check(name, cond, detail = "") {
  if (cond) { pass++; } else { fail++; fails.push(name + " " + detail); console.log("FAIL", name, detail); }
}
const near = (a, b, tol) => Math.abs(a - b) <= tol;
const SR = 48000;
const sine = (f, amp, n, phase = 0) => Float64Array.from({ length: n }, (_, i) => amp * Math.sin(2 * Math.PI * f * i / SR + phase));
function harmDb(x, f, h) { // Goertzel amplitude dB rel fundamental
  const amp = (ff) => { let re = 0, im = 0; for (let i = 0; i < x.length; i++) { const a = 2 * Math.PI * ff * i / SR; re += x[i] * Math.cos(a); im -= x[i] * Math.sin(a); } return 2 * Math.hypot(re, im) / x.length; };
  return 20 * Math.log10(Math.max(amp(f * h), 1e-15) / Math.max(amp(f), 1e-15));
}
function thdDb(x, f) { let s = 0; for (let h = 2; h <= 9; h++) s += Math.pow(10, harmDb(x, f, h) / 10); return 10 * Math.log10(s); }
// Independent TP oracle: 16 phases, Blackman window, radius 256 — deliberately
// NOT the module estimator (8 phases, Hann, radius 192). Edge intervals use
// max(zero-pad, reflect) extension, same named edge convention, different
// kernel. No centre-sample pruning (that misses sign-matched kernels).
const IND_R = 256, IND_KERNELS = (() => {
  const ks = [];
  for (let p = 1; p < 16; p++) {
    const w = new Float64Array(2 * IND_R); let sum = 0;
    for (let j = 0; j < 2 * IND_R; j++) {
      const d = p / 16 - (j - IND_R + 1);
      const s = Math.sin(Math.PI * d) / (Math.PI * d);
      w[j] = s * (0.42 + 0.5 * Math.cos(Math.PI * d / IND_R) + 0.08 * Math.cos(2 * Math.PI * d / IND_R));
      sum += w[j];
    }
    for (let j = 0; j < 2 * IND_R; j++) w[j] /= sum;
    ks.push(w);
  }
  return ks;
})();
function bruteTpDb(chans) {
  let peak = 0;
  for (const x of chans) for (let i = 0; i < x.length; i++) peak = Math.max(peak, Math.abs(x[i]));
  for (const x of chans) {
    const n = x.length;
    const get = (idx, mode) => {
      if (idx >= 0 && idx < n) return x[idx];
      if (mode === "zero") return 0;
      const per = 2 * (n - 1); let m = ((idx % per) + per) % per;
      return x[m < n ? m : per - m];
    };
    for (let i = 0; i < n - 1; i++) for (const mode of ["zero", "reflect"]) {
      const interior = i - IND_R + 1 >= 0 && i + IND_R < n;
      if (mode === "reflect" && interior) continue; // identical to zero-pad interior
      for (const w of IND_KERNELS) {
        let v = 0;
        if (interior) { const b = i - IND_R + 1; for (let j = 0; j < 2 * IND_R; j++) v += x[b + j] * w[j]; }
        else for (let j = 0; j < 2 * IND_R; j++) v += get(i - IND_R + 1 + j, mode) * w[j];
        const av = Math.abs(v); if (av > peak) peak = av;
      }
    }
  }
  return 20 * Math.log10(Math.max(peak, 1e-15));
}
const fadeEdges = (x, fade = 512) => Float64Array.from(x, (v, i) => {
  const g = Math.min(1, i / fade, (x.length - 1 - i) / fade);
  return v * (0.5 - 0.5 * Math.cos(Math.PI * Math.max(0, g)));
});

/* A truth: identity at zero, ceiling, dither, TP */
{
  const x = sine(1000, 0.5, 4800);
  check("sat k=0 bit-identity", x.every(v => Q.tanhSat(v, 0) === v));
  const curve = Q.makeTanhCurve(0, 1024);
  check("sat curve0 identity grid", near(curve[0], -1, 1e-6) && near(curve[1023], 1, 1e-6) && near(curve[512], 1 / 1023, 2e-3), curve[512]);
  check("sat THD monotonic in k", thdDb(Float64Array.from(x, v => Q.tanhSat(v, 0.5)), 1000) < thdDb(Float64Array.from(x, v => Q.tanhSat(v, 2)), 1000));
  check("sat silence->silence", Q.tanhSat(0, 3) === 0);
  check("sat NaN guarded", Q.tanhSat(NaN, 2) === 0 && Q.tanhSat(Infinity, 2) === 0);
  const c = Math.pow(10, -1 / 20);
  check("ceiling identity below knee", Q.ceilingClip(0.5, -1, true) === 0.5 && Q.ceilingClip(-0.5, -1, true) === -0.5);
  check("ceiling bypass identity hot", Q.ceilingClip(2, -1, false) === 2);
  check("ceiling caps hot", Math.abs(Q.ceilingClip(10, -1, true)) <= c && Math.abs(Q.ceilingClip(10, -1, true)) > 0.99 * c);
  check("ceiling monotonic", Q.ceilingClip(0.9, -1, true) < Q.ceilingClip(2, -1, true));
  // TP estimator vs known: interior accuracy on faded-edge sines (abrupt
  // edges are a named conservative over-read, pinned separately below)
  const fs4 = fadeEdges(sine(SR / 4, 1, 4800, Math.PI / 4));
  check("TP fs/4 faded error <=0.05dB", near(Q.truePeakDb([fs4]), 0, 0.05), Q.truePeakDb([fs4]));
  const s12 = fadeEdges(sine(12000, 0.8, 48000, 0.7));
  check("TP 12k faded error <=0.05dB", near(Q.truePeakDb([s12]), 20 * Math.log10(0.8), 0.05), Q.truePeakDb([s12]));
  check("TP silence floor", Q.truePeakDb([new Float64Array(100)]) <= -119);
  check("TP DC plateau faded exact", near(Q.truePeakDb([fadeEdges(new Float64Array(4800).fill(0.5))]), -6.0206, 0.01),
    Q.truePeakDb([fadeEdges(new Float64Array(4800).fill(0.5))]));
  // Abrupt edges: max(zero-pad, reflect) extension is conservative (Tier0
  // safety over edge accuracy) — over-reads, never under-reads these.
  const fs4Abrupt = sine(SR / 4, 1, 4800, Math.PI / 4);
  check("TP abrupt fs/4 edge conservative over-read", Q.truePeakDb([fs4Abrupt]) > 0.3 && Q.truePeakDb([fs4Abrupt]) < 0.85,
    Q.truePeakDb([fs4Abrupt]));
  check("TP abrupt DC step conservative over-read", Q.truePeakDb([new Float64Array(1000).fill(0.5)]) > -5.5,
    Q.truePeakDb([new Float64Array(1000).fill(0.5)]));
  // Hot-noise ceiling enforcement, multiple seeds, verified by the
  // independent radius-256 Blackman estimator: <= ceiling + 0.05.
  for (const seed of [42, 1, 7, 99, 1234, 2026]) {
    const rng = Q.mulberry32(seed);
    const nL = Float64Array.from({ length: 16384 }, () => (rng() * 2 - 1) * 1.5);
    const nR = Float64Array.from({ length: 16384 }, () => (rng() * 2 - 1) * 1.5);
    const res = Q.enforceCeiling(nL, nR, -1);
    const ind = bruteTpDb([nL, nR]);
    console.log("TP hot noise seed", seed, "module", res.tpDb.toFixed(3), "independent256", ind.toFixed(3));
    check("hot noise seed " + seed + " enforced (module <= ceiling-margin)", res.tpDb <= -1.25, res.tpDb);
    check("hot noise seed " + seed + " enforced (independent256 <= ceiling+0.05)", ind <= -1 + 0.05, ind);
  }
  const sq = Float64Array.from({ length: 16384 }, (_, i) => (Math.sin(2 * Math.PI * 100 * i / SR) >= 0 ? 1.2 : -1.2));
  const sq2 = Float64Array.from(sq); const r2 = Q.enforceCeiling(sq, sq2, -1);
  check("hot square enforced (independent256)", bruteTpDb([sq, sq2]) <= -1 + 0.05, bruteTpDb([sq, sq2]) + " it=" + r2.iterations);
  // Edge-concentrated peaks must be measured, not skipped as non-interior.
  const edgeAlt = new Float64Array(8192); for (let i = 0; i < 64; i++) edgeAlt[i] = i % 2 ? -1.26 : 1.26;
  const eaR = Float64Array.from(edgeAlt); Q.enforceCeiling(edgeAlt, eaR, -1);
  check("edge alternating burst enforced (independent256)", bruteTpDb([edgeAlt, eaR]) <= -1 + 0.05, bruteTpDb([edgeAlt, eaR]));
  const edgeNoise = new Float64Array(8192); const rngE = Q.mulberry32(5);
  for (let i = 0; i < 32; i++) edgeNoise[i] = (rngE() * 2 - 1) * 1.5;
  const enR = Float64Array.from(edgeNoise); Q.enforceCeiling(edgeNoise, enR, -1);
  check("edge noise burst enforced (independent256)", bruteTpDb([edgeNoise, enR]) <= -1 + 0.05, bruteTpDb([edgeNoise, enR]));
  const tailNoise = new Float64Array(8192); const rngT = Q.mulberry32(6);
  for (let i = 8192 - 32; i < 8192; i++) tailNoise[i] = (rngT() * 2 - 1) * 1.5;
  const tnR = Float64Array.from(tailNoise); Q.enforceCeiling(tailNoise, tnR, -1);
  check("tail noise burst enforced (independent256)", bruteTpDb([tailNoise, tnR]) <= -1 + 0.05, bruteTpDb([tailNoise, tnR]));
  // Adversarial sign-matched kernel: centre samples zero, surroundings
  // aligned with sinc signs — centre-sample pruning would miss this peak.
  const signMatched = new Float64Array(4096), ctr = 2048;
  for (let j = -160; j <= 160; j++) {
    if (j === 0 || j === 1) continue;
    const d = 0.5 - j;
    signMatched[ctr + j] = 0.5 * Math.sign(Math.sin(Math.PI * d) / (Math.PI * d));
  }
  const smModule = Q.truePeakDb([signMatched]), smInd = bruteTpDb([signMatched]);
  console.log("TP sign-matched module", smModule.toFixed(3), "independent256", smInd.toFixed(3));
  check("TP sign-matched kernel peak found (>> sample peak)", smModule > 3, smModule);
  check("TP sign-matched within 0.4dB of independent256", Math.abs(smModule - smInd) <= 0.4, smModule + " vs " + smInd);
  const quiet = sine(1000, 0.5, 4800), quiet2 = Float64Array.from(quiet), orig = Float64Array.from(quiet);
  Q.enforceCeiling(quiet, quiet2, -1);
  check("below ceiling identity", quiet.every((v, i) => v === orig[i]));
  // dither
  const a = Q.encodeWav24Data(quiet, quiet2, SR, 1337), b = Q.encodeWav24Data(quiet, quiet2, SR, 1337), d = Q.encodeWav24Data(quiet, quiet2, SR, 99);
  check("dither seeded repeat-identical", a.length === b.length && a.every((v, i) => v === b[i]));
  check("dither seed diverges", a.some((v, i) => v !== d[i]));
  check("wav header", String.fromCharCode(...a.slice(0, 4)) === "RIFF" && a.length === 44 + quiet.length * 6);
  const rng2 = Q.mulberry32(7); let mean = 0, varr = 0; const N = 200000, vals = [];
  for (let i = 0; i < N; i++) { const e = Q.tpdfDither(rng2); vals.push(e); mean += e / N; }
  for (const e of vals) varr += (e - mean) ** 2 / N;
  const lsb = 1 / 8388608;
  check("TPDF mean ~0", Math.abs(mean) < 0.02 * lsb, mean / lsb);
  check("TPDF var = lsb^2/6 +-10%", near(varr, lsb * lsb / 6, lsb * lsb / 6 * 0.1), varr / (lsb * lsb));
  check("TPDF bounded +-1 lsb", vals.every(e => Math.abs(e) <= lsb));
}

/* B phase toolkit */
{
  const x = sine(440, 0.5, 4800);
  check("corr mono exact", near(Q.correlation(x, x), 1, 1e-12));
  check("corr antiphase exact", near(Q.correlation(x, Float64Array.from(x, v => -v)), -1, 1e-12));
  check("corr silence null", Q.correlation(new Float64Array(10), new Float64Array(10)) === null);
  check("mono loss identical 0", near(Q.monoLossDb(x, x), 0, 1e-9));
  const rng = Q.mulberry32(3);
  const u1 = Float64Array.from({ length: SR }, () => rng() * 2 - 1), u2 = Float64Array.from({ length: SR }, () => rng() * 2 - 1);
  check("mono loss uncorrelated -3.01", near(Q.monoLossDb(u1, u2), -3.01, 0.15), Q.monoLossDb(u1, u2));
  const bands = Q.bandCorrelation(x, x, SR);
  check("band corr identical ~1", bands.every(bd => bd.corr === null || bd.corr > 0.99), JSON.stringify(bands));
  const anti = Q.bandCorrelation(x, Float64Array.from(x, v => -v), SR);
  const mid = anti.find(bd => bd.lo <= 440 && bd.hi >= 440);
  check("band corr antiphase -1 + mono loss floor", mid.corr < -0.99 && mid.monoLossDb < -60, JSON.stringify(mid));
  check("polarity invert exact", Q.invert(Float64Array.from([0.5, -0.25]))[0] === -0.5);
  // asymmetric stack from research: rotator conditional
  const asym = new Float64Array(SR);
  for (let i = 0; i < SR; i++) { let v = 0; for (let h = 1; h <= 11; h++) v += Math.sin(2 * Math.PI * 120 * h * i / SR + (h % 2 === 0 ? Math.PI / 2 : 0)) / h; asym[i] = v * 0.4; }
  const gate = Q.evaluateRotator(asym, asym, SR, 200);
  console.log("rotator asym", JSON.stringify(gate));
  check("rotator crest improves on asym", gate.deltaDb > 0.2, gate.deltaDb);
  check("rotator gate = delta>=0.5 rule", gate.engage === (gate.deltaDb >= 0.5 && gate.tpAfterDb <= gate.tpBeforeDb + 0.01));
  const sym = sine(1000, 0.5, SR);
  const g2 = Q.evaluateRotator(sym, sym, SR, 200);
  check("rotator sine crest ~unchanged, gate off", Math.abs(g2.deltaDb) < 0.1 && !g2.engage, JSON.stringify(g2));
  const rot = Q.allpassRotator(sine(1000, 0.5, SR), SR, 200, 4);
  const rms = a => Math.sqrt(a.reduce((s, v) => s + v * v, 0) / a.length);
  check("allpass unity magnitude (RMS)", near(20 * Math.log10(rms(rot.slice(4800)) / rms(sine(1000, 0.5, SR - 4800))), 0, 0.05));
  check("allpass silence", Q.allpassRotator(new Float64Array(100), SR, 200, 4).every(v => v === 0));
}

/* C membrane + magnet */
{
  const imp = new Float64Array(SR); imp[0] = 1;
  const bank = Q.createModalBank({ sr: SR, f0: 110, t60: 0.6, wet: 1 });
  const wet = bank.processWet(imp);
  const ratios = [1, 1.5933, 2.1355, 2.2954, 2.6531, 2.9173];
  ratios.forEach((r, i) => {
    const f = 110 * r; let bestF = f, bestA = -1;
    for (let cents = -100; cents <= 100; cents += 2) { const ff = f * Math.pow(2, cents / 1200);
      let re = 0, im = 0; for (let n = 0; n < wet.length; n++) { const a = 2 * Math.PI * ff * n / SR; re += wet[n] * Math.cos(a); im -= wet[n] * Math.sin(a); }
      const A = Math.hypot(re, im); if (A > bestA) { bestA = A; bestF = ff; } }
    const centsErr = Math.abs(1200 * Math.log2(bestF / f));
    check("modal peak " + i + " within 5 cents", centsErr <= 5, bestF + " vs " + f + " err " + centsErr);
  });
  const onMode = Q.createModalBank({ sr: SR, f0: 110, t60: 0.6, wet: 0.3 });
  const s110 = sine(110, 0.5, SR * 2);
  const wetOn = onMode.processWet(s110).slice(SR);
  const rmsDb = a => 10 * Math.log10(a.reduce((s, v) => s + v * v, 0) / a.length);
  check("modal on-mode wet gain +-0.5dB of wet", near(rmsDb(wetOn) - rmsDb(s110.slice(SR)), 20 * Math.log10(0.3), 0.5), rmsDb(wetOn) - rmsDb(s110.slice(SR)));
  const off = Q.createModalBank({ sr: SR, f0: 110, t60: 0.6, wet: 0.3 });
  const wetOff = off.processWet(sine(440, 0.5, SR * 2)).slice(SR);
  check("modal off-mode leak < -20dB rel dry", rmsDb(wetOff) - rmsDb(s110.slice(SR)) < -20, rmsDb(wetOff) - rmsDb(s110.slice(SR)));
  const zero = Q.createModalBank({ sr: SR, f0: 110, t60: 0.6, wet: 0 });
  const inp = sine(220, 0.4, 4800);
  check("membrane amount0 identity", zero.process(inp).every((v, i) => v === inp[i]));
  check("membrane silence in -> silence (no exciter)", Q.createModalBank({ sr: SR, f0: 110, t60: 0.6, wet: 0.5 }).processWet(new Float64Array(4800)).every(v => v === 0));
  // JA
  const ja = Q.createJilesAtherton({ sr: SR });
  const H = new Float64Array(4800);
  for (let i = 0; i < 2400; i++) H[i] = 60000 * i / 2400;
  for (let i = 2400; i < 4800; i++) H[i] = 60000 * (1 - (i - 2400) / 2400);
  const M = ja.processH(H);
  check("JA remanence memory 0.1..0.35", M[M.length - 1] > 0.1 && M[M.length - 1] < 0.35, M[M.length - 1]);
  const tone = sine(1000, 0.7, SR);
  const sym = Q.createJilesAtherton({ sr: SR, drive: 1, asymmetry: 0 }).process(tone).slice(4800);
  console.log("JA sym H2/H3", harmDb(sym, 1000, 2), harmDb(sym, 1000, 3));
  check("JA symmetric H2 < -60dB", harmDb(sym, 1000, 2) < -60, harmDb(sym, 1000, 2));
  check("JA symmetric H3 present", harmDb(sym, 1000, 3) > -45 && harmDb(sym, 1000, 3) < -8, harmDb(sym, 1000, 3));
  const asymJa = Q.createJilesAtherton({ sr: SR, drive: 1, asymmetry: 0.3 }).process(tone).slice(4800);
  check("JA asymmetry raises H2", harmDb(asymJa, 1000, 2) > harmDb(sym, 1000, 2) + 10, harmDb(asymJa, 1000, 2));
  const thdLo = thdDb(Q.createJilesAtherton({ sr: SR, drive: 0.4 }).process(tone).slice(4800), 1000);
  const thdHi = thdDb(Q.createJilesAtherton({ sr: SR, drive: 1.6 }).process(tone).slice(4800), 1000);
  check("JA THD monotonic drive", thdHi > thdLo, thdLo + " -> " + thdHi);
  const thdBias = thdDb(Q.createJilesAtherton({ sr: SR, drive: 1, bias: 1 }).process(tone).slice(4800), 1000);
  const thdNoBias = thdDb(sym, 1000);
  check("JA bias proxy reduces THD", thdBias < thdNoBias, thdNoBias + " -> " + thdBias);
  check("JA amount0 identity", Q.createJilesAtherton({ sr: SR, drive: 0 }).process(inp).every((v, i) => v === inp[i]));
  check("JA silence->silence", Q.createJilesAtherton({ sr: SR, drive: 1 }).process(new Float64Array(4800)).every(v => Math.abs(v) < 1e-12));
  const burst = new Float64Array(SR); burst.set(sine(200, 0.9, 4800));
  const tail = Q.createJilesAtherton({ sr: SR, drive: 1.5 }).process(burst).slice(4800 + 2400);
  check("JA no remanence DC leak in silence tail", Math.max(...tail.map(Math.abs)) < 0.001, Math.max(...tail.map(Math.abs)));
  check("JA NaN guarded", Q.createJilesAtherton({ sr: SR, drive: 1 }).process(Float64Array.from([NaN, 0.5, Infinity])).every(Number.isFinite));
}

/* D pink + masking + tiers, pink doctrine addition */
{
  const pink = Q.pinkNoise(SR * 4, 1337, SR);
  const pink2 = Q.pinkNoise(SR * 4, 1337, SR), pink3 = Q.pinkNoise(SR * 4, 99, SR);
  check("pink seeded bit-identical", pink.every((v, i) => v === pink2[i]));
  check("pink seed diverges", pink.some((v, i) => v !== pink3[i]));
  const comp = Q.pinkCompliance(pink, SR);
  console.log("pink compliance", JSON.stringify({ score: comp.score, slope: comp.slopeDbOct, rms: comp.rmsDevDb }));
  check("pink slope -3.01+-0.15", near(comp.slopeDbOct, -3.01, 0.15), comp.slopeDbOct);
  check("pink score high >85", comp.score > 85, comp.score);
  const rng = Q.mulberry32(5);
  const white = Float64Array.from({ length: SR * 4 }, () => (rng() * 2 - 1) * 0.3);
  const compW = Q.pinkCompliance(white, SR);
  console.log("white compliance", JSON.stringify({ score: compW.score, slope: compW.slopeDbOct, rms: compW.rmsDevDb }));
  check("white slope ~0", near(compW.slopeDbOct, 0, 0.3), compW.slopeDbOct);
  check("white scores low <55", compW.score < 55, compW.score);
  check("pink silence score null", Q.pinkCompliance(new Float64Array(8192), SR).score === null);
  // smiley: pink + low/high boost via simple shelves approximated by adding filtered copies — use band levels directly
  const centers = comp.bands.map(b => b.fc);
  const smileyLevels = centers.map(f => (f < 250 || f > 4000 ? 6 : 0));
  check("smiley detector fires", Q.smileyFromBandDev(smileyLevels, centers).smiley === true);
  check("smiley flat does not fire", Q.smileyFromBandDev(centers.map(() => 0), centers).smiley === false);
  // masking asymmetry: masker hides above more than below
  const levels = centers.map(f => (Math.abs(Math.log2(f / 1000)) < 0.2 ? 80 : 0));
  const thr = Q.maskingThresholdDb(levels, centers);
  const iBelow = centers.findIndex(f => f > 450), iAbove = centers.findIndex(f => f > 1900);
  check("masking upward spread > downward", thr[iAbove] > thr[iBelow], thr[iBelow] + " vs " + thr[iAbove]);
  const delta0 = Q.audibilityDelta(levels, levels, centers);
  check("audibility delta null = inaudible", delta0.inaudible === true && delta0.maxExcessDb <= 0);
  const iMask = levels.findIndex(v => v === 80);
  const boosted = levels.map((v, i) => v + (i === iMask ? 30 : 0)); // +30dB at masker band: no masking headroom, must read audible
  check("audibility delta detects audible move", Q.audibilityDelta(levels, boosted, centers).inaudible === false);
  // tiers
  const good = Q.evaluateTiers({ tpDb: -1.2, ceilingDb: -1, dcDb: -90, corr: 0.6, monoLossDb: -1, pinkRmsDb: 1.2 });
  check("tiers pass allows tier4", good.tier4Allowed === true, JSON.stringify(good));
  const bad = Q.evaluateTiers({ tpDb: 0.5, ceilingDb: -1, dcDb: -90, corr: -0.4, monoLossDb: -8, pinkRmsDb: 1.2 });
  check("tiers fail blocks tier4 with reasons", bad.tier4Allowed === false && bad.failures.length >= 2, JSON.stringify(bad));
  // pink-excited membrane
  const exc = Q.pinkExcitedMembrane(SR * 4, 1337, SR, 110, 0.6, 0.5);
  let bestF = 110, bestA = -1;
  for (let cents = -100; cents <= 100; cents += 2) { const ff = 110 * Math.pow(2, cents / 1200);
    let re = 0, im = 0; for (let n = 0; n < exc.length; n++) { const a = 2 * Math.PI * ff * n / SR; re += exc[n] * Math.cos(a); im -= exc[n] * Math.sin(a); }
    const A = Math.hypot(re, im); if (A > bestA) { bestA = A; bestF = ff; } }
  check("pink exciter modal peak near fundamental (pink 1/f tilt shifts PSD peak below mode; impulse oracle is +-5 cents)", Math.abs(1200 * Math.log2(bestF / 110)) <= 30, bestF);
  check("pink exciter amount0 silence", Q.pinkExcitedMembrane(4800, 1, SR, 110, 0.6, 0).every(v => v === 0));
  const exc2 = Q.pinkExcitedMembrane(SR * 4, 1337, SR, 110, 0.6, 0.5);
  check("pink exciter seeded identical", exc.every((v, i) => v === exc2[i]));
  // repair infill
  const src = sine(440, 0.4, SR); const rngN = Q.mulberry32(11);
  for (let i = 0; i < SR; i++) src[i] += (rngN() * 2 - 1) * 0.05;
  const gapped = Float64Array.from(src); const gs = 20000, ge = 24800;
  for (let i = gs; i < ge; i++) gapped[i] = 0;
  const repaired = Q.repairGap(gapped, gs, ge, SR, 777);
  check("repair outside gap bit-identical", repaired.every((v, i) => i >= gs && i < ge || v === gapped[i]));
  const rmsGap = Math.sqrt(repaired.slice(gs, ge).reduce((s, v) => s + v * v, 0) / (ge - gs));
  const rmsCtx = Math.sqrt(src.slice(gs - 4800, gs).reduce((s, v) => s + v * v, 0) / 4800);
  check("repair gap RMS within 6dB of context", near(20 * Math.log10(rmsGap / rmsCtx), 0, 6), 20 * Math.log10(rmsGap / rmsCtx));
  check("repair deterministic", Q.repairGap(gapped, gs, ge, SR, 777).every((v, i) => v === repaired[i]));
  check("repair boundary continuity", Math.abs(repaired[gs] - repaired[gs - 1]) < 0.2 && Math.abs(repaired[ge] - repaired[ge - 1]) < 0.2,
    Math.abs(repaired[gs] - repaired[gs - 1]) + "," + Math.abs(repaired[ge] - repaired[ge - 1]));
}

/* E morph + adversarial */
{
  const A = { trimDb: -6, width: 0.5, drive: 0.2, monoHz: 80 };
  const B = { trimDb: 6, width: 2.0, drive: 0.8, monoHz: 160 };
  const spec = { trimDb: "db", width: "log", drive: "lin", monoHz: "log" };
  const m0 = Q.morphParams(A, B, 0, spec), m1 = Q.morphParams(A, B, 1, spec), mm = Q.morphParams(A, B, 0.5, spec);
  check("morph endpoint A exact", Object.keys(A).every(k => m0[k] === A[k]));
  check("morph endpoint B exact", Object.keys(B).every(k => m1[k] === B[k]));
  check("morph midpoint dB = mean", mm.trimDb === 0);
  check("morph midpoint log = geometric mean", near(mm.width, 1, 1e-12) && near(mm.monoHz, Math.sqrt(80 * 160), 1e-9));
  check("morph midpoint lin = mean", near(mm.drive, 0.5, 1e-12));
  const hot = new Float64Array(4800).fill(2);
  check("adversarial DC ceiling finite", Number.isFinite(Q.ceilingClip(2, -1, true)) && Q.truePeakDb([hot]) > 5.9);
  check("adversarial NaN TP guarded", Number.isFinite(Q.truePeakDb([Float64Array.from([NaN, 0.5, -0.5])])));
  const nanHot = Float64Array.from([NaN, 2, -2, Infinity]);
  Q.enforceCeiling(nanHot, null, -1);
  check("enforceCeiling sanitises NaN/Inf in place", [...nanHot].every(Number.isFinite) && nanHot[0] === 0 && nanHot[3] === 0);
  check("sanitize", Q.sanitize(NaN) === 0 && Q.sanitize(0.5) === 0.5);
}

/* F catalogue tricks + waveguide/plate (licence-cited in dsp header) */
{
  const ks = Q.karplusStrong(220, SR, 1, 42, 1.2);
  let bestF=220,bestA=-1;
  for(let cents=-100;cents<=100;cents+=2){const ff=220*Math.pow(2,cents/1200);let re=0,im=0;
    for(let n=4800;n<ks.length;n++){const a=2*Math.PI*ff*n/SR;re+=ks[n]*Math.cos(a);im-=ks[n]*Math.sin(a);}
    const A=Math.hypot(re,im);if(A>bestA){bestA=A;bestF=ff;}}
  console.log("KS pitch",bestF);
  check("Karplus-Strong pitch within 10 cents", Math.abs(1200*Math.log2(bestF/220))<=10, bestF);
  const rmsSeg=a=>Math.sqrt(a.reduce((s,v)=>s+v*v,0)/a.length);
  check("KS decay: late RMS < early", rmsSeg(ks.slice(36000)) < rmsSeg(ks.slice(4800,12000))*0.7);
  check("KS seeded identical", Q.karplusStrong(220,SR,1,42,1.2).every((v,i)=>v===ks[i]));
  const gdLo=Q.plateGroupDelayMs(500,SR), gdHi=Q.plateGroupDelayMs(3000,SR);
  console.log("plate group delay ms 500/3000",gdLo,gdHi);
  check("plate dispersion HF first (LF group delay > HF); spring Bilbao-Parker queued Tier2", gdLo>gdHi, gdLo+" vs "+gdHi);
  const sp=Q.plateDisperser(sine(1000,0.5,SR),SR);
  check("plate unity magnitude RMS", near(20*Math.log10(rmsSeg(sp.slice(4800))/rmsSeg(sine(1000,0.5,SR-4800))),0,0.2));
  check("plate silence", Q.plateDisperser(new Float64Array(100),SR).every(v=>v===0));
  check("springDisperser deprecated alias = plateDisperser bit-identical",
    Q.springDisperser(sine(1000,0.5,4800),SR).every((v,i)=>v===Q.plateDisperser(sine(1000,0.5,4800),SR)[i]) &&
    Q.springGroupDelayMs(500,SR)===Q.plateGroupDelayMs(500,SR));
  // matchering findings (GPL): bounded proposal + verify before accept
  const centers=[100,200,400,800,1600,3200,6400];
  const self=Q.referenceMatchProposal(centers.map(()=>0),centers.map(()=>0),centers);
  check("reference self-match zero proposal", self.gainsDb.every(g=>g===0));
  const prop=Q.referenceMatchProposal(centers.map(()=>0),centers.map(()=>20),centers);
  check("reference proposal capped (boost<=2dB, 50% apply)", prop.gainsDb.every(g=>g<=2&&g>0), JSON.stringify(prop.gainsDb));
  const propCut=Q.referenceMatchProposal(centers.map(()=>0),centers.map(()=>-20),centers);
  check("reference cut capped -3dB", propCut.gainsDb.every(g=>g>=-3&&g<0));
  check("proposal verify accepts in-bounds", Q.verifyProposal({tpDb:-1.5,monoLossDb:-1,lufs:-10},{ceilingDb:-1,monoLossFloorDb:-3.5}).accept===true);
  const rej=Q.verifyProposal({tpDb:0.2,monoLossDb:-6,lufs:-10},{ceilingDb:-1,monoLossFloorDb:-3.5});
  check("proposal verify rejects TP+mono with reasons", rej.accept===false&&rej.reasons.length===2, JSON.stringify(rej));
  // FxNorm automix (MIT findings): effect-normalised level decisions
  const fx=Q.fxNormLevels([{name:"kick",rmsDb:-20,effect:"none"},{name:"pad",rmsDb:-20,effect:"reverb"},{name:"hat",rmsDb:-40,effect:"none"}],-14);
  check("FxNorm reverb channel gets less gain than dry at same RMS", fx[1].gainDb<fx[0].gainDb, JSON.stringify(fx));
  check("FxNorm gain clamped +-12", fx.every(c=>Math.abs(c.gainDb)<=12));
  check("FxNorm silence flagged gain0", Q.fxNormLevels([{name:"x",rmsDb:-120,effect:"none"}],-14)[0].gainDb===0);
  // DDSP harmonic+noise analysis (Apache findings)
  const harm=new Float64Array(SR); const rngH=Q.mulberry32(9);
  for(let i=0;i<SR;i++){harm[i]=0.4*Math.sin(2*Math.PI*220*i/SR)+0.2*Math.sin(2*Math.PI*440*i/SR)+0.1*Math.sin(2*Math.PI*660*i/SR)+(rngH()*2-1)*0.02;}
  const dec=Q.harmonicNoiseDecompose(harm,SR,220);
  console.log("DDSP decompose",JSON.stringify({ratio:dec.harmonicRatio,h1:dec.harmonics[0]}));
  check("DDSP harmonic ratio high on harmonic synth", dec.harmonicRatio>0.85, dec.harmonicRatio);
  check("DDSP H1 amplitude recovered", near(dec.harmonics[0].amp,0.4,0.04), dec.harmonics[0].amp);
  const noiseOnly=Float64Array.from({length:SR},()=>(rngH()*2-1)*0.3);
  check("DDSP harmonic ratio low on noise", Q.harmonicNoiseDecompose(noiseOnly,SR,220).harmonicRatio<0.3);
  // Riffusion inpainting -> deterministic Wiener paint-mask (weights not shipped)
  check("Wiener mask gain endpoints", near(Q.wienerMaskGain(1),1,1e-6)&&Q.wienerMaskGain(0)<1e-6&&near(Q.wienerMaskGain(0.5),0.5,1e-6));
  const tone2=sine(440,0.4,16384);
  const idMask=Q.applySpectralMask(tone2,SR,()=>1);
  check("spectral mask=1 WOLA identity (interior)", Math.max(...idMask.slice(4096,12288).map((v,i)=>Math.abs(v-tone2[4096+i])))<1e-6,
    Math.max(...idMask.slice(4096,12288).map((v,i)=>Math.abs(v-tone2[4096+i]))));
  const killMask=Q.applySpectralMask(tone2,SR,f=>f>1000?1:0);
  check("spectral mask kills 440Hz band", rmsSeg(killMask.slice(4096,12288))<rmsSeg(tone2.slice(4096,12288))*0.05);
  // BS-RoFormer band-split masking findings: per-band duck gains
  const duck=Q.bandMaskDuck(centers.map(()=>-10),centers,1000,4);
  const iNear=centers.findIndex(f=>f===800), iFar=0;
  check("band duck deepest near vocal band, far ~0", duck[iNear]<-2&&Math.abs(duck[iFar])<0.5, JSON.stringify(duck));
  check("band duck depth0 identity", Q.bandMaskDuck(centers.map(()=>-10),centers,1000,0).every(g=>g===0));
  // SNAC residual analysis findings: per-stage residual budget QC
  const rb=Q.residualBudget([{name:"eq",residualDb:-18},{name:"inert",residualDb:-90},{name:"sat",residualDb:-24}]);
  check("residual budget flags inert stage", rb[1].inert===true&&rb[0].inert===false&&rb[2].inert===false, JSON.stringify(rb));
  // JA THD vs frequency + modal decay measurement (evidence numbers)
  [100,1000,5000].forEach(f=>{
    const y=Q.createJilesAtherton({sr:SR,drive:1}).process(sine(f,0.7,SR)).slice(4800);
    console.log("JA THD dB @"+f, thdDb(y,f).toFixed(1));
    check("JA THD finite @"+f, Number.isFinite(thdDb(y,f)));
  });
  const imp2=new Float64Array(SR*2); imp2[0]=1;
  const tail=Q.createModalBank({sr:SR,f0:110,t60:0.6,wet:1}).processWet(imp2);
  const eEarly=rmsSeg(tail.slice(0,4800)), eLate=rmsSeg(tail.slice(Math.floor(SR*0.6),Math.floor(SR*0.6)+4800));
  console.log("modal decay dB at T60 window", (20*Math.log10(eLate/eEarly)).toFixed(1));
  check("modal decay substantial by T60", 20*Math.log10(eLate/eEarly)<-25);
  // repair SNR vs zero-fill on modal fixture
  const modalSrc=Q.createModalBank({sr:SR,f0:110,t60:1.2,wet:1}).processWet(imp2.slice(0,SR));
  const gapped2=Float64Array.from(modalSrc); for(let i=4800;i<9600;i++)gapped2[i]=0;
  const rep2=Q.repairGap(gapped2,4800,9600,SR,777);
  const err=a=>Math.sqrt(a.slice(4800,9600).reduce((s,v,i)=>s+(v-modalSrc[4800+i])**2,0)/4800);
  console.log("repair gap err vs zero-fill err",err(rep2),err(gapped2));
  check("repair infill present (gap RMS > zero-fill)", rmsSeg(rep2.slice(4800,9600))>0.00005);
}

/* G Tier1 priority modules */
{
  // 1 modal tension/strike
  const imp3=new Float64Array(SR); imp3[0]=1;
  const center=Q.createModalBank({sr:SR,f0:110,t60:0.6,wet:1,strike:0}).processWet(imp3);
  const edge=Q.createModalBank({sr:SR,f0:110,t60:0.6,wet:1,strike:1}).processWet(imp3);
  const goertzel=(x,f)=>{let re=0,im=0;for(let n=0;n<x.length;n++){const a=2*Math.PI*f*n/SR;re+=x[n]*Math.cos(a);im-=x[n]*Math.sin(a);}return Math.hypot(re,im);};
  check("modal centre strike suppresses (1,1) mode vs edge", goertzel(center,110*1.5933)<goertzel(edge,110*1.5933)*0.5,
    goertzel(center,175.26)+" vs "+goertzel(edge,175.26));
  const tense=Q.createModalBank({sr:SR,f0:110,t60:0.6,wet:1,tension:4});
  check("modal tension x4 doubles f0 (sqrt law)", near(tense.modes[0],220,1e-9), tense.modes[0]);
  // 2 JA head bump + oversample
  check("head bump peak near 60Hz@15ips cap3dB", Q.headBumpGainDb(60,15)>2&&Q.headBumpGainDb(60,15)<=3&&Q.headBumpGainDb(1000,15)<0.5);
  check("head bump freq scales with speed", Q.headBumpGainDb(120,30)>Q.headBumpGainDb(60,30));
  const jaOS=Q.createJilesAtherton({sr:SR,drive:1,oversample:4}).process(sine(1000,0.7,SR)).slice(4800);
  check("JA 4x OS finite + H3 present", jaOS.every(Number.isFinite)&&harmDb(jaOS,1000,3)>-45, harmDb(jaOS,1000,3));
  check("JA OS drive0 identity", Q.createJilesAtherton({sr:SR,drive:0,oversample:4}).process(sine(440,0.5,100)).every((v,i)=>v===sine(440,0.5,100)[i]));
  // 3 magnetic attraction capped + confidence gated
  check("magnetiser pulls +30c at s=0.5 to +15c", near(1200*Math.log2(Q.magnetisePartial(660*Math.pow(2,30/1200),660,0.5,0.9)/660),15,1));
  check("magnetiser pulls -30c boundary symmetric to -15c", near(1200*Math.log2(Q.magnetisePartial(660*Math.pow(2,-30/1200),660,0.5,0.9)/660),-15,1),
    1200*Math.log2(Q.magnetisePartial(660*Math.pow(2,-30/1200),660,0.5,0.9)/660));
  check("magnetiser no pull just beyond +-30c symmetric",
    Q.magnetisePartial(660*Math.pow(2,30.5/1200),660,0.5,0.9)===660*Math.pow(2,30.5/1200) &&
    Q.magnetisePartial(660*Math.pow(2,-30.5/1200),660,0.5,0.9)===660*Math.pow(2,-30.5/1200));
  check("magnetiser no pull beyond cap", Q.magnetisePartial(660*Math.pow(2,100/1200),660,0.5,0.9)===660*Math.pow(2,100/1200));
  check("magnetiser confidence gate blocks", Q.magnetisePartial(660*Math.pow(2,30/1200),660,0.5,0.3)===660*Math.pow(2,30/1200));
  check("magnetiser strength capped 0.5", near(1200*Math.log2(Q.magnetisePartial(660*Math.pow(2,30/1200),660,1,0.9)/660),15,1));
  check("formant attraction capped +2dB valleys untouched", Q.formantAttractionDb(10)===2&&Q.formantAttractionDb(-5)===0);
  // 4 parallel comp + OTT lite
  const dyn=new Float64Array(SR); for(let i=0;i<SR;i++)dyn[i]=Math.sin(2*Math.PI*200*i/SR)*(i%12000<600?0.95:0.15);
  check("parallel comp wet0 identity", Q.parallelComp(dyn,SR,{wet:0}).every((v,i)=>v===dyn[i]));
  const pc=Q.parallelComp(dyn,SR,{wet:0.5,thresholdDb:-18,ratio:4});
  const rmsA=a=>Math.sqrt(a.reduce((s,v)=>s+v*v,0)/a.length);
  check("parallel comp raises RMS (presence)", rmsA(pc)>rmsA(dyn)*1.05, rmsA(pc)/rmsA(dyn));
  check("parallel comp silence", Q.parallelComp(new Float64Array(1000),SR,{wet:0.5}).every(v=>v===0));
  check("OTT lite amount0 identity", Q.ottLite(dyn,SR,{amount:0}).every((v,i)=>v===dyn[i]));
  const ott=Q.ottLite(dyn,SR,{amount:0.6});
  check("OTT lite changes signal finite", ott.every(Number.isFinite)&&Math.abs(rmsA(ott)-rmsA(dyn))>0.001);
  check("OTT silence", Q.ottLite(new Float64Array(1000),SR,{amount:0.6}).every(v=>Math.abs(v)<1e-9));
  // 5 DET differential-envelope transient shaper
  const drum=new Float64Array(SR); for(let i=0;i<SR;i++){const t=(i%12000)/SR;drum[i]=Math.sin(2*Math.PI*120*t)*Math.exp(-t*30)*0.9;}
  check("DET amount0 identity", Q.transientShaper(drum,SR,{attackDb:0,sustainDb:0}).every((v,i)=>v===drum[i]));
  const det=Q.transientShaper(drum,SR,{attackDb:6,sustainDb:0});
  check("DET attack boost raises crest", Q.crestDb([det])>Q.crestDb([drum])+0.3, Q.crestDb([drum])+"->"+Q.crestDb([det]));
  const steady=sine(1000,0.5,SR); const detSteady=Q.transientShaper(steady,SR,{attackDb:6,sustainDb:0}).slice(4800);
  check("DET steady sine ~unity gain", near(20*Math.log10(rmsA(detSteady)/rmsA(steady.slice(4800))),0,0.5),
    20*Math.log10(rmsA(detSteady)/rmsA(steady.slice(4800))));
  // 6 clipper before limiter: drive 0 is identity ONLY below the soft knee
  // (0.8*ceiling); above the knee the ceiling still caps — not full identity.
  check("clipper drive0 identity below soft knee only", Q.clipper(0.5,0,-1)===0.5 && Q.clipper(-0.5,0,-1)===-0.5);
  check("clipper drive0 still ceiling-caps above knee", Q.clipper(0.85,0,-1)<0.85 && Q.clipper(0.85,0,-1)>0.8*Math.pow(10,-1/20) &&
    Math.abs(Q.clipper(2,0,-1))<=Math.pow(10,-1/20), Q.clipper(0.85,0,-1)+","+Q.clipper(2,0,-1));
  check("clipper caps at ceiling", Math.abs(Q.clipper(2,12,-1))<=Math.pow(10,-1/20));
  check("clipper NaN sanitised active path", Q.clipper(NaN,0,-1)===0 && Q.clipper(NaN,12,-1)===0);
  // 7 missing fundamental
  const sub=sine(55,0.6,SR);
  check("missing-fund amount0 identity", Q.missingFundamental(sub,SR,55,0).every((v,i)=>v===sub[i]));
  const mf=Q.missingFundamental(sub,SR,55,0.5);
  check("missing-fund adds H2 energy", harmDb(mf.slice(4800),55,2)>harmDb(sub.slice(4800),55,2)+10, harmDb(mf.slice(4800),55,2));
  check("missing-fund silence->silence", Q.missingFundamental(new Float64Array(4800),SR,55,0.5).every(v=>v===0));
}
/* H NaN scope: active paths sanitise; zero/bypass identity paths are
   bit-identical verbatim (including NaN) — caller sanitises upstream. */
{
  const nanIn = Float64Array.from([NaN, 0.5, Infinity, -0.25]);
  const ident = (out) => out.length === nanIn.length && [...out].every((v, i) => Object.is(v, nanIn[i]) || v === nanIn[i]);
  check("identity JA drive0 verbatim incl NaN", ident(Q.createJilesAtherton({sr:SR,drive:0}).process(nanIn)));
  check("identity modal wet0 verbatim incl NaN", ident(Q.createModalBank({sr:SR,f0:110,wet:0}).process(nanIn)));
  check("identity parallelComp wet0 verbatim incl NaN", ident(Q.parallelComp(nanIn,SR,{wet:0})));
  check("identity OTT amount0 verbatim incl NaN", ident(Q.ottLite(nanIn,SR,{amount:0})));
  check("identity DET 0 verbatim incl NaN", ident(Q.transientShaper(nanIn,SR,{attackDb:0,sustainDb:0})));
  check("identity missing-fund amount0 verbatim incl NaN", ident(Q.missingFundamental(nanIn,SR,55,0)));
  check("active JA sanitises NaN finite", Q.createJilesAtherton({sr:SR,drive:1}).process(nanIn).every(Number.isFinite));
  check("active modal sanitises NaN finite", Q.createModalBank({sr:SR,f0:110,wet:0.5}).process(nanIn).every(Number.isFinite));
}

/* I bounded learned-residual slot (differentiable-core priority rules):
   physical params exposed, residual clamped + gain-capped, confidence
   below threshold or kill-switch => residual 0, bit-identical bypass.
   CPU shed: Tier4 (residual/width/drive) first, never ceiling/metering. */
{
  const phys = sine(440, 0.4, 4800);
  const slot = Q.createBoundedResidualSlot({
    physicalParams: { f0: 110, tension: 1, t60: 0.6 },
    maxResidualGain: 0.25, residualCap: 0.1, confidenceThreshold: 0.5,
  });
  check("residual slot exposes physical params frozen",
    slot.physicalParams.f0 === 110 && slot.physicalParams.tension === 1 && Object.isFrozen(slot.physicalParams));
  const resid = sine(880, 0.5, 4800);
  check("residual confidence<threshold identity bit-exact",
    slot.apply(phys, resid, 0.49).every((v, i) => v === phys[i]));
  check("residual confidence NaN identity bit-exact",
    slot.apply(phys, resid, NaN).every((v, i) => v === phys[i]));
  const active = slot.apply(phys, resid, 0.9);
  check("residual active presence (changes signal)", active.some((v, i) => Math.abs(v - phys[i]) > 0.001));
  check("residual contribution clamped to cap",
    slot.apply(phys, new Float64Array(4800).fill(100), 1).every((v, i) => Math.abs(v - phys[i]) <= 0.1 + 1e-12));
  const hotGain = Q.createBoundedResidualSlot({ physicalParams: {}, maxResidualGain: 10, residualCap: 10, confidenceThreshold: 0.5, residualSlew: 10 }); // slew opened to isolate gain cap
  check("residual gain hard-capped <=1 even if requested 10",
    hotGain.apply(phys, resid, 1).every((v, i) => Math.abs(v - phys[i]) <= Math.abs(resid[i]) + 1e-12));
  check("residual NaN samples sanitised active path",
    slot.apply(phys, Float64Array.from({length:4800},()=>NaN), 1).every((v, i) => v === phys[i]));
  const slewOut = slot.apply(new Float64Array(4800), new Float64Array(4800).fill(100), 1);
  check("residual slew-limited step (max delta <= slew)",
    slewOut.every((v, i) => i === 0 || Math.abs(v - slewOut[i - 1]) <= 0.01 + 1e-12) && slewOut[4799] <= 0.1 + 1e-12);
  slot.setKillSwitch(true);
  check("residual kill-switch bit-identical bypass (even NaN residual, conf=1)",
    slot.apply(phys, Float64Array.from({length:4800},()=>NaN), 1).every((v, i) => v === phys[i]));
  slot.setKillSwitch(false);
  check("residual kill-switch released reactivates", slot.apply(phys, resid, 0.9).some((v, i) => v !== phys[i]));
  check("CPU shed order Tier4/residual first, ceiling+metering never shed",
    Q.CPU_SHED_ORDER[0].includes("residual") &&
    !Q.CPU_SHED_ORDER.some(s => s.includes("ceiling") || s.includes("metering")) &&
    Q.CPU_NEVER_SHED.includes("ceiling") && Q.CPU_NEVER_SHED.includes("metering"),
    JSON.stringify(Q.CPU_SHED_ORDER));
}
console.log(`\nqleebo-dsp: ${pass} passed, ${fail} failed, ${pass + fail} total`);
if (fail) { console.log("FAILURES:\n" + fails.join("\n")); process.exit(1); }
