/* QLEEBO shared web DSP — pure math, deterministic, generated-signal verified.
   Browser: window.QLEEBO_DSP. Node: module.exports. No generative AI:
   every processor here is classic deterministic DSP, labelled as such in UI.
   Provenance (200-repo catalogue 2026-12-15, findings adopted, no code copied):
   AnalogTapeModel (GPL-3.0) JA hysteresis equations reimplemented from the
   published model; Edinburgh ness (MIT) membrane PDE -> Bessel modal bank;
   Airwindows (MIT) dither-at-reduction discipline; Riffusion (MIT code,
   OpenRAIL weights NOT shipped) inpainting/interpolation -> deterministic
   repairGap/morphParams; DDSP (Apache-2.0) harmonic+noise decomposition
   informs pink-excited modal layer; BS-RoFormer (MIT) band-split masks ->
   per-band correlation/masking; matchering (GPL-3.0) bounded reference
   proposal only; FxNorm-automix (MIT) effect-normalised level decisions;
   NVIDIA diffusion restoration (NOASSERTION) findings only; SNAC (MIT)
   residual analysis. HARD rules: identity at zero where a control says 0/off; no fake meters.
   NaN/Inf scope: ACTIVE paths sanitise inputs to 0; ARRAY zero paths return
   input verbatim (bit-identical, NaN included); SCALAR zero/bypass paths
   sanitise non-finite to 0. Finite identity-at-zero holds everywhere.
   Architecture (differentiable-core priority rules, 2026-12-15): 7 layers
   L0 measurement .. L6 ceiling/delivery, 5 lanes A analysis / B physical /
   C residual / D conditioning / E metering, constitutional tiers 0-4
   lexicographic (Tier4 learned/aesthetic never trades against Tier0-3).
   Learned stages enter only as bounded residual slots (below): physical
   params exposed, residual clamped + gain-capped, confidence below
   threshold or kill-switch => residual 0, bit-identical pure DSP. CPU
   overrun sheds Tier4 first, never ceiling/metering. Queued, not landed:
   SAV (MIT pattern) nonlinear modal coupling after the linear resonators,
   causal pulsetable only (non-causal variant dropped), DMSP GPL ideas
   only (no code), no cloud dependency (Lyria RT shutdown lesson),
   Phase A-E build order stands; full incorporation next cycle. */
(function (root, factory) {
  var api = factory();
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.QLEEBO_DSP = api;
})(typeof globalThis !== "undefined" ? globalThis : this, function () {
  "use strict";
  var clamp = function (v, a, b) { return Math.min(b, Math.max(a, v)); };
  var db2lin = function (db) { return Math.pow(10, db / 20); };
  var lin2db = function (x) { return 20 * Math.log10(Math.max(Math.abs(x), 1e-12)); };
  function sanitize(x) { return (typeof x === "number" && isFinite(x)) ? x : 0; }
  function mulberry32(seed) {
    var a = seed >>> 0;
    return function () {
      a |= 0; a = a + 0x6D2B79F5 | 0;
      var t = Math.imul(a ^ a >>> 15, 1 | a);
      t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
      return ((t ^ t >>> 14) >>> 0) / 4294967296;
    };
  }
  /* ---------- FFT (radix-2, in place) ---------- */
  function fft(re, im, invert) {
    var n = re.length, i, j, len, k;
    for (i = 1, j = 0; i < n; i++) {
      var bit = n >> 1;
      for (; j & bit; bit >>= 1) j ^= bit;
      j ^= bit;
      if (i < j) { var tr = re[i]; re[i] = re[j]; re[j] = tr; var ti = im[i]; im[i] = im[j]; im[j] = ti; }
    }
    for (len = 2; len <= n; len <<= 1) {
      var ang = (invert ? 2 : -2) * Math.PI / len;
      for (i = 0; i < n; i += len) for (k = 0; k < len / 2; k++) {
        var wr = Math.cos(ang * k), wi = Math.sin(ang * k);
        var ur = re[i + k], ui = im[i + k];
        var vr = re[i + k + len / 2] * wr - im[i + k + len / 2] * wi;
        var vi = re[i + k + len / 2] * wi + im[i + k + len / 2] * wr;
        re[i + k] = ur + vr; im[i + k] = ui + vi;
        re[i + k + len / 2] = ur - vr; im[i + k + len / 2] = ui - vi;
      }
    }
    if (invert) for (i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
  }
  function nextPow2(n) { var p = 1; while (p < n) p <<= 1; return p; }

  /* ---------- saturation / ceiling (identity at zero) ---------- */
  function tanhSat(x, k) {
    x = sanitize(x); k = sanitize(k);
    if (k <= 1e-12) return x; // drive 0 = bit-identity, not "a little tanh"
    return Math.tanh(k * x) / Math.tanh(k);
  }
  function makeTanhCurve(k, n) {
    n = n || 1024;
    var curve = new Float32Array(n);
    for (var i = 0; i < n; i++) curve[i] = tanhSat(i / (n - 1) * 2 - 1, k);
    return curve;
  }
  /* Soft ceiling: identity below 0.8*ceiling, smooth asymptote at ceiling.
     enabled=false = bit-identity at any level (bypassable, honestly). */
  function ceilingClip(x, ceilingDb, enabled) {
    x = sanitize(x);
    if (enabled === false) return x;
    var c = db2lin(ceilingDb), knee = 0.8 * c, a = Math.abs(x);
    if (a <= knee) return x;
    return Math.sign(x) * (knee + (c - knee) * Math.tanh((a - knee) / (c - knee)));
  }
  function makeCeilingCurve(ceilingDb, enabled, preScale, n) {
    // WaveShaper curve input u in [-1,1] represents signal u/preScale.
    n = n || 2048; preScale = preScale || 1;
    var curve = new Float32Array(n);
    for (var i = 0; i < n; i++) curve[i] = ceilingClip((i / (n - 1) * 2 - 1) / preScale, ceilingDb, enabled);
    return curve;
  }

  /* ---------- true peak: windowed-sinc interpolation, 8 phases ---------- */
  /* Named estimator (the scope of every TP claim in UI/knowledge):
     8-phase Hann windowed-sinc, radius 192, DC-normalised kernels.
     Intervals between samples only, including first/last intervals; edge
     kernel taps use max(zero-pad, reflect) extension — conservative at
     abrupt file edges (can over-read a trimmed HF/DC edge; interior
     accuracy is the faded-sine oracle in tests). Pruning is rigorous:
     an interval/phase is skipped only when kernel L1 norm x block-max
     over its whole window cannot beat the current peak (centre-sample
     pruning would miss sign-matched kernels). Not a guarantee against
     arbitrary reconstruction filters: sinc-family estimates at abrupt
     Nyquist/DC edges grow with radius, hence the enforcement margin. */
  var TP_R = 192, TP_MARGIN_DB = 0.30;
  var TP_KERNELS = [], TP_L1 = [];
  (function () {
    for (var p = 1; p < 8; p++) {
      var w = new Float64Array(2 * TP_R), sum = 0, j, d, sv;
      for (j = 0; j < 2 * TP_R; j++) {
        d = p / 8 - (j - TP_R + 1);
        sv = Math.sin(Math.PI * d) / (Math.PI * d);
        w[j] = sv * (0.5 + 0.5 * Math.cos(Math.PI * d / TP_R));
        sum += w[j];
      }
      var l1 = 0;
      for (j = 0; j < 2 * TP_R; j++) { w[j] /= sum; l1 += Math.abs(w[j]); } // DC-exact
      TP_KERNELS.push(w); TP_L1.push(l1);
    }
  })();
  function truePeakLin(channels) {
    var peak = 0, ci, i;
    var chans = channels.map(function (x) {
      var clean = x, dirty = false;
      for (i = 0; i < x.length; i++) {
        if (!isFinite(x[i])) { dirty = true; break; }
      }
      if (dirty) clean = Float64Array.from(x, sanitize);
      for (i = 0; i < clean.length; i++) { var a = Math.abs(clean[i]); if (a > peak) peak = a; }
      return clean;
    });
    if (peak === 0) return 0;
    var TP_L1_MAX = Math.max.apply(null, TP_L1);
    chans.forEach(function (ch) {
      var n = ch.length;
      if (n < 2) return;
      var block = 128, nb = Math.ceil(n / block), blockMax = new Float64Array(nb);
      for (i = 0; i < n; i++) {
        var b = (i / block) | 0, av0 = Math.abs(ch[i]);
        if (av0 > blockMax[b]) blockMax[b] = av0;
      }
      var reflect = function (idx) {
        var per = 2 * (n - 1), m = ((idx % per) + per) % per;
        return ch[m < n ? m : per - m];
      };
      for (i = 0; i < n - 1; i++) {
        var lo = i - TP_R + 1, hi = i + TP_R;
        var b0 = Math.max(0, Math.floor(lo / block)), b1 = Math.min(nb - 1, Math.floor(hi / block));
        var winMax = 0;
        for (var bb = b0; bb <= b1; bb++) if (blockMax[bb] > winMax) winMax = blockMax[bb];
        if (TP_L1_MAX * winMax <= peak) continue; // rigorous: cannot beat peak
        var interior = lo >= 0 && hi < n;
        for (var mode = 0; mode < 2; mode++) { // 0 zero-pad, 1 reflect (edges only)
          if (mode === 1 && interior) continue;
          for (var p = 0; p < 7; p++) {
            if (TP_L1[p] * winMax <= peak) continue;
            var w = TP_KERNELS[p], v = 0, j;
            if (interior) { for (j = 0; j < 2 * TP_R; j++) v += ch[lo + j] * w[j]; }
            else if (mode === 0) {
              for (j = 0; j < 2 * TP_R; j++) { var idx = lo + j; if (idx >= 0 && idx < n) v += ch[idx] * w[j]; }
            } else {
              for (j = 0; j < 2 * TP_R; j++) { var idx2 = lo + j; v += (idx2 >= 0 && idx2 < n ? ch[idx2] : reflect(idx2)) * w[j]; }
            }
            var av = Math.abs(v); if (av > peak) peak = av;
          }
        }
      }
    });
    return peak;
  }
  function truePeakDb(channels) { return lin2db(truePeakLin(channels)); }
  /* Ceiling enforcement: measure with the named estimator above, trim to
     ceiling - 0.30 dB by that estimator, re-measure. Verified in tests
     against an independent 16-phase Blackman radius-256 estimator (same
     edge convention, different kernel) on multiple hot-noise seeds,
     square and edge bursts: independent reading <= ceiling + 0.05.
     It is a gain trim, not a limiter: no pumping, no waveshaping. A
     signal already between ceiling-0.30 and ceiling is trimmed to
     ceiling-0.30 — that loudness cost is the stated safety margin. */
  function enforceCeiling(L, R, ceilingDb) {
    for (var s0 = 0; s0 < L.length; s0++) { // active path: no NaN survives enforcement
      if (!isFinite(L[s0])) L[s0] = 0;
      if (R && !isFinite(R[s0])) R[s0] = 0;
    }
    var ceil = db2lin(ceilingDb - TP_MARGIN_DB), iterations = 0, gainDb = 0;
    var tp = truePeakLin(R ? [L, R] : [L]);
    while (tp > ceil && iterations < 6) {
      var g = ceil / tp * 0.9995;
      for (var i = 0; i < L.length; i++) { L[i] *= g; if (R) R[i] *= g; }
      gainDb += 20 * Math.log10(g); iterations++;
      tp = truePeakLin(R ? [L, R] : [L]);
    }
    return { tpDb: lin2db(tp), iterations: iterations, gainDb: gainDb };
  }

  /* ---------- TPDF dither + 24-bit WAV ---------- */
  var LSB24 = 1 / 8388608;
  function tpdfDither(rng) { return (rng() + rng() - 1) * LSB24; } // triangular, +-1 LSB
  function encodeWav24Data(L, R, sr, seed) {
    var n = L.length, bytes = 44 + n * 6, buf = new Uint8Array(bytes);
    var v = new DataView(buf.buffer);
    var wstr = function (o, s) { for (var i = 0; i < s.length; i++) v.setUint8(o + i, s.charCodeAt(i)); };
    wstr(0, "RIFF"); v.setUint32(4, bytes - 8, true); wstr(8, "WAVE"); wstr(12, "fmt ");
    v.setUint32(16, 16, true); v.setUint16(20, 1, true); v.setUint16(22, 2, true);
    v.setUint32(24, sr, true); v.setUint32(28, sr * 6, true); v.setUint16(32, 6, true); v.setUint16(34, 24, true);
    wstr(36, "data"); v.setUint32(40, n * 6, true);
    var rng = mulberry32(seed == null ? 1337 : seed), o = 44;
    for (var i = 0; i < n; i++) {
      var chans = [L[i], R ? R[i] : L[i]];
      for (var c = 0; c < 2; c++) {
        var s = clamp(sanitize(chans[c]) + tpdfDither(rng), -1, 1 - LSB24);
        var iv = Math.round(s * 8388608);
        if (iv < 0) iv += 16777216;
        buf[o++] = iv & 255; buf[o++] = (iv >> 8) & 255; buf[o++] = (iv >> 16) & 255;
      }
    }
    return buf;
  }

  /* ---------- correlation / mono / phase ---------- */
  function correlation(L, R) {
    var dot = 0, sl = 0, sr2 = 0, n = Math.min(L.length, R.length);
    for (var i = 0; i < n; i++) { var l = sanitize(L[i]), r = sanitize(R[i]); dot += l * r; sl += l * l; sr2 += r * r; }
    if (sl <= 1e-20 || sr2 <= 1e-20) return null; // silence: no number invented
    return clamp(dot / Math.sqrt(sl * sr2), -1, 1);
  }
  function monoLossDb(L, R) {
    var pm = 0, pl = 0, pr = 0, n = Math.min(L.length, R.length);
    for (var i = 0; i < n; i++) { var l = sanitize(L[i]), r = sanitize(R[i]); var m = (l + r) / 2; pm += m * m; pl += l * l; pr += r * r; }
    var ref = (pl + pr) / 2;
    if (ref <= 1e-20) return null;
    return Math.max(-120, 10 * Math.log10(Math.max(pm, 1e-20) / ref));
  }
  function invert(x) { var y = new Float64Array(x.length); for (var i = 0; i < x.length; i++) y[i] = -sanitize(x[i]); return y; }
  var BANDS = [[20, 120], [120, 500], [500, 2000], [2000, 6000], [6000, 16000]];
  function bandCorrelation(L, R, sr) {
    var N = 4096, hop = 2048;
    var acc = BANDS.map(function () { return { ll: 0, rr: 0, lr: 0 }; });
    var hann = new Float64Array(N);
    for (var i = 0; i < N; i++) hann[i] = 0.5 - 0.5 * Math.cos(2 * Math.PI * i / (N - 1));
    var n = Math.min(L.length, R.length);
    if (n < N) { // zero-pad single frame rather than inventing
      var Lp = new Float64Array(N), Rp = new Float64Array(N);
      Lp.set(L); Rp.set(R); L = Lp; R = Rp; n = N;
    }
    for (var s = 0; s + N <= n; s += hop) {
      var reL = new Float64Array(N), imL = new Float64Array(N), reR = new Float64Array(N), imR = new Float64Array(N);
      for (i = 0; i < N; i++) { reL[i] = sanitize(L[s + i]) * hann[i]; reR[i] = sanitize(R[s + i]) * hann[i]; }
      fft(reL, imL); fft(reR, imR);
      for (var k = 1; k < N / 2; k++) {
        var f = k * sr / N;
        for (var b = 0; b < BANDS.length; b++) if (f >= BANDS[b][0] && f < BANDS[b][1]) {
          acc[b].ll += reL[k] * reL[k] + imL[k] * imL[k];
          acc[b].rr += reR[k] * reR[k] + imR[k] * imR[k];
          acc[b].lr += reL[k] * reR[k] + imL[k] * imR[k]; // Re(L * conj(R))
        }
      }
    }
    return BANDS.map(function (bd, b) {
      var a = acc[b];
      if (a.ll <= 1e-18 || a.rr <= 1e-18) return { lo: bd[0], hi: bd[1], corr: null, monoLossDb: null };
      var pmono = (a.ll + a.rr + 2 * a.lr) / 4, ref = (a.ll + a.rr) / 2;
      return {
        lo: bd[0], hi: bd[1],
        corr: clamp(a.lr / Math.sqrt(a.ll * a.rr), -1, 1),
        monoLossDb: Math.max(-120, 10 * Math.log10(Math.max(pmono, 1e-20) / ref))
      };
    });
  }
  function crestDb(channels) {
    var peak = 0, ss = 0, cnt = 0;
    channels.forEach(function (x) {
      for (var i = 0; i < x.length; i++) { var v = sanitize(x[i]); peak = Math.max(peak, Math.abs(v)); ss += v * v; cnt++; }
    });
    if (peak === 0 || ss === 0) return null;
    return lin2db(peak) - 10 * Math.log10(ss / cnt);
  }
  /* 1st-order allpass cascade. |H|=1 all f; phase only. Never dry-blended. */
  function allpassRotator(x, sr, fc, stages) {
    stages = stages || 4;
    var t = Math.tan(Math.PI * fc / sr), a = (t - 1) / (t + 1);
    var y = Float64Array.from(x, sanitize);
    for (var s = 0; s < stages; s++) {
      var x1 = 0, y1 = 0, out = new Float64Array(y.length);
      for (var i = 0; i < y.length; i++) { out[i] = a * y[i] + x1 - a * y1; x1 = y[i]; y1 = out[i]; }
      y = out;
    }
    return y;
  }
  /* Measured-gain gate: engage only if crest improves >= 0.5 dB and TP does
     not rise. Rotation can regrow peaks (research §1) — auto-off otherwise. */
  function evaluateRotator(L, R, sr, fc) {
    var skip = Math.min(2400, Math.floor(L.length / 4)); // discard allpass start-up transient
    var before = crestDb([L.slice(skip), R.slice(skip)]);
    var rL = allpassRotator(L, sr, fc, 4), rR = allpassRotator(R, sr, fc, 4);
    var after = crestDb([rL.slice(skip), rR.slice(skip)]);
    var tpB = truePeakDb([L.slice(skip), R.slice(skip)]), tpA = truePeakDb([rL.slice(skip), rR.slice(skip)]);
    var delta = (before == null || after == null) ? 0 : before - after;
    return {
      crestBeforeDb: before, crestAfterDb: after, deltaDb: delta,
      tpBeforeDb: tpB, tpAfterDb: tpA,
      engage: delta >= 0.5 && tpA <= tpB + 0.01
    };
  }

  /* ---------- circular membrane modal bank ---------- */
  var MODAL_RATIOS = [1, 1.5933, 2.1355, 2.2954, 2.6531, 2.9173];
  var MODAL_WEIGHTS = [1, 0.72, 0.55, 0.5, 0.42, 0.36];
  function createModalBank(opts) {
    var sr = opts.sr, f0 = clamp((opts.f0 || 110) * Math.sqrt(opts.tension || 1), 20, 8000), t60 = clamp(opts.t60 || 0.6, 0.02, 4);
    var strike = clamp(opts.strike == null ? 0.7 : opts.strike, 0, 1); // 0=centre (m>=1 modes suppressed), 1=edge
    var wet = clamp(opts.wet == null ? 0.3 : opts.wet, 0, 1), damp = opts.damping == null ? 0.7 : opts.damping;
    var modes = MODAL_RATIOS.map(function (ratio, i) {
      var f = f0 * ratio;
      var tk = t60 * Math.pow(1 / ratio, damp);
      var R = Math.exp(-Math.log(1000) / (tk * sr));
      var theta = 2 * Math.PI * f / sr;
      var wgt = MODAL_WEIGHTS[i] * (i === 0 ? 1 : strike);
      return { f: f, R: R, cos: Math.cos(theta), c: 2 * (1 - R) * Math.sin(theta) * wgt, y1: 0, y2: 0 };
    });
    function processWet(input) {
      var out = new Float64Array(input.length);
      for (var i = 0; i < input.length; i++) {
        var x = sanitize(input[i]), sum = 0;
        for (var m = 0; m < modes.length; m++) {
          var md = modes[m];
          var y = 2 * md.R * md.cos * md.y1 - md.R * md.R * md.y2 + md.c * x;
          md.y2 = md.y1; md.y1 = y; sum += y;
        }
        out[i] = wet * sum;
      }
      return out;
    }
    return {
      modes: modes.map(function (m) { return m.f; }),
      processWet: processWet,
      process: function (input) { // parallel dry + wet; wet 0 = bit-identity
        if (wet === 0) return Float64Array.from(input);
        var w = processWet(input), out = new Float64Array(input.length);
        for (var i = 0; i < input.length; i++) out[i] = sanitize(input[i]) + w[i];
        return out;
      },
      setWet: function (v) { wet = clamp(v, 0, 1); },
      reset: function () { modes.forEach(function (m) { m.y1 = 0; m.y2 = 0; }); }
    };
  }

  /* ---------- Jiles-Atherton tape hysteresis ---------- */
  /* Normalised JA. Params (Sony TC-260 class, Tier B in research file):
     Ms=3.5e5, a=2.2e4, k=2.7e4, c=0.17, alpha=1.6e-3.
     drive 0 = bit-identity bypass. bias is a linearity PROXY (reduces loop
     width k, widens anhysteretic curve) — literal 55 kHz AC bias needs 8x
     oversampling and is not claimed at web rate. asymmetry = DC field offset
     (even harmonics come from asymmetry, not from symmetric tape). */
  function createJilesAtherton(opts) {
    var sr = opts.sr || 48000;
    var drive = opts.drive == null ? 1 : opts.drive;
    var bias = clamp(opts.bias || 0, 0, 2), asym = clamp(opts.asymmetry || 0, -1, 1);
    var Ms = 3.5e5, aPar = 2.2e4 * (1 + 0.5 * bias), kPar = 2.7e4 / (1 + 2 * bias);
    var cPar = 0.17, alpha = 1.6e-3;
    var m = 0, hPrev = 0; // normalised magnetisation, previous field (A/m)
    var dcX = 0, dcY = 0, dcR = Math.exp(-2 * Math.PI * 18 / sr);
    function langevin(x) {
      if (Math.abs(x) < 1e-4) return x / 3 - x * x * x / 45;
      return 1 / Math.tanh(x) - 1 / x;
    }
    function langevinDeriv(x) {
      if (Math.abs(x) < 1e-3) return 1 / 3 - x * x / 15;
      var s = Math.sinh(x); return 1 / (x * x) - 1 / (s * s);
    }
    function dMdH(H, mm, delta) {
      var x = (H + alpha * mm * Ms) / aPar;
      var man = langevin(x);
      var diff = man - mm;
      var deltaM = (delta * diff > 0) ? 1 : 0;
      var denom = (1 - cPar) * delta * (kPar / Ms) - alpha * diff;
      var irr = Math.abs(denom) < 1e-12 ? 0 : (1 - cPar) * deltaM * diff / denom;
      var rev = cPar * langevinDeriv(x) * (Ms / aPar);
      return (irr + rev) / (1 - rev * alpha); // implicit alpha term solved
    }
    function stepH(H) { // RK4 in H, 4 substeps
      var sub = 4, dH = (H - hPrev) / sub, delta = dH >= 0 ? 1 : -1;
      for (var s = 0; s < sub; s++) {
        var Hs = hPrev + dH * s;
        var k1 = dMdH(Hs, m, delta), k2 = dMdH(Hs + dH / 2, m + k1 * dH / 2 / Ms, delta);
        var k3 = dMdH(Hs + dH / 2, m + k2 * dH / 2 / Ms, delta), k4 = dMdH(Hs + dH, m + k3 * dH / Ms, delta);
        m += (k1 + 2 * k2 + 2 * k3 + k4) / 6 * dH / Ms;
        m = clamp(m, -1.2, 1.2);
      }
      hPrev = H;
      return m;
    }
    return {
      processH: function (Harr) { var out = new Float64Array(Harr.length); for (var i = 0; i < Harr.length; i++) out[i] = stepH(sanitize(Harr[i])); return out; },
      process: function (input) {
        if (drive === 0) return Float64Array.from(input); // bit-identity
        var os = clamp(Math.round(opts.oversample || 1), 1, 8);
        if (os > 1) { // linear-interp upsample -> JA -> box decimate (labelled approximation, not polyphase)
          var up = new Float64Array(input.length * os);
          for (var u = 0; u < input.length; u++) for (var q = 0; q < os; q++) {
            var nxt = u + 1 < input.length ? sanitize(input[u + 1]) : sanitize(input[u]);
            up[u * os + q] = sanitize(input[u]) + (nxt - sanitize(input[u])) * q / os;
          }
          var inner = createJilesAtherton({ sr: sr * os, drive: drive, bias: bias, asymmetry: asym });
          var upOut = inner.process(up), dec = new Float64Array(input.length);
          for (u = 0; u < input.length; u++) { var acc = 0; for (q = 0; q < os; q++) acc += upOut[u * os + q]; dec[u] = acc / os; }
          return dec;
        }
        var out = new Float64Array(input.length);
        var hPk = drive * 60000, hOff = asym * 15000, makeup = 1.35;
        for (var i = 0; i < input.length; i++) {
          var mm = stepH(sanitize(input[i]) * hPk + hOff);
          var y = mm * makeup;
          var hp = y - dcX + dcR * dcY; dcX = y; dcY = hp; // DC blocker: no remanence leak
          out[i] = hp;
        }
        return out;
      },
      reset: function () { m = 0; hPrev = 0; dcX = 0; dcY = 0; }
    };
  }

  /* ---------- seeded pink noise: FFT-shaped 1/f, deterministic ---------- */
  /* Deterministic noise shaping, not generative AI. Magnitude exactly
     1/sqrt(f) per bin, seeded random phase, Hermitian => real signal,
     periodic buffer loops seamlessly. RMS normalised to 0.25. */
  function pinkNoise(n, seed, sr) {
    var N = nextPow2(Math.max(n, 1024));
    var re = new Float64Array(N), im = new Float64Array(N);
    var rng = mulberry32(seed == null ? 1337 : seed);
    for (var k = 1; k < N / 2; k++) {
      var mag = 1 / Math.sqrt(k), ph = rng() * 2 * Math.PI;
      re[k] = mag * Math.cos(ph); im[k] = mag * Math.sin(ph);
      re[N - k] = re[k]; im[N - k] = -im[k];
    }
    fft(re, im, true);
    var out = new Float64Array(n), ss = 0;
    for (var i = 0; i < n; i++) { out[i] = re[i % N]; ss += out[i] * out[i]; }
    var rms = Math.sqrt(ss / n) || 1, g = 0.25 / rms;
    for (i = 0; i < n; i++) out[i] *= g;
    return out;
  }
  function bandPowersDb(x, sr) {
    var N = 16384, hop = 8192, centers = [];
    for (var i = 0; i < 20; i++) centers.push(100 * Math.pow(2, i / 3));
    var power = new Float64Array(N / 2), frames = 0;
    var hann = new Float64Array(N);
    for (i = 0; i < N; i++) hann[i] = 0.5 - 0.5 * Math.cos(2 * Math.PI * i / (N - 1));
    var src = x.length >= N ? x : (function () { var p = new Float64Array(N); p.set(x); return p; })();
    for (var s = 0; s + N <= src.length; s += hop) {
      var re = new Float64Array(N), im = new Float64Array(N);
      for (i = 0; i < N; i++) re[i] = sanitize(src[s + i]) * hann[i];
      fft(re, im); frames++;
      for (var k = 0; k < N / 2; k++) power[k] += re[k] * re[k] + im[k] * im[k];
    }
    var binHz = sr / N;
    return centers.map(function (fc, idx) {
      var lo = fc / Math.pow(2, 1 / 6), hi = fc * Math.pow(2, 1 / 6), e = 0;
      for (var k = Math.max(1, Math.floor(lo / binHz)); k < Math.min(N / 2, Math.ceil(hi / binHz)); k++) e += power[k];
      return { fc: fc, db: 10 * Math.log10(Math.max(e / Math.max(frames, 1), 1e-20)) };
    });
  }
  function smileyFromBandDev(dev, centers) {
    var lo = [], mid = [], hi = [];
    dev.forEach(function (d, i) {
      if (centers[i] < 250) lo.push(d); else if (centers[i] > 4000) hi.push(d);
      else if (centers[i] >= 500 && centers[i] <= 2000) mid.push(d);
    });
    var mean = function (a) { return a.length ? a.reduce(function (s, v) { return s + v; }, 0) / a.length : 0; };
    var value = (mean(lo) + mean(hi)) / 2 - mean(mid);
    return { smileyDb: value, smiley: value > 3 };
  }
  /* Pink compliance: corridor deviation report, never a hard gate on music.
     Reference -3.01 dB/oct PSD slope; third-octave band power is flat for
     pink. Audibility weighting: 2-5 kHz x2, extremes x0.5. */
  function pinkCompliance(x, sr) {
    var ss = 0; for (var i = 0; i < x.length; i++) ss += sanitize(x[i]) * sanitize(x[i]);
    if (ss / Math.max(x.length, 1) < 1e-12) return { score: null, reason: "silence", bands: [], slopeDbOct: null, rmsDevDb: null, smiley: false, smileyDb: 0 };
    var bp = bandPowersDb(x, sr);
    var dbs = bp.map(function (b) { return b.db; }).slice().sort(function (a, b) { return a - b; });
    var median = dbs[Math.floor(dbs.length / 2)];
    var wsum = 0, esum = 0;
    var bands = bp.map(function (b) {
      var dev = b.db - median;
      var w = (b.fc >= 2000 && b.fc <= 5000) ? 2 : (b.fc < 160 || b.fc > 6300) ? 0.5 : 1;
      wsum += w; esum += w * dev * dev;
      return { fc: b.fc, db: b.db, devDb: dev, weight: w };
    });
    var rmsDev = Math.sqrt(esum / wsum);
    // slope fit of band power vs octaves; PSD slope = band slope - 3.01
    var xs = bp.map(function (b) { return Math.log2(b.fc / 1000); });
    var mx = xs.reduce(function (s, v) { return s + v; }, 0) / xs.length;
    var my = bp.reduce(function (s, b) { return s + b.db; }, 0) / bp.length;
    var num = 0, den = 0;
    xs.forEach(function (xv, idx) { num += (xv - mx) * (bp[idx].db - my); den += (xv - mx) * (xv - mx); });
    var bandSlope = den ? num / den : 0;
    var sm = smileyFromBandDev(bands.map(function (b) { return b.devDb; }), bands.map(function (b) { return b.fc; }));
    return {
      score: 100 / (1 + Math.pow(rmsDev / 1.5, 2)),
      slopeDbOct: bandSlope - 10 * Math.log10(2),
      rmsDevDb: rmsDev, bands: bands, smiley: sm.smiley, smileyDb: sm.smileyDb
    };
  }
  /* Pink-excited membrane: seeded pink skeleton through modal resonators.
     Silence in + amount>0 = labelled skeleton only; amount 0 = silence. */
  function pinkExcitedMembrane(n, seed, sr, f0, t60, amount) {
    if (!amount) return new Float64Array(n);
    var pink = pinkNoise(n, seed, sr);
    var bank = createModalBank({ sr: sr, f0: f0, t60: t60, wet: clamp(amount, 0, 1) });
    return bank.processWet(pink);
  }

  /* ---------- Bark masking (approximation, labelled) ---------- */
  function bark(f) { return 13 * Math.atan(0.00076 * f) + 3.5 * Math.atan(Math.pow(f / 7500, 2)); }
  function spreadingDb(dz) { // Schroeder/Zwicker spreading function
    var u = dz + 0.474;
    return 15.81 + 7.5 * u - 17.5 * Math.sqrt(1 + u * u);
  }
  function maskingThresholdDb(levelsDb, centers) {
    return centers.map(function (fc, i) {
      var thr = -120;
      for (var j = 0; j < centers.length; j++) {
        var v = levelsDb[j] + spreadingDb(bark(fc) - bark(centers[j]));
        if (v > thr) thr = v;
      }
      return thr;
    });
  }
  function audibilityDelta(beforeDb, afterDb, centers) {
    var thr = maskingThresholdDb(beforeDb, centers), maxExcess = -Infinity, worst = -1;
    for (var i = 0; i < centers.length; i++) {
      var headroom = Math.max(0, thr[i] - beforeDb[i]);
      var excess = Math.abs(afterDb[i] - beforeDb[i]) - headroom - 1; // 1 dB JND allowance
      if (excess > maxExcess) { maxExcess = excess; worst = i; }
    }
    return { maxExcessDb: maxExcess, worstBandHz: centers[worst], inaudible: maxExcess <= 0, thresholdsDb: thr };
  }

  /* ---------- invariant tiers 0-3 gate Tier 4 (width/drive) ---------- */
  function evaluateTiers(m) {
    var failures = [];
    if (m.tpDb != null && m.ceilingDb != null && m.tpDb > m.ceilingDb + 0.02)
      failures.push("Tier0 true-peak " + m.tpDb.toFixed(2) + " > ceiling " + m.ceilingDb.toFixed(2));
    if (m.dcDb != null && m.dcDb > -60) failures.push("Tier0 DC " + m.dcDb.toFixed(1) + " dBFS > -60");
    if (m.corr != null && m.corr < 0) failures.push("Tier1 correlation " + m.corr.toFixed(2) + " < 0");
    if (m.monoLossDb != null && m.monoLossDb < -3.5) failures.push("Tier1 mono loss " + m.monoLossDb.toFixed(1) + " dB < -3.5");
    if (m.pinkRmsDb != null && m.pinkRmsDb > 6) failures.push("Tier2 pink corridor RMS " + m.pinkRmsDb.toFixed(1) + " dB > 6 (extreme only: pink is a corridor report, never a hard gate on music)");
    return { tier4Allowed: failures.length === 0, failures: failures };
  }

  /* ---------- deterministic parameter morph (Riffusion-inspired UX) ---------- */
  /* Interpolates parameters, never audio. 'db' keys interpolate in dB
     (log-domain gain), 'log' keys geometrically, 'lin' linearly.
     Endpoints exact. Inspiration only — no generative model. */
  function morphParams(A, B, t, spec) {
    t = clamp(t, 0, 1);
    var out = {};
    Object.keys(A).forEach(function (k) {
      if (t === 0) { out[k] = A[k]; return; }
      if (t === 1) { out[k] = B[k]; return; }
      var mode = (spec && spec[k]) || "lin";
      if (mode === "log" && A[k] > 0 && B[k] > 0) out[k] = Math.exp(Math.log(A[k]) + t * (Math.log(B[k]) - Math.log(A[k])));
      else out[k] = A[k] + t * (B[k] - A[k]); // db and lin both linear in their domain
    });
    return out;
  }

  /* ---------- noise-to-signal spectral repair infill ---------- */
  /* Seeded noise shaped to the local context magnitude spectrum, bridged
     phase-continuously (boundary-value bridge + raised-cosine edge fades).
     Generated infill, labelled as such; outside the gap bit-identical.
     It cannot restore content that is not there — it fills the hole with
     spectrally matched noise so the dropout does not click or pump. */
  function repairGap(input, start, end, sr, seed) {
    var out = Float64Array.from(input);
    start = clamp(Math.floor(start), 0, input.length);
    end = clamp(Math.floor(end), start, input.length);
    var gap = end - start;
    if (gap <= 0) return out;
    var ctxLen = 2048;
    var mag = new Float64Array(ctxLen / 2), frames = 0;
    [[start - ctxLen, start], [end, end + ctxLen]].forEach(function (seg) {
      var re = new Float64Array(ctxLen), im = new Float64Array(ctxLen);
      for (var i = 0; i < ctxLen; i++) {
        var idx = seg[0] + i;
        var v = (idx >= 0 && idx < input.length) ? sanitize(input[idx]) : 0;
        re[i] = v * (0.5 - 0.5 * Math.cos(2 * Math.PI * i / (ctxLen - 1)));
      }
      fft(re, im); frames++;
      for (var k = 0; k < ctxLen / 2; k++) mag[k] += Math.hypot(re[k], im[k]);
    });
    // context RMS
    var ss = 0, cnt = 0, i2;
    for (i2 = Math.max(0, start - 4800); i2 < start; i2++) { ss += sanitize(input[i2]) ** 2; cnt++; }
    for (i2 = end; i2 < Math.min(input.length, end + 4800); i2++) { ss += sanitize(input[i2]) ** 2; cnt++; }
    var ctxRms = cnt ? Math.sqrt(ss / cnt) : 0;
    // shaped noise
    var N = nextPow2(Math.max(gap, 1024));
    var re2 = new Float64Array(N), im2 = new Float64Array(N);
    var rng = mulberry32(seed == null ? 777 : seed);
    for (var k2 = 1; k2 < N / 2; k2++) {
      var srcBin = Math.min(ctxLen / 2 - 1, Math.round(k2 / N * ctxLen));
      var m = mag[srcBin] / Math.max(frames, 1);
      var ph = rng() * 2 * Math.PI;
      re2[k2] = m * Math.cos(ph); im2[k2] = m * Math.sin(ph);
      re2[N - k2] = re2[k2]; im2[N - k2] = -im2[k2];
    }
    fft(re2, im2, true);
    var shaped = new Float64Array(gap), gss = 0;
    var off = Math.floor((N - gap) / 2);
    for (i2 = 0; i2 < gap; i2++) { shaped[i2] = re2[off + i2]; gss += shaped[i2] * shaped[i2]; }
    var gRms = Math.sqrt(gss / gap) || 1;
    var v0 = start > 0 ? sanitize(input[start - 1]) : 0;
    var v1 = end < input.length ? sanitize(input[end]) : 0;
    var fade = Math.min(256, Math.floor(gap / 2));
    for (i2 = 0; i2 < gap; i2++) {
      var env = 1;
      if (i2 < fade) env = 0.5 - 0.5 * Math.cos(Math.PI * i2 / fade);
      if (i2 >= gap - fade) env = Math.min(env, 0.5 - 0.5 * Math.cos(Math.PI * (gap - 1 - i2) / fade));
      var bridge = v0 + (v1 - v0) * (gap <= 1 ? 0 : i2 / (gap - 1));
      out[start + i2] = bridge * (1 - env) + shaped[i2] * (ctxRms / gRms) * env;
    }
    return out;
  }

  /* ---------- Karplus-Strong waveguide tone (modal/waveguide findings) ---------- */
  function karplusStrong(freq, sr, durSec, seed, t60) {
    var n = Math.floor(sr * durSec), out = new Float64Array(n);
    var period = sr / freq, N = Math.max(2, Math.floor(period));
    var frac = clamp(period - N, 0, 1); // fractional-delay blend tunes pitch
    var rng = mulberry32(seed == null ? 42 : seed);
    for (var i = 0; i < Math.min(N + 1, n); i++) out[i] = rng() * 2 - 1;
    var g = Math.exp(-Math.log(1000) / ((t60 || 1.2) * freq)); // per-period decay
    for (i = N + 1; i < n; i++) out[i] = g * ((1 - frac) * out[i - N] + frac * out[i - N - 1]) * 0.996;
    // normalise peak to 0.7
    var peak = 0; for (i = 0; i < n; i++) peak = Math.max(peak, Math.abs(out[i]));
    if (peak > 0) for (i = 0; i < n; i++) out[i] *= 0.7 / peak;
    return out;
  }
  /* ---------- plate dispersion (character effect, not master; spring queued) ---------- */
  var PLATE_FCS = [1800, 2200, 2600, 3000, 3400, 3800, 4200, 4600]; // allpass cascade = PLATE dispersion (HF first). True spring rising chirp needs Bilbao-Parker dispersive delay: Tier2 queued, not faked here.
  function plateDisperser(x, sr) {
    var y = Float64Array.from(x, sanitize);
    PLATE_FCS.forEach(function (fc) { y = allpassRotator(y, sr, fc, 1); });
    return y;
  }
  function plateGroupDelayMs(freq, sr) {
    var w = 2 * Math.PI * freq / sr, samples = 0;
    PLATE_FCS.forEach(function (fc) {
      var t = Math.tan(Math.PI * fc / sr), a = (t - 1) / (t + 1);
      samples += (1 - a * a) / (1 + 2 * a * Math.cos(w) + a * a); // analytic 1st-order allpass group delay
    });
    return samples / sr * 1000;
  }
  /* Deprecated aliases: this cascade is plate dispersion (HF first), not a
     spring. True spring rising chirp needs Bilbao-Parker dispersive delay:
     Tier2 queued, not faked. Aliases kept so old callers do not break. */
  var springDisperser = plateDisperser, springGroupDelayMs = plateGroupDelayMs;
  /* ---------- bounded reference matching (matchering GPL: findings only) ---------- */
  function referenceMatchProposal(currentDb, refDb, centers) {
    var gainsDb = currentDb.map(function (cur, i) {
      var want = (refDb[i] - cur) * 0.5; // apply 50% of smoothed difference
      return want > 0 ? Math.min(want, 2) : Math.max(want, -3); // boosts capped tighter
    });
    return { gainsDb: gainsDb, centers: centers, bounded: true, source: "bounded proposal, verify before accept" };
  }
  function verifyProposal(predicted, bounds) {
    var reasons = [];
    if (predicted.tpDb > bounds.ceilingDb) reasons.push("predicted TP " + predicted.tpDb.toFixed(2) + " > ceiling " + bounds.ceilingDb);
    if (predicted.monoLossDb < bounds.monoLossFloorDb) reasons.push("predicted mono loss " + predicted.monoLossDb.toFixed(1) + " < floor " + bounds.monoLossFloorDb);
    return { accept: reasons.length === 0, reasons: reasons };
  }
  /* ---------- FxNorm automix (Sony, MIT: findings) ---------- */
  var FX_ALLOWANCE_DB = { none: 0, compression: 1.5, reverb: 3, delay: 2, saturation: 1 };
  function fxNormLevels(channels, targetDb) {
    return channels.map(function (ch) {
      if (ch.rmsDb <= -90) return { name: ch.name, gainDb: 0, silent: true };
      var allowance = FX_ALLOWANCE_DB[ch.effect] || 0;
      // effect-normalised: wet/effected channels sit allowance dB under target
      var gain = clamp((targetDb - allowance) - ch.rmsDb, -12, 12);
      return { name: ch.name, gainDb: gain, allowanceDb: allowance, silent: false };
    });
  }
  /* ---------- DDSP harmonic+noise decomposition (Apache: findings) ---------- */
  function harmonicNoiseDecompose(x, sr, f0) {
    var n = x.length, harmonics = [], harmPower = 0;
    var resid = Float64Array.from(x, sanitize);
    for (var h = 1; h <= 16 && f0 * h < sr / 2; h++) {
      var re = 0, im = 0, f = f0 * h;
      for (var i = 0; i < n; i++) { var a = 2 * Math.PI * f * i / sr; re += resid[i] * Math.cos(a); im -= resid[i] * Math.sin(a); }
      var amp = 2 * Math.hypot(re, im) / n, phase = Math.atan2(-im, re);
      harmonics.push({ h: h, freq: f, amp: amp, phase: phase });
      harmPower += amp * amp / 2;
      for (i = 0; i < n; i++) resid[i] -= amp * Math.cos(2 * Math.PI * f * i / sr + phase);
    }
    var total = 0, resP = 0;
    for (i = 0; i < n; i++) { total += sanitize(x[i]) * sanitize(x[i]); resP += resid[i] * resid[i]; }
    total /= n; resP /= n;
    return {
      harmonics: harmonics, residualRmsDb: 10 * Math.log10(Math.max(resP, 1e-20)),
      harmonicRatio: total > 0 ? clamp(harmPower / total, 0, 1) : 0
    };
  }
  /* ---------- Wiener paint-mask (Riffusion inpainting -> deterministic) ---------- */
  function wienerMaskGain(m) { m = clamp(m, 0, 1); return m * m / (m * m + (1 - m) * (1 - m) + 1e-12); }
  function applySpectralMask(x, sr, maskFn) {
    var N = 4096, hop = 1024, out = new Float64Array(x.length), norm = new Float64Array(x.length);
    var hann = new Float64Array(N);
    for (var i = 0; i < N; i++) hann[i] = 0.5 - 0.5 * Math.cos(2 * Math.PI * i / N); // periodic Hann, COLA at 75%
    for (var s = -N + hop; s < x.length; s += hop) {
      var re = new Float64Array(N), im = new Float64Array(N);
      for (i = 0; i < N; i++) { var idx = s + i; re[i] = (idx >= 0 && idx < x.length ? sanitize(x[idx]) : 0) * hann[i]; }
      fft(re, im);
      for (var k = 0; k < N; k++) {
        var f = (k <= N / 2 ? k : N - k) * sr / N;
        var g = wienerMaskGain(maskFn(f));
        re[k] *= g; im[k] *= g;
      }
      fft(re, im, true);
      for (i = 0; i < N; i++) { var j = s + i; if (j >= 0 && j < x.length) { out[j] += re[i] * hann[i]; norm[j] += hann[i] * hann[i]; } }
    }
    for (i = 0; i < x.length; i++) if (norm[i] > 1e-9) out[i] /= norm[i];
    return out;
  }
  /* ---------- band-split mask ducking (BS-RoFormer MIT: findings) ---------- */
  function bandMaskDuck(levelsDb, centers, vocalHz, depthDb) {
    return centers.map(function (fc, i) {
      var prox = Math.exp(-Math.pow(Math.log2(fc / vocalHz), 2) / (2 * 0.7 * 0.7));
      var presence = clamp((levelsDb[i] + 30) / 20, 0, 1);
      return -depthDb * prox * presence;
    });
  }
  /* ---------- residual budget QC (SNAC MIT: residual analysis findings) ---------- */
  function residualBudget(stages) {
    return stages.map(function (st) {
      return { name: st.name, residualDb: st.residualDb, inert: st.residualDb < -60 };
    });
  }


  /* ---------- Tier1 Phase A/B/C modules (build-order-2026-12-15) ---------- */
  function headBumpGainDb(freq, speedIps) { // playback contour bell, cap +3 dB, label EQ-class
    var fc = 60 * (speedIps || 15) / 15;
    var oct = Math.log2(freq / fc);
    return 2.5 * Math.exp(-oct * oct / (2 * 0.7 * 0.7));
  }
  function magnetisePartial(freq, targetFreq, strength, confidence) {
    var cents = 1200 * Math.log2(freq / targetFreq);
    if (!isFinite(cents) || !isFinite(confidence) || !isFinite(strength) || Math.abs(cents) > 30 + 1e-6 || confidence < 0.5) return freq; // +-30c cap inclusive, symmetric (fp epsilon); confidence gate: no pull
    var s = clamp(strength, 0, 0.5);
    return freq * Math.pow(targetFreq / freq, s);
  }
  function formantAttractionDb(envelopeDb) { return clamp(envelopeDb, 0, 2); } // peaks only, cap +2
  function envelopeFollower(x, sr, attackMs, releaseMs) {
    var env = new Float64Array(x.length), e = 0;
    var atk = Math.exp(-1 / (sr * attackMs / 1000)), rel = Math.exp(-1 / (sr * releaseMs / 1000));
    for (var i = 0; i < x.length; i++) {
      var a = Math.abs(sanitize(x[i]));
      e = a > e ? a + atk * (e - a) : a + rel * (e - a);
      env[i] = e;
    }
    return env;
  }
  function compGainDb(envDb, thresholdDb, ratio) {
    return envDb <= thresholdDb ? 0 : -(envDb - thresholdDb) * (1 - 1 / ratio);
  }
  function parallelComp(x, sr, opts) {
    opts = opts || {};
    var wet = clamp(opts.wet == null ? 0.5 : opts.wet, 0, 1);
    if (wet === 0) return Float64Array.from(x);
    var env = envelopeFollower(x, sr, 5, 120), out = new Float64Array(x.length);
    var thr = opts.thresholdDb == null ? -18 : opts.thresholdDb, ratio = opts.ratio || 4;
    for (var i = 0; i < x.length; i++) {
      var g = db2lin(compGainDb(lin2db(Math.max(env[i], 1e-9)), thr, ratio) + 12); // +12 makeup on wet path, stated
      out[i] = sanitize(x[i]) * (1 - wet) + sanitize(x[i]) * g * wet;
    }
    return out;
  }
  function ottLite(x, sr, opts) { // 3-band upward/downward lite, amount 0 identity
    opts = opts || {};
    var amount = clamp(opts.amount == null ? 0.5 : opts.amount, 0, 1);
    if (amount === 0) return Float64Array.from(x);
    var lp1 = 0, lp2 = 0;
    var a1 = 1 - Math.exp(-2 * Math.PI * 200 / sr), a2 = 1 - Math.exp(-2 * Math.PI * 2000 / sr);
    var bands = [new Float64Array(x.length), new Float64Array(x.length), new Float64Array(x.length)];
    for (var i = 0; i < x.length; i++) {
      var v = sanitize(x[i]);
      lp1 += a1 * (v - lp1); lp2 += a2 * (v - lp2);
      bands[0][i] = lp1; bands[1][i] = lp2 - lp1; bands[2][i] = v - lp2;
    }
    var out = new Float64Array(x.length);
    bands.forEach(function (band) {
      var env = envelopeFollower(band, sr, 10, 150);
      for (var j = 0; j < x.length; j++) {
        var envDb = lin2db(Math.max(env[j], 1e-9));
        var gDb = compGainDb(envDb, -20, 3) + clamp((-24 - envDb) * 0.3, 0, 6); // downward + upward lite
        out[j] += band[j] * db2lin(gDb * amount);
      }
    });
    // blend with dry by amount so amount is honest depth, silence stays silence
    for (i = 0; i < x.length; i++) out[i] = sanitize(x[i]) * (1 - amount) + out[i] * amount;
    return out;
  }
  /* DET: differential-envelope transient shaper. Fast vs slow envelope
     followers; difference (in dB) drives attack gain, slow envelope level
     drives sustain gain. Level-independent by construction (dB difference). */
  function transientShaper(x, sr, opts) {
    opts = opts || {};
    var attackDb = opts.attackDb || 0, sustainDb = opts.sustainDb || 0;
    if (attackDb === 0 && sustainDb === 0) return Float64Array.from(x);
    var fast = envelopeFollower(x, sr, 0.5, 20), slow = envelopeFollower(x, sr, 10, 120);
    var gains = new Float64Array(x.length), gSmooth = 1;
    var coef = Math.exp(-1 / (sr * 0.001));
    for (var i = 0; i < x.length; i++) {
      var diffDb = lin2db(Math.max(fast[i], 1e-9)) - lin2db(Math.max(slow[i], 1e-9)) - 0.5; // steady-state baseline
      var gDb = clamp(diffDb / 6, -1, 1) * attackDb + (diffDb < 0 ? sustainDb * clamp(-diffDb / 12, 0, 1) : 0);
      var g = db2lin(clamp(gDb, -12, 12));
      gSmooth = g + coef * (gSmooth - g);
      gains[i] = gSmooth;
    }
    var out = new Float64Array(x.length), look = Math.floor(sr * 0.002); // 2 ms gain lookahead, declared
    for (i = 0; i < x.length; i++) out[i] = sanitize(x[i]) * gains[Math.min(x.length - 1, i + look)];
    return out;
  }
  function clipper(x, driveDb, ceilingDb) { // before limiter. Drive 0 is
    // identity ONLY below the soft knee (0.8*ceiling); above the knee the
    // ceiling still caps. It is not a full-range identity at drive 0.
    x = sanitize(x);
    if (!driveDb) return ceilingClip(x, ceilingDb, true);
    return ceilingClip(x * db2lin(driveDb), ceilingDb, true);
  }
  function missingFundamental(x, sr, f0, amount) { // parallel H2/H3, envelope-following
    amount = clamp(amount || 0, 0, 1);
    if (amount === 0) return Float64Array.from(x);
    var env = envelopeFollower(x, sr, 10, 100), out = new Float64Array(x.length);
    var re = 0, im = 0;
    for (var i = 0; i < x.length; i++) { var a = 2 * Math.PI * f0 * i / sr; re += sanitize(x[i]) * Math.cos(a); im -= sanitize(x[i]) * Math.sin(a); }
    var phase = Math.atan2(-im, re);
    for (i = 0; i < x.length; i++) {
      var t = i / sr;
      out[i] = sanitize(x[i]) + amount * env[i] * (0.6 * Math.cos(2 * Math.PI * 2 * f0 * t + 2 * phase) +
        0.35 * Math.cos(2 * Math.PI * 3 * f0 * t + 3 * phase));
    }
    return out;
  }


  /* ---------- bounded learned-residual slot (Tier4, lane C) ---------- */
  /* Slot for future learned stages (SAV modal coupling, JA+GRU residual):
     physical parameters stay exposed/frozen, residual contribution is
     gain-capped (hard cap 1), per-sample clamped to residualCap and
     slew-limited (residualSlew max contribution change per sample),
     confidence below threshold (or non-finite) => residual 0, and the
     kill-switch (Tier0 control) forces bit-identical pure-DSP bypass
     regardless of residual/confidence. No learned weights ship yet;
     this is the contract they must slot into without rework. */
  var CPU_SHED_ORDER = ["tier4-residual", "tier4-conditioning", "tier4-width-drive", "tier3-reverb-density"];
  var CPU_NEVER_SHED = ["ceiling", "metering"];
  function createBoundedResidualSlot(opts) {
    opts = opts || {};
    var physicalParams = Object.freeze(Object.assign({}, opts.physicalParams || {}));
    var maxGain = clamp(isFinite(opts.maxResidualGain) ? opts.maxResidualGain : 0.25, 0, 1);
    var cap = Math.abs(isFinite(opts.residualCap) ? opts.residualCap : 0.1);
    var threshold = isFinite(opts.confidenceThreshold) ? opts.confidenceThreshold : 0.5;
    var slew = isFinite(opts.residualSlew) && opts.residualSlew > 0 ? opts.residualSlew : 0.01;
    var kill = false;
    return {
      physicalParams: physicalParams,
      maxResidualGain: maxGain, residualCap: cap, confidenceThreshold: threshold,
      setKillSwitch: function (v) { kill = !!v; },
      killSwitch: function () { return kill; },
      apply: function (physical, residual, confidence) {
        if (kill || !isFinite(confidence) || confidence < threshold)
          return Float64Array.from(physical); // residual 0: bit-identical bypass
        var out = new Float64Array(physical.length), prev = 0;
        for (var i = 0; i < physical.length; i++) {
          var r = residual && i < residual.length ? sanitize(residual[i]) : 0;
          var contrib = clamp(clamp(r * maxGain, -cap, cap), prev - slew, prev + slew);
          prev = contrib;
          out[i] = sanitize(physical[i]) + contrib;
        }
        return out;
      }
    };
  }


  return {
    clamp: clamp, db2lin: db2lin, lin2db: lin2db, sanitize: sanitize,
    mulberry32: mulberry32, fft: fft,
    tanhSat: tanhSat, makeTanhCurve: makeTanhCurve,
    ceilingClip: ceilingClip, makeCeilingCurve: makeCeilingCurve,
    truePeakLin: truePeakLin, truePeakDb: truePeakDb, enforceCeiling: enforceCeiling,
    TP_RADIUS: TP_R, TP_MARGIN_DB: TP_MARGIN_DB,
    tpdfDither: tpdfDither, encodeWav24Data: encodeWav24Data, LSB24: LSB24,
    correlation: correlation, monoLossDb: monoLossDb, invert: invert,
    bandCorrelation: bandCorrelation, crestDb: crestDb,
    allpassRotator: allpassRotator, evaluateRotator: evaluateRotator,
    MODAL_RATIOS: MODAL_RATIOS, createModalBank: createModalBank,
    createJilesAtherton: createJilesAtherton,
    pinkNoise: pinkNoise, pinkCompliance: pinkCompliance, bandPowersDb: bandPowersDb,
    smileyFromBandDev: smileyFromBandDev, pinkExcitedMembrane: pinkExcitedMembrane,
    bark: bark, maskingThresholdDb: maskingThresholdDb, audibilityDelta: audibilityDelta,
    evaluateTiers: evaluateTiers, morphParams: morphParams, repairGap: repairGap,
    karplusStrong: karplusStrong, plateDisperser: plateDisperser, plateGroupDelayMs: plateGroupDelayMs,
    springDisperser: springDisperser, springGroupDelayMs: springGroupDelayMs, // deprecated aliases
    referenceMatchProposal: referenceMatchProposal, verifyProposal: verifyProposal,
    fxNormLevels: fxNormLevels, harmonicNoiseDecompose: harmonicNoiseDecompose,
    wienerMaskGain: wienerMaskGain, applySpectralMask: applySpectralMask,
    bandMaskDuck: bandMaskDuck, residualBudget: residualBudget,
    headBumpGainDb: headBumpGainDb, magnetisePartial: magnetisePartial, formantAttractionDb: formantAttractionDb,
    parallelComp: parallelComp, ottLite: ottLite, transientShaper: transientShaper,
    clipper: clipper, missingFundamental: missingFundamental, envelopeFollower: envelopeFollower,
    createBoundedResidualSlot: createBoundedResidualSlot,
    CPU_SHED_ORDER: CPU_SHED_ORDER, CPU_NEVER_SHED: CPU_NEVER_SHED
  };
});
