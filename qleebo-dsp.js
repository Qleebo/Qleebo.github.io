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
  // clamp contract: bounds must satisfy a <= b (reversed bounds collapse to
  // b); NaN propagates as NaN, it is NOT silently clamped to a bound.
  var clamp = function (v, a, b) { return Math.min(b, Math.max(a, v)); };
  var db2lin = function (db) { return Math.pow(10, db / 20); };
  // lin2db uses |x| (negative input = magnitude dB) with a -240 dB floor at
  // |x| <= 1e-12; the floor is a sentinel, not a measurement (silence
  // reporting elsewhere returns null instead).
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
    // Radix-2 only: refuse non-power-of-two / mismatched buffers instead of
    // silently producing garbage (all internal callers pass powers of two).
    if (!n || (n & (n - 1)) !== 0 || !im || im.length !== n)
      throw new RangeError("fft: length must be a power of two, re/im equal");
    for (i = 1, j = 0; i < n; i++) {
      var bit = n >> 1;
      for (; j & bit; bit >>= 1) j ^= bit;
      j ^= bit;
      if (i < j) { var tr = re[i]; re[i] = re[j]; re[j] = tr; var ti = im[i]; im[i] = im[j]; im[j] = ti; }
    }
    for (len = 2; len <= n; len <<= 1) {
      var ang = (invert ? 2 : -2) * Math.PI / len;
      // Twiddles precomputed once per stage (identical values, bit-exact;
      // was cos+sin per butterfly, the analysis freeze's main cost).
      var twR = new Float64Array(len / 2), twI = new Float64Array(len / 2);
      for (k = 0; k < len / 2; k++) { twR[k] = Math.cos(ang * k); twI[k] = Math.sin(ang * k); }
      for (i = 0; i < n; i += len) for (k = 0; k < len / 2; k++) {
        var wr = twR[k], wi = twI[k];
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
  /* ---------- ADAA1 antialiased saturation / ceiling (Contract 3.12) ----------
     Parker, Zavalishin & Le Bivic, "Reducing the Aliasing of Nonlinear
     Waveshaping Using Continuous-Time Convolution" (DAFx-16): first-order
     antiderivative antialiasing. For memoryless f with antiderivative F,
       y[n] = (F(x[n]) - F(x[n-1])) / (x[n] - x[n-1]),
     the exact average of f over the linear-interpolated input interval.
     |dx| < 1e-4 uses the midpoint f((x[n]+x[n-1])/2) (Parker's fallback;
     error O(dx^2), avoids cancellation). Effective delay is HALF A SAMPLE
     (interval centre), declared as latencySamples = 0.5 wherever active;
     identity/bypass paths declare 0 and are bit-identical. Interval
     averaging also droops HF magnitude (sinc-like) — inherent to ADAA1,
     measured in tests/adaa-unified-proof.test.mjs, not compensated.
     tanhSat f(x)=tanh(kx)/tanh(k) is odd, so F is EVEN:
       F(x) = ln cosh(kx) / (k tanh k),  F(0)=0.
     ln cosh computed stably: |z| - ln2 + log1p(exp(-2|z|)).
     ceilingClip is odd, F even piecewise (knee=0.8c):
       |x|<=knee: x^2/2
       else: knee^2/2 + knee(|x|-knee) + (c-knee)^2 ln cosh((|x|-knee)/(c-knee))
     step()/processInto() are allocation-free (RT-safe); process() is a
     labelled non-RT convenience that allocates its output. In-place
     processInto(x,x) is safe (sequential read-then-write, state separate).
     Initial state x[-1]=0: first output averages f over [0,x[0]].
     tanhSat/ceilingClip above remain the stateless reference maths (curve
     tables for the live 4x WaveShaper, oracle comparisons); every JS
     sample-by-sample render path uses ADAA below, never 1x tanh. */
  function lnCosh(z) {
    var a = Math.abs(z);
    return a - Math.LN2 + Math.log1p(Math.exp(-2 * a));
  }
  function tanhAntiderivative(x, k) {
    x = sanitize(x); k = sanitize(k);
    if (k <= 1e-12) return x * x / 2; // f(x)=x
    return lnCosh(k * x) / (k * Math.tanh(k));
  }
  function ceilingAntiderivative(x, ceilingDb, enabled) {
    x = sanitize(x);
    if (enabled === false) return x * x / 2; // f(x)=x
    var c = db2lin(ceilingDb), knee = 0.8 * c, a = Math.abs(x);
    if (a <= knee) return x * x / 2;
    var d = c - knee;
    return knee * knee / 2 + knee * (a - knee) + d * d * lnCosh((a - knee) / d);
  }
  function createAdaaTanh(opts) {
    opts = (typeof opts === "number") ? { k: opts } : (opts || {});
    var k = sanitize(opts.k == null ? 1 : opts.k);
    var prev = 0, prevF = 0; // F(0)=0 for every k
    function step(x) {
      x = sanitize(x);
      if (Math.abs(x) < 1e-30) x = 0; // FTZ state
      if (k <= 1e-12) { prev = x; prevF = x * x / 2; return x; }
      var dx = x - prev, y;
      if (Math.abs(dx) < 1e-4) {
        y = Math.tanh(k * (x + prev) / 2) / Math.tanh(k);
        prevF = lnCosh(k * x) / (k * Math.tanh(k));
      } else {
        var F = lnCosh(k * x) / (k * Math.tanh(k));
        y = (F - prevF) / dx;
        prevF = F;
      }
      prev = x;
      return Math.abs(y) < 1e-30 ? 0 : y;
    }
    return {
      step: step,
      processInto: function (input, out) {
        var n = Math.min(input.length, out.length);
        for (var i = 0; i < n; i++) out[i] = step(input[i]);
        return out;
      },
      process: function (input) { // non-RT convenience (allocates)
        var out = new Float64Array(input.length);
        for (var i = 0; i < input.length; i++) out[i] = step(input[i]);
        return out;
      },
      setK: function (newK) { // control-rate; F(prev) recomputed for new k
        k = sanitize(newK);
        prevF = tanhAntiderivative(prev, k);
      },
      getK: function () { return k; },
      reset: function () { prev = 0; prevF = 0; },
      get latencySamples() { return k <= 1e-12 ? 0 : 0.5; }
    };
  }
  function createAdaaCeiling(opts) {
    opts = opts || {};
    var ceilingDb = isFinite(opts.ceilingDb) ? opts.ceilingDb : -1;
    var enabled = opts.enabled !== false;
    var drive = db2lin(isFinite(opts.driveDb) ? opts.driveDb : 0); // f(x)=ceilingClip(drive*x)
    var prev = 0, prevF = 0; // F(0)=0; F(x)=ceilingAntiderivative(drive*x)/drive
    function anti(x) { return ceilingAntiderivative(drive * x, ceilingDb, enabled) / drive; }
    function step(x) {
      x = sanitize(x);
      if (Math.abs(x) < 1e-30) x = 0;
      if (!enabled) { prev = x; prevF = x * x / 2; return x; }
      var dx = x - prev, y, F = anti(x);
      if (Math.abs(dx) < 1e-4) y = ceilingClip(drive * (x + prev) / 2, ceilingDb, true);
      else y = (F - prevF) / dx;
      prev = x; prevF = F;
      return Math.abs(y) < 1e-30 ? 0 : y;
    }
    return {
      step: step,
      processInto: function (input, out) {
        var n = Math.min(input.length, out.length);
        for (var i = 0; i < n; i++) out[i] = step(input[i]);
        return out;
      },
      process: function (input) { // non-RT convenience (allocates)
        var out = new Float64Array(input.length);
        for (var i = 0; i < input.length; i++) out[i] = step(input[i]);
        return out;
      },
      reset: function () { prev = 0; prevF = 0; },
      get latencySamples() { return enabled ? 0.5 : 0; }
    };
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
  /* Segment L1 norms (24 x 16 taps) for rigorous bound pruning:
     |sum w_j x_j| <= sum_seg max|x in seg| * sum|w in seg|. Exact same
     estimator value; intervals whose bound cannot beat the peak are
     skipped without computing 384 taps x 7 phases. This is the fix for
     the upload freeze: loud full tracks previously took ~1.1 s of
     main-thread time per second of audio in this scan alone. */
  var TP_SEG = TP_KERNELS.map(function (w) {
    var seg = new Float64Array(24);
    for (var j = 0; j < 2 * TP_R; j++) seg[(j / 16) | 0] += Math.abs(w[j]);
    return seg;
  });
  function* tpScan(channels) {
    var peak = 0, i;
    var chans = channels.map(function (x) {
      var clean = x, dirty = false;
      for (i = 0; i < x.length; i++) if (!isFinite(x[i])) { dirty = true; break; }
      if (dirty) clean = Float64Array.from(x, sanitize);
      for (i = 0; i < clean.length; i++) { var a = Math.abs(clean[i]); if (a > peak) peak = a; }
      return clean;
    });
    if (peak === 0) return 0;
    var TP_L1_MAX = Math.max.apply(null, TP_L1);
    var total = 0; chans.forEach(function (c) { total += Math.max(0, c.length - 1); });
    var done = 0;
    for (var ci = 0; ci < chans.length; ci++) {
      var ch = chans[ci], n = ch.length;
      if (n < 2) continue;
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
        if ((i & 8191) === 8191) { done += 8192; yield { done: done, total: total }; }
        var lo = i - TP_R + 1, hi = i + TP_R;
        var b0 = Math.max(0, Math.floor(lo / block)), b1 = Math.min(nb - 1, Math.floor(hi / block));
        var winMax = 0;
        for (var bb = b0; bb <= b1; bb++) if (blockMax[bb] > winMax) winMax = blockMax[bb];
        if (TP_L1_MAX * winMax <= peak) continue;
        var interior = lo >= 0 && hi < n;
        for (var mode = 0; mode < 2; mode++) {
          if (mode === 1 && interior) continue;
          for (var ph = 0; ph < 7; ph++) {
            if (TP_L1[ph] * winMax <= peak) continue;
            var w = TP_KERNELS[ph], v = 0, j;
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
      done = Math.min(total, done + (n - 1) % 8192 + 8192 * Math.floor((n - 1) / 8192) - 8192 * Math.floor((n - 1) / 8192));
      yield { done: Math.min(total, done), total: total };
    }
    return peak;
  }
  function truePeakLin(channels) {
    var g = tpScan(channels), r = g.next();
    while (!r.done) r = g.next();
    return r.value;
  }
  /* Chunked async twin: identical math/order (bit-exact vs truePeakLin),
     yields to the event loop whenever a slice exceeds budgetMs so the
     UI never freezes. opts: {budgetMs, onProgress(frac), isCancelled()} */
  async function truePeakLinAsync(channels, opts) {
    opts = opts || {};
    var budget = opts.budgetMs || 12, g = tpScan(channels), r = g.next();
    var t0 = Date.now();
    while (!r.done) {
      if (opts.onProgress && r.value && r.value.total) opts.onProgress(r.value.done / r.value.total);
      if (opts.isCancelled && opts.isCancelled()) return null;
      if (Date.now() - t0 >= budget) {
        await new Promise(function (res) { setTimeout(res, 0); });
        t0 = Date.now();
      }
      r = g.next();
    }
    if (opts.onProgress) opts.onProgress(1);
    return r.value;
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

  async function enforceCeilingAsync(L, R, ceilingDb, opts) {
    opts = opts || {};
    var tick = makeYielder(opts);
    for (var s0 = 0; s0 < L.length; s0++) {
      if (!isFinite(L[s0])) L[s0] = 0;
      if (R && !isFinite(R[s0])) R[s0] = 0;
      if ((s0 & 262143) === 262143 && !(await tick(0.05 * s0 / Math.max(1, L.length)))) return null;
    }
    var margin = opts.fast ? FAST_TP_MARGIN_DB : TP_MARGIN_DB;
    var ceil = db2lin(ceilingDb - margin), iterations = 0, gainDb = 0;
    var scan = opts.fast ? truePeakFastLinAsync : truePeakLinAsync;
    var tp = await scan(R ? [L, R] : [L], opts);
    if (tp === null) return null;
    while (tp > ceil && iterations < 6) {
      var g = ceil / tp * 0.9995;
      for (var i = 0; i < L.length; i++) { L[i] *= g; if (R) R[i] *= g;
        if ((i & 262143) === 262143 && !(await tick(0.9))) return null; }
      gainDb += 20 * Math.log10(g); iterations++;
      tp = await scan(R ? [L, R] : [L], opts);
      if (tp === null) return null;
    }
    return { tpDb: lin2db(tp), iterations: iterations, gainDb: gainDb, fast: !!opts.fast, marginDb: margin };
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

  /* Chunked-async yielder: every long stage slices work so no single
     main-thread task exceeds budgetMs (default 12 ms); progress +
     cancel are checked per slice. Manager hang fix 2026-12-16: yields
     previously existed only BETWEEN stages, each stage froze the page
     for seconds on a 30 s excerpt. */
  function makeYielder(opts) {
    opts = opts || {};
    var budget = opts.budgetMs || 8, last = Date.now(), frac = 0;
    return async function tick(f) {
      if (f != null && f > frac) frac = f;
      if (opts.onProgress) opts.onProgress(Math.min(1, frac));
      if (opts.isCancelled && opts.isCancelled()) return false;
      if (Date.now() - last >= budget) {
        await new Promise(function (res) { setTimeout(res, 0); });
        last = Date.now();
        if (opts.isCancelled && opts.isCancelled()) return false;
      }
      return true;
    };
  }
  async function drainGenAsync(gen, tick, f0, f1) {
    var r = gen.next();
    while (!r.done) {
      if (!(await tick(f0 + (f1 - f0) * (r.value || 0)))) return null;
      r = gen.next();
    }
    return r.value;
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
  function* bandCorrelationGen(L, R, sr) {
    var N = 4096, hop = 2048;
    var acc = BANDS.map(function () { return { ll: 0, rr: 0, lr: 0 }; });
    var hann = new Float64Array(N);
    for (var i = 0; i < N; i++) hann[i] = 0.5 - 0.5 * Math.cos(2 * Math.PI * i / (N - 1));
    var binBand = new Int8Array(N / 2).fill(-1);
    for (var k0 = 1; k0 < N / 2; k0++) { var f0 = k0 * sr / N;
      for (var b0 = 0; b0 < BANDS.length; b0++) if (f0 >= BANDS[b0][0] && f0 < BANDS[b0][1]) binBand[k0] = b0; }
    var n = Math.min(L.length, R.length);
    if (n < N) { // zero-pad single frame rather than inventing
      var Lp = new Float64Array(N), Rp = new Float64Array(N);
      Lp.set(L); Rp.set(R); L = Lp; R = Rp; n = N;
    }
    var reL = new Float64Array(N), imL = new Float64Array(N), reR = new Float64Array(N), imR = new Float64Array(N);
    var frames = Math.max(1, Math.floor((n - N) / hop) + 1), fr = 0;
    for (var s = 0; s + N <= n; s += hop) {
      imL.fill(0); imR.fill(0);
      for (i = 0; i < N; i++) { reL[i] = sanitize(L[s + i]) * hann[i]; reR[i] = sanitize(R[s + i]) * hann[i]; }
      fft(reL, imL); fft(reR, imR);
      for (var k = 1; k < N / 2; k++) {
        var b = binBand[k]; if (b < 0) continue;
        acc[b].ll += reL[k] * reL[k] + imL[k] * imL[k];
        acc[b].rr += reR[k] * reR[k] + imR[k] * imR[k];
        acc[b].lr += reL[k] * reR[k] + imL[k] * imR[k]; // Re(L * conj(R))
      }
      yield (++fr) / frames;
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
  function bandCorrelation(L, R, sr) {
    var g = bandCorrelationGen(L, R, sr), r = g.next();
    while (!r.done) r = g.next();
    return r.value;
  }
  async function bandCorrelationAsync(L, R, sr, opts) {
    return drainGenAsync(bandCorrelationGen(L, R, sr), makeYielder(opts), 0, 1);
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
    opts = opts || {};
    var sr = opts.sr || 48000, f0 = clamp((opts.f0 || 110) * Math.sqrt(opts.tension || 1), 20, 8000), t60 = clamp(opts.t60 || 0.6, 0.02, 4);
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
    // RT entry points: caller-owned output, zero allocation, bounded loops,
    // state flushed |y|<1e-30 so decaying tails cannot sit in denormals.
    // input===out aliasing is safe (dry sample read before write).
    function processWetInto(input, out, frames) {
      var n = Math.min(input.length, out.length, frames == null ? input.length : (isFinite(frames) ? Math.max(0, Math.floor(frames)) : 0));
      for (var i = 0; i < n; i++) {
        var x = sanitize(input[i]), sum = 0;
        for (var m = 0; m < modes.length; m++) {
          var md = modes[m];
          var y = 2 * md.R * md.cos * md.y1 - md.R * md.R * md.y2 + md.c * x;
          if (Math.abs(y) < 1e-30) y = 0;
          md.y2 = md.y1; md.y1 = y; sum += y;
        }
        var w = wet * sum;
        out[i] = Math.abs(w) < 1e-30 ? 0 : w;
      }
      return n;
    }
    function processInto(input, out, frames) { // parallel dry + wet; wet 0 = verbatim copy
      var n = Math.min(input.length, out.length, frames == null ? input.length : (isFinite(frames) ? Math.max(0, Math.floor(frames)) : 0));
      if (wet === 0) { for (var j = 0; j < n; j++) out[j] = input[j]; return n; }
      for (var i = 0; i < n; i++) {
        var x = sanitize(input[i]), sum = 0;
        for (var m = 0; m < modes.length; m++) {
          var md = modes[m];
          var y = 2 * md.R * md.cos * md.y1 - md.R * md.R * md.y2 + md.c * x;
          if (Math.abs(y) < 1e-30) y = 0;
          md.y2 = md.y1; md.y1 = y; sum += y;
        }
        var o = x + wet * sum;
        out[i] = Math.abs(o) < 1e-30 ? 0 : o;
      }
      return n;
    }
    function processWet(input) { // non-RT convenience (allocates)
      var out = new Float64Array(input.length);
      processWetInto(input, out);
      return out;
    }
    return {
      modes: modes.map(function (m) { return m.f; }),
      processWet: processWet,
      processWetInto: processWetInto,
      processInto: processInto,
      process: function (input) { // non-RT convenience (allocates); wet 0 = bit-identity
        var out = new Float64Array(input.length);
        processInto(input, out);
        return out;
      },
      setWet: function (v) { wet = clamp(v, 0, 1); },
      getWet: function () { return wet; },
      reset: function () { for (var i = 0; i < modes.length; i++) { modes[i].y1 = 0; modes[i].y2 = 0; } }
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
    opts = opts || {};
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
    function stepH(H) { // RK4 in H, 4 substeps (opts.fast: 1 substep, candidate proxy declared)
      var sub = opts.fast ? 1 : 4, dH = (H - hPrev) / sub, delta = dH >= 0 ? 1 : -1;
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
      processAsync: async function (input, tick) {
        if (drive === 0) return Float64Array.from(input);
        var os = clamp(Math.round(opts.oversample || 1), 1, 8), SL = 1024;
        var out = new Float64Array(input.length);
        if (os > 1) {
          var inner = createJilesAtherton({ sr: sr * os, drive: drive, bias: bias, asymmetry: asym, fast: !!opts.fast });
          for (var s0 = 0; s0 < input.length; s0 += SL) {
            var e0 = Math.min(input.length, s0 + SL), up = new Float64Array((e0 - s0) * os);
            for (var u = s0; u < e0; u++) for (var q = 0; q < os; q++) {
              var nxt = u + 1 < input.length ? sanitize(input[u + 1]) : sanitize(input[u]);
              up[(u - s0) * os + q] = sanitize(input[u]) + (nxt - sanitize(input[u])) * q / os; }
            var upOut = inner.process(up);
            for (u = s0; u < e0; u++) { var acc = 0; for (q = 0; q < os; q++) acc += upOut[(u - s0) * os + q]; out[u] = acc / os; }
            if (tick && !(await tick())) return null; }
          return out; }
        var hPk = drive * 60000, hOff = asym * 15000, makeup = 1.35;
        for (var i = 0; i < input.length; i++) {
          var mm = stepH(sanitize(input[i]) * hPk + hOff), y = mm * makeup;
          var hp = y - dcX + dcR * dcY; dcX = y; dcY = hp; out[i] = hp;
          if ((i & 8191) === 8191 && tick && !(await tick())) return null; }
        return out;
      },
      reset: function () { m = 0; hPrev = 0; dcX = 0; dcY = 0; }
    };
  }

  /* ---------- seeded pink noise: FFT-shaped 1/f, deterministic ---------- */
  /* Deterministic noise shaping, not generative AI. Magnitude exactly
     1/sqrt(f) per bin, seeded random phase, Hermitian => real signal,
     periodic buffer loops seamlessly. RMS normalised to 0.25.
     sr is accepted for API symmetry and deliberately does not alter the
     samples: the 1/f law is scale-free in bin index (bin k sits at
     k*sr/N Hz, magnitude 1/sqrt(k) is proportional to 1/sqrt(f) at any
     sr), so the same n/seed is bit-identical at every sr. Duration and
     lowest represented frequency are set by n/sr, chosen by the caller. */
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
  function* bandPowersGen(x, sr) {
    var N = 16384, hop = 8192, centers = [];
    for (var i = 0; i < 20; i++) centers.push(100 * Math.pow(2, i / 3));
    var power = new Float64Array(N / 2), frames = 0;
    var hann = new Float64Array(N);
    for (i = 0; i < N; i++) hann[i] = 0.5 - 0.5 * Math.cos(2 * Math.PI * i / (N - 1));
    var src = x.length >= N ? x : (function () { var p = new Float64Array(N); p.set(x); return p; })();
    var re = new Float64Array(N), im = new Float64Array(N);
    var totalFrames = Math.max(1, Math.floor((src.length - N) / hop) + 1);
    for (var s = 0; s + N <= src.length; s += hop) {
      im.fill(0);
      for (i = 0; i < N; i++) re[i] = sanitize(src[s + i]) * hann[i];
      fft(re, im); frames++;
      for (var k = 0; k < N / 2; k++) power[k] += re[k] * re[k] + im[k] * im[k];
      yield frames / totalFrames;
    }
    var binHz = sr / N;
    return centers.map(function (fc, idx) {
      var lo = fc / Math.pow(2, 1 / 6), hi = fc * Math.pow(2, 1 / 6), e = 0;
      for (var k = Math.max(1, Math.floor(lo / binHz)); k < Math.min(N / 2, Math.ceil(hi / binHz)); k++) e += power[k];
      var meanE = e / Math.max(frames, 1);
      // db floor is -200 dB (meanE <= 1e-20): a sentinel, flagged via
      // floored=true so silence is never read as a measured -200 dB band.
      return { fc: fc, db: 10 * Math.log10(Math.max(meanE, 1e-20)), floored: meanE <= 1e-20 };
    });
  }
  function bandPowersDb(x, sr) {
    var g = bandPowersGen(x, sr), r = g.next();
    while (!r.done) r = g.next();
    return r.value;
  }
  async function bandPowersDbAsync(x, sr, opts) {
    return drainGenAsync(bandPowersGen(x, sr), makeYielder(opts), 0, 1);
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
    return pinkFromBp(bandPowersDb(x, sr));
  }
  async function pinkComplianceAsync(x, sr, opts) {
    var tick = makeYielder(opts), ss = 0;
    for (var i = 0; i < x.length; i++) { ss += sanitize(x[i]) * sanitize(x[i]);
      if ((i & 131071) === 131071 && !(await tick(0.05 * i / Math.max(1, x.length)))) return null; }
    if (ss / Math.max(x.length, 1) < 1e-12) return { score: null, reason: "silence", bands: [], slopeDbOct: null, rmsDevDb: null, smiley: false, smileyDb: 0 };
    var bp = await bandPowersDbAsync(x, sr, opts);
    if (!bp) return null;
    return pinkFromBp(bp);
  }
  function pinkFromBp(bp) {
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

  /* ---------- Bark masking: Traunmueller z=26.81f/(1960+f)-0.53
     (Contract v1 3.17; spreading Schroeder, labelled approximation) --- */
  function bark(f) { return f > 0 && isFinite(f) ? 26.81 * f / (1960 + f) - 0.53 : (f === Infinity ? 26.28 : -0.53); }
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
    // Fail-closed: every field is required evidence. A missing/non-finite
    // measurement refuses Tier4 (absent evidence is not passing evidence);
    // e.g. silence (corr/monoLoss/pinkRms null upstream) blocks width/drive.
    m = m || {};
    var failures = [], fin = function (v) { return typeof v === "number" && isFinite(v); };
    ["tpDb", "ceilingDb", "dcDb", "corr", "monoLossDb", "pinkRmsDb"].forEach(function (k) {
      if (!fin(m[k])) failures.push("missing/non-finite measurement: " + k + " (fail-closed)");
    });
    if (fin(m.tpDb) && fin(m.ceilingDb) && m.tpDb > m.ceilingDb + 0.02)
      failures.push("Tier0 true-peak " + m.tpDb.toFixed(2) + " > ceiling " + m.ceilingDb.toFixed(2));
    if (fin(m.dcDb) && m.dcDb > -60) failures.push("Tier0 DC " + m.dcDb.toFixed(1) + " dBFS > -60");
    if (fin(m.corr) && m.corr < 0) failures.push("Tier1 correlation " + m.corr.toFixed(2) + " < 0");
    if (fin(m.monoLossDb) && m.monoLossDb < -3.5) failures.push("Tier1 mono loss " + m.monoLossDb.toFixed(1) + " dB < -3.5");
    if (fin(m.pinkRmsDb) && m.pinkRmsDb > 6) failures.push("Tier2 pink corridor RMS " + m.pinkRmsDb.toFixed(1) + " dB > 6 (extreme only: pink is a corridor report, never a hard gate on music)");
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
     spectrally matched noise so the dropout does not click or pump.
     sr scales the analysis geometry to fixed time constants (context
     2048 samples, RMS window 4800, edge fade 256, all at 48 kHz), so
     the same repair means the same durations at any rate; missing/
     non-finite sr defaults to 48000. At exactly 48 kHz the geometry is
     unchanged from the original sample-count version. */
  function repairGap(input, start, end, sr, seed) {
    var out = Float64Array.from(input);
    start = clamp(Math.floor(start), 0, input.length);
    end = clamp(Math.floor(end), start, input.length);
    var gap = end - start;
    if (gap <= 0) return out;
    var srScale = (typeof sr === "number" && isFinite(sr) && sr > 0) ? sr / 48000 : 1;
    var ctxLen = nextPow2(Math.max(64, Math.round(2048 * srScale)));
    var rmsWin = Math.max(1, Math.round(4800 * srScale));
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
    for (i2 = Math.max(0, start - rmsWin); i2 < start; i2++) { ss += sanitize(input[i2]) ** 2; cnt++; }
    for (i2 = end; i2 < Math.min(input.length, end + rmsWin); i2++) { ss += sanitize(input[i2]) ** 2; cnt++; }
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
    var fade = Math.min(Math.max(1, Math.round(256 * srScale)), Math.floor(gap / 2));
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
  /* Deprecated aliases, legacy names only: springDisperser/
     springGroupDelayMs ARE plateDisperser/plateGroupDelayMs (identical
     function objects, plate dispersion HF-first) — NOT a spring. True
     spring rising chirp needs Bilbao-Parker dispersive delay: Tier2
     queued, not faked. Aliases kept so old callers do not break; new
     code must call the plate* names. */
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
    // Fail-closed: missing/non-finite prediction or bound refuses; an
    // empty proposal is not an accepted proposal.
    predicted = predicted || {}; bounds = bounds || {};
    var reasons = [], fin = function (v) { return typeof v === "number" && isFinite(v); };
    if (!fin(predicted.tpDb)) reasons.push("missing/non-finite predicted tpDb (fail-closed)");
    if (!fin(predicted.monoLossDb)) reasons.push("missing/non-finite predicted monoLossDb (fail-closed)");
    if (!fin(bounds.ceilingDb)) reasons.push("missing/non-finite bound ceilingDb (fail-closed)");
    if (!fin(bounds.monoLossFloorDb)) reasons.push("missing/non-finite bound monoLossFloorDb (fail-closed)");
    if (fin(predicted.tpDb) && fin(bounds.ceilingDb) && predicted.tpDb > bounds.ceilingDb) reasons.push("predicted TP " + predicted.tpDb.toFixed(2) + " > ceiling " + bounds.ceilingDb);
    if (fin(predicted.monoLossDb) && fin(bounds.monoLossFloorDb) && predicted.monoLossDb < bounds.monoLossFloorDb) reasons.push("predicted mono loss " + predicted.monoLossDb.toFixed(1) + " < floor " + bounds.monoLossFloorDb);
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
  function headBumpGainDb(freq, speedIps) { // playback contour bell, max +2.5 dB at fc=60Hz@15ips (scales with speed), label EQ-class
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
  /* Sliced async twins of parallelComp/ottLite/transientShaper: envelope
     and filter state carried across slices, bit-identical to sync. */
  async function envelopeFollowerAsync(x, sr, attackMs, releaseMs, tick) {
    var env = new Float64Array(x.length), e = 0;
    var atk = Math.exp(-1 / (sr * attackMs / 1000)), rel = Math.exp(-1 / (sr * releaseMs / 1000));
    for (var i = 0; i < x.length; i++) { var a = Math.abs(sanitize(x[i]));
      e = a > e ? a + atk * (e - a) : a + rel * (e - a); env[i] = e;
      if ((i & 16383) === 16383 && tick && !(await tick())) return null; }
    return env;
  }
  async function parallelCompAsync(x, sr, opts, tick) {
    opts = opts || {}; var wet = clamp(opts.wet == null ? 0.5 : opts.wet, 0, 1);
    if (wet === 0) return Float64Array.from(x);
    var env = await envelopeFollowerAsync(x, sr, 5, 120, tick); if (!env) return null;
    var out = new Float64Array(x.length);
    var thr = opts.thresholdDb == null ? -18 : opts.thresholdDb, ratio = opts.ratio || 4;
    for (var i = 0; i < x.length; i++) {
      var g = db2lin(compGainDb(lin2db(Math.max(env[i], 1e-9)), thr, ratio) + 12);
      out[i] = sanitize(x[i]) * (1 - wet) + sanitize(x[i]) * g * wet;
      if ((i & 16383) === 16383 && tick && !(await tick())) return null; }
    return out;
  }
  async function ottLiteAsync(x, sr, opts, tick) {
    opts = opts || {}; var amount = clamp(opts.amount == null ? 0.5 : opts.amount, 0, 1);
    if (amount === 0) return Float64Array.from(x);
    var lp1 = 0, lp2 = 0;
    var a1 = 1 - Math.exp(-2 * Math.PI * 200 / sr), a2 = 1 - Math.exp(-2 * Math.PI * 2000 / sr);
    var bands = [new Float64Array(x.length), new Float64Array(x.length), new Float64Array(x.length)];
    for (var i = 0; i < x.length; i++) { var v = sanitize(x[i]);
      lp1 += a1 * (v - lp1); lp2 += a2 * (v - lp2);
      bands[0][i] = lp1; bands[1][i] = lp2 - lp1; bands[2][i] = v - lp2;
      if ((i & 16383) === 16383 && tick && !(await tick())) return null; }
    var out = new Float64Array(x.length);
    for (var bi = 0; bi < 3; bi++) { var band = bands[bi];
      var env = await envelopeFollowerAsync(band, sr, 10, 150, tick); if (!env) return null;
      for (var j = 0; j < x.length; j++) {
        var envDb = lin2db(Math.max(env[j], 1e-9));
        var gDb = compGainDb(envDb, -20, 3) + clamp((-24 - envDb) * 0.3, 0, 6);
        out[j] += band[j] * db2lin(gDb * amount);
        if ((j & 16383) === 16383 && tick && !(await tick())) return null; } }
    for (i = 0; i < x.length; i++) out[i] = sanitize(x[i]) * (1 - amount) + out[i] * amount;
    return out;
  }
  async function transientShaperAsync(x, sr, opts, tick) {
    opts = opts || {}; var attackDb = opts.attackDb || 0, sustainDb = opts.sustainDb || 0;
    if (attackDb === 0 && sustainDb === 0) return Float64Array.from(x);
    var fast = await envelopeFollowerAsync(x, sr, 0.5, 20, tick); if (!fast) return null;
    var slow = await envelopeFollowerAsync(x, sr, 10, 120, tick); if (!slow) return null;
    var gains = new Float64Array(x.length), gSmooth = 1;
    var coef = Math.exp(-1 / (sr * 0.001));
    for (var i = 0; i < x.length; i++) {
      var diffDb = lin2db(Math.max(fast[i], 1e-9)) - lin2db(Math.max(slow[i], 1e-9)) - 0.5;
      var gDb = clamp(diffDb / 6, -1, 1) * attackDb + (diffDb < 0 ? sustainDb * clamp(-diffDb / 12, 0, 1) : 0);
      var g = db2lin(clamp(gDb, -12, 12));
      gSmooth = g + coef * (gSmooth - g); gains[i] = gSmooth;
      if ((i & 16383) === 16383 && tick && !(await tick())) return null; }
    var out = new Float64Array(x.length), look = Math.floor(sr * 0.002);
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
  /* Instrument-shell pure plans (clean-room UI logic, no DSP): mode
     visibility, QA certification gate, AI parameter diff, chain nodes.
     FAIL or not-run blocks any certified claim; all-pass is eligibility
     only, never a certified-meter claim. */
  function shellModePlan(mode) {
    var m = (mode === "simple" || mode === "lab") ? mode : "studio";
    return { mode: m, source: true, perfect: true, auto: true, export: true,
      analysis: m !== "simple", daw: m !== "simple", lab: m === "lab" };
  }
  function qaCertificationGate(summary) {
    var ok = !!summary && Number.isInteger(summary.passed) && Number.isInteger(summary.total) &&
      summary.total > 0 && summary.passed === summary.total;
    return { certified: ok, label: ok
      ? "QA all-pass eligible (not a certified meter)"
      : "QA not all-pass — certified claim blocked" };
  }
  function aiDiffPlan(before, after) {
    var out = []; if (!before || !after) return out;
    Object.keys(before).sort().forEach(function (k) {
      var a = before[k], b = after[k];
      if (typeof a === "number" && typeof b === "number" && isFinite(a) && isFinite(b) && a !== b)
        var delta = b - a; if (isFinite(delta)) out.push({ key: k, before: a, after: b, delta: delta });
    }); return out;
  }
  function chainNodePlan() {
    return [
      { id: "source", label: "Source", bypassKind: "monitor", keys: [] },
      { id: "trim", label: "Trim", bypassKind: "exact", keys: ["trim"], neutral: { trim: 0 } },
      { id: "mono", label: "Mono/width", bypassKind: "approx", keys: ["monoHz", "width"], neutral: { monoHz: 20, width: 100 } },
      { id: "eq", label: "EQ/de-harsh", bypassKind: "exact", keys: ["mud", "presence", "deharsh", "air"], neutral: { mud: 0, presence: 0, deharsh: 0, air: 0 } },
      { id: "skeleton", label: "24-band skeleton", bypassKind: "exact", keys: ["dynEq"], neutral: { dynEq: 0 } },
      { id: "glue", label: "Glue comp (threshold only)", bypassKind: "approx", keys: ["compThr"], neutral: { compThr: 0 }, grSource: "liveRead" },
      { id: "sat", label: "Saturation (4x OS curve)", bypassKind: "approx", keys: ["sat"], neutral: { sat: 0 } },
      { id: "limiter", label: "Limiter", bypassKind: "approx", keys: ["ceiling"], neutral: { ceiling: -0.1 } },
      { id: "export", label: "Export", bypassKind: "none", keys: [] }
    ];
  }

  /* ---------- zero-click splices + Stage-0 headroom + evidence ----------
     Clean-room, keep-building-0810. Raised-cosine (Hann) splice shape:
     w(u)=0.5-0.5*cos(pi*u), zero slope at both ends, so bypass/A-B/
     preset gain splices have no step and no slope discontinuity.
     Live path schedules this curve over 20 ms via setValueCurveAtTime
     (dense points; Web Audio linearly interpolates between them).
     Gain slew: exponential approach with tau floored at 11 ms.
     Stage-0 headroom: down-only trim to -6 dB peak-estimate basis;
     quiet material untouched (raising it only raises the noise floor),
     loudness makeup later, ceiling last. Evidence moves below are
     labelled estimates/proxies from existing web analysis only -- no
     vocal detector, no stem separation, no lab claim. */
  function raisedCosineCurve(from, to, points) {
    var a = isFinite(from) ? from : 0, b = isFinite(to) ? to : 0;
    var n = Math.max(2, Math.min(4097, Math.floor(isFinite(points) ? points : 97)));
    var out = new Float32Array(n);
    for (var i = 0; i < n; i++) {
      var u = i / (n - 1), w = 0.5 - 0.5 * Math.cos(Math.PI * u);
      out[i] = a + (b - a) * w;
    }
    out[0] = a; out[n - 1] = b; // endpoints exact
    return out;
  }
  function crossfadeBuffers(oldBuf, newBuf, sr, ms) {
    var n = newBuf ? newBuf.length : 0, out = new Float64Array(n);
    var win = Math.max(0, Math.min(n,
      Math.round((isFinite(ms) && ms > 0 ? ms : 20) / 1000 * (sr > 0 ? sr : 48000))));
    for (var i = 0; i < n; i++) {
      var nv = sanitize(newBuf[i]);
      if (i < win && oldBuf && i < oldBuf.length) {
        var u = win > 1 ? i / (win - 1) : 1;
        var w = 0.5 - 0.5 * Math.cos(Math.PI * u);
        out[i] = sanitize(oldBuf[i]) * (1 - w) + nv * w;
      } else out[i] = nv; // outside window: bit-exact new (leak bound)
    }
    return out;
  }
  function gainSlewTauSec(requested) {
    return isFinite(requested) && requested > 0.011 ? requested : 0.011;
  }
  function applyGainSlewDb(x, sr, fromDb, toDb, tauSec) {
    var n = x ? x.length : 0, out = new Float64Array(n);
    var tau = gainSlewTauSec(tauSec), rate = sr > 0 ? sr : 48000;
    var coef = 1 - Math.exp(-1 / (tau * rate));
    var g = db2lin(isFinite(fromDb) ? fromDb : 0);
    var target = db2lin(isFinite(toDb) ? toDb : 0);
    for (var i = 0; i < n; i++) {
      g += coef * (target - g); // per-sample step <= coef*|target-g|
      out[i] = sanitize(x[i]) * g;
    }
    return out;
  }
  var HEADROOM_TARGET_DB = -6;
  function headroomStage0(peakDb) {
    if (typeof peakDb !== "number" || !isFinite(peakDb))
      return { deltaDb: 0, targetDb: HEADROOM_TARGET_DB, peakDb: null,
        reason: "no measurable peak: Stage-0 headroom identity, nothing invented" };
    var delta = Math.min(0, HEADROOM_TARGET_DB - peakDb); // down-only
    return { deltaDb: delta, targetDb: HEADROOM_TARGET_DB, peakDb: peakDb,
      reason: delta < 0
        ? "Stage-0 headroom down-only trim " + delta.toFixed(2) +
          " dB to -6 dB peak-estimate operating point (makeup later, ceiling last)"
        : "Stage-0 headroom: peak estimate " + peakDb.toFixed(2) +
          " dB already at/below -6 dB, down-only identity (quiet untouched)" };
  }
  function headroomMove(hr, basis, seed) {
    return { stage: "headroom-stage0", delta: hr.deltaDb,
      reason: hr.reason + "; basis: " + basis,
      evidence: { value: hr.peakDb, bound: HEADROOM_TARGET_DB,
        margin: hr.peakDb === null ? null : HEADROOM_TARGET_DB - (hr.peakDb + hr.deltaDb),
        firstFailure: null, seed: seed == null ? 1337 : seed, spectrum: [],
        metamorphic: "down-only: quiet/at-target identity probe",
        coverage: "full-signal", sensitivity: "not measured",
        taxonomy: "headroom-stage0" } };
  }
  /* Timbre/vocal/M-S/sidechain evidence from existing analysis fields.
     Every value is an estimate/proxy and labelled so in the reason:
     timbre = pink score/slope + band-deviation RMS; vocal = HF
     sibilance-ratio proxy (no vocal detector in web analysis);
     M-S = side/mid + mono loss + sub correlation; sidechain =
     transient-density/crest duck-need proxy (actual duck evidence is
     logged by the orchestrate sidechain stage itself). Silence or
     missing analysis => no moves, nothing invented. */
  function evidenceMoves(before, after) {
    if (!before || typeof before.lufs !== "number" || !isFinite(before.lufs)) return [];
    var a = after && typeof after.lufs === "number" && isFinite(after.lufs) ? after : before;
    function bandDevRms(an) {
      if (!an.bands || !an.bands.length) return null;
      var s = 0, c = 0;
      an.bands.forEach(function (b) { if (isFinite(b.devDb)) { s += b.devDb * b.devDb; c++; } });
      return c ? Math.sqrt(s / c) : null;
    }
    function num(v) { return typeof v === "number" && isFinite(v) ? v : null; }
    function fmt(v, d) { return v === null ? "n/a" : v.toFixed(d == null ? 2 : d); }
    var devB = bandDevRms(before), devA = bandDevRms(a);
    var sib = num(before.sibilanceRatio), sibA = num(a.sibilanceRatio);
    var sm = num(before.sideMidRatio), smA = num(a.sideMidRatio);
    var td = num(before.transientDensity), crest = num(before.crestDb);
    function ev(value, bound, margin, taxonomy) {
      return { value: value, bound: bound, margin: margin, firstFailure: null,
        seed: 1337, spectrum: [], metamorphic: "before/after analysis delta",
        coverage: "full-signal", sensitivity: "not measured", taxonomy: taxonomy };
    }
    return [
      { stage: "timbre-estimate",
        delta: (devB !== null && devA !== null) ? devA - devB : 0,
        reason: "timbre estimate (proxy: pink score/slope + band-deviation RMS, " +
          "not a timbre model): pink " + fmt(num(before.pinkScore), 0) + " -> " +
          fmt(num(a.pinkScore), 0) + ", slope " + fmt(num(before.pinkSlope)) + " -> " +
          fmt(num(a.pinkSlope)) + " dB/oct, band-dev RMS " + fmt(devB) + " -> " + fmt(devA) + " dB",
        evidence: ev(devA, 3, devA === null ? null : 3 - devA, "timbre-estimate") },
      { stage: "vocal-estimate",
        delta: (sib !== null && sibA !== null) ? sibA - sib : 0,
        reason: "vocal/sibilance estimate (proxy: >=4 kHz energy ratio, no vocal " +
          "detector in web analysis): ratio " + fmt(sib, 3) + " -> " + fmt(sibA, 3) +
          (sib !== null && sib > 0.15 ? " (>0.15: de-ess need indicated)" : " (<=0.15: no de-ess need indicated)"),
        evidence: ev(sibA, 0.15, sibA === null ? null : 0.15 - sibA, "vocal-estimate") },
      { stage: "ms-image",
        delta: (sm !== null && smA !== null) ? smA - sm : 0,
        reason: "M-S image estimate (proxy: side/mid RMS + mono loss + sub correlation): " +
          "side/mid " + fmt(sm, 3) + " -> " + fmt(smA, 3) + ", mono loss " +
          fmt(num(before.monoLossDb)) + " -> " + fmt(num(a.monoLossDb)) +
          " dB, sub corr " + fmt(num(before.subCorrelation), 3),
        evidence: ev(num(a.monoLossDb), -3,
          num(a.monoLossDb) === null ? null : num(a.monoLossDb) + 3, "ms-image") },
      { stage: "sidechain-estimate",
        delta: td === null ? 0 : td,
        reason: "sidechain-need estimate (proxy: transient density + crest, " +
          "actual duck measured only in orchestrate sidechain stage): " +
          fmt(td, 1) + " transients/s, crest " + fmt(crest, 1) + " dB" +
          (td !== null && td > 4 ? " (dense transients: BPM duck candidate)" :
            " (sparse transients: duck need low)"),
        evidence: ev(td, 4, td === null ? null : 4 - td, "sidechain-estimate") }
    ];
  }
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


  /* ---------- fully dynamic automatic mixing + mastering engine ----------
     "Perfect" = invariant-verified optimum under declared targets, not a
     taste guarantee. Lexicographic tiers: Tier0 ceiling/alias/passivity,
     Tier1 phase/mono/masking, Tier2 musical, Tier3 spatial, Tier4
     aesthetic; lower-tier failure blocks/rejects higher-tier moves.
     Seeded optimiser evaluates candidates on the FULL signal (never an
     excerpt) and baseline is always a candidate => never-worse by the
     declared objective. Every move logged with measured delta + reason.
     Strength 0 / bypass = bit-identical. Silence => no invented numbers. */
  var AUTO_TARGETS = {
    streaming: { lufs: -14, ceilingDb: -1, label: "Streaming -14 LUFS / -1 dBTP (reference, not a law)" },
    podcast:   { lufs: -16, ceilingDb: -1, label: "Podcast -16 LUFS / -1 dBTP" },
    club:      { lufs: -9,  ceilingDb: -0.5, label: "Club -9 LUFS / -0.5 dBTP (loud, crest traded, declared)" },
    broadcast: { lufs: -23, ceilingDb: -1, label: "Broadcast -23 LUFS / -1 dBTP (EBU R128)" }
  };
  function biquadCoeffs(type, sr, fc, Qv, gainDb) {
    fc = clamp(fc, 10, sr * 0.45); Qv = Math.max(Qv || 0.7071, 0.1);
    var w = 2 * Math.PI * fc / sr, cw = Math.cos(w), sw = Math.sin(w), al = sw / (2 * Qv);
    var A = Math.pow(10, (gainDb || 0) / 40), b0, b1, b2, a0, a1, a2;
    if (type === "hp") { b0 = (1 + cw) / 2; b1 = -(1 + cw); b2 = (1 + cw) / 2; a0 = 1 + al; a1 = -2 * cw; a2 = 1 - al; }
    else if (type === "lp") { b0 = (1 - cw) / 2; b1 = 1 - cw; b2 = (1 - cw) / 2; a0 = 1 + al; a1 = -2 * cw; a2 = 1 - al; }
    else if (type === "shelf") { var sq = 2 * Math.sqrt(A) * al;
      b0 = A * ((A + 1) + (A - 1) * cw + sq); b1 = -2 * A * ((A - 1) + (A + 1) * cw); b2 = A * ((A + 1) + (A - 1) * cw - sq);
      a0 = (A + 1) - (A - 1) * cw + sq; a1 = 2 * ((A - 1) - (A + 1) * cw); a2 = (A + 1) - (A - 1) * cw - sq; }
    else { b0 = 1 + al * A; b1 = -2 * cw; b2 = 1 - al * A; a0 = 1 + al / A; a1 = -2 * cw; a2 = 1 - al / A; }
    return [b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0];
  }
  function biquadRun(x, c) {
    var y = new Float64Array(x.length), x1 = 0, x2 = 0, y1 = 0, y2 = 0;
    for (var i = 0; i < x.length; i++) { var v = sanitize(x[i]);
      var o = c[0] * v + c[1] * x1 + c[2] * x2 - c[3] * y1 - c[4] * y2;
      x2 = x1; x1 = v; y2 = y1; y1 = o; y[i] = o; }
    return y;
  }
  async function biquadRunAsync(x, c, tick) {
    var y = new Float64Array(x.length), x1 = 0, x2 = 0, y1 = 0, y2 = 0;
    for (var i = 0; i < x.length; i++) { var v = sanitize(x[i]);
      var o = c[0] * v + c[1] * x1 + c[2] * x2 - c[3] * y1 - c[4] * y2;
      x2 = x1; x1 = v; y2 = y1; y1 = o; y[i] = o;
      if ((i & 16383) === 16383 && tick && !(await tick())) return null; }
    return y;
  }
  /* BS.1770 K-weighting exact (Contract 3.13): 48 kHz coefficients
     verbatim; other rates derived via analog prototype recovered by
     inverse bilinear at 48 kHz, forward bilinear at sr. Returns
     {pre:[b0,b1,b2,a1,a2], rlb:[...]}. */
  function bs1770Coeffs(sr) {
    var pre48 = [1.53512485958697, -2.69169618940638, 1.19839281085285, -1.69065929318241, 0.73248077421585];
    var rlb48 = [1, -2, 1, -1.99004745483398, 0.99007225036621];
    if (!(sr > 0) || !isFinite(sr)) sr = 48000;
    if (sr === 48000) return { pre: pre48, rlb: rlb48 };
    function derive(c) {
      var k48 = 96000, k = 2 * sr;
      var A = (c[0] - c[1] + c[2]) / (k48 * k48), B = (2 * c[0] - 2 * c[2]) / k48, C = c[0] + c[1] + c[2];
      var D = (1 - c[3] + c[4]) / (k48 * k48), E = (2 - 2 * c[4]) / k48, F = 1 + c[3] + c[4];
      var b0 = A * k * k + B * k + C, b1 = -2 * A * k * k + 2 * C, b2 = A * k * k - B * k + C;
      var a0 = D * k * k + E * k + F, a1 = -2 * D * k * k + 2 * F, a2 = D * k * k - E * k + F;
      return [b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0];
    }
    return { pre: derive(pre48), rlb: derive(rlb48) };
  }
  function kWeighted(x, sr) { var kw = bs1770Coeffs(sr);
    return biquadRun(biquadRun(x, kw.pre), kw.rlb);
  }
  function lufsIntegrated(L, R, sr) {
    var kL = kWeighted(L, sr), kR = R ? kWeighted(R, sr) : null;
    var block = Math.max(1, Math.floor(sr * 0.4)), hop = Math.max(1, Math.floor(block * 0.25));
    var energies = [];
    for (var s = 0; s + 1 < kL.length; s += hop) {
      var e = 0, n = Math.min(block, kL.length - s);
      for (var i = 0; i < n; i++) { e += kL[s + i] * kL[s + i]; if (kR) e += kR[s + i] * kR[s + i]; }
      energies.push(e / n); if (s + block >= kL.length) break;
    }
    var gated = energies.filter(function (e) { return -0.691 + 10 * Math.log10(Math.max(e, 1e-20)) > -70; });
    if (!gated.length) { // quiet but real: ungated estimate, labelled by caller via level; true silence => null
      var m0 = energies.reduce(function (a, b) { return a + b; }, 0) / Math.max(energies.length, 1);
      return m0 > 1e-18 ? -0.691 + 10 * Math.log10(m0) : null; }
    var mean = gated.reduce(function (a, b) { return a + b; }, 0) / gated.length;
    var rel = -0.691 + 10 * Math.log10(Math.max(mean, 1e-20)) - 10;
    var g2 = gated.filter(function (e) { return -0.691 + 10 * Math.log10(Math.max(e, 1e-20)) > rel; });
    if (g2.length) mean = g2.reduce(function (a, b) { return a + b; }, 0) / g2.length;
    return -0.691 + 10 * Math.log10(Math.max(mean, 1e-20));
  }
  /* Chunked twin of lufsIntegrated: identical coefficients/gating/order. */
  async function lufsIntegratedAsync(L, R, sr, opts) {
    var tick = makeYielder(opts), kw = bs1770Coeffs(sr);
    async function runChunked(x, c, f0) {
      var y = new Float64Array(x.length), x1 = 0, x2 = 0, y1 = 0, y2 = 0;
      for (var i = 0; i < x.length; i++) { var v = sanitize(x[i]);
        var o = c[0] * v + c[1] * x1 + c[2] * x2 - c[3] * y1 - c[4] * y2;
        x2 = x1; x1 = v; y2 = y1; y1 = o; y[i] = o;
        if ((i & 131071) === 131071 && !(await tick(f0 + 0.1 * i / Math.max(1, x.length)))) return null; }
      return y;
    }
    var kL1 = await runChunked(L, kw.pre, 0); if (!kL1) return null;
    var kL = await runChunked(kL1, kw.rlb, 0.1); if (!kL) return null;
    var kR = null;
    if (R) { var kR1 = await runChunked(R, kw.pre, 0.2); if (!kR1) return null;
      kR = await runChunked(kR1, kw.rlb, 0.3); if (!kR) return null; }
    var block = Math.max(1, Math.floor(sr * 0.4)), hop = Math.max(1, Math.floor(block * 0.25));
    var energies = [];
    for (var s0 = 0; s0 + 1 < kL.length; s0 += hop) {
      var e = 0, n = Math.min(block, kL.length - s0);
      for (var i2 = 0; i2 < n; i2++) { e += kL[s0 + i2] * kL[s0 + i2]; if (kR) e += kR[s0 + i2] * kR[s0 + i2]; }
      energies.push(e / n); if (s0 + block >= kL.length) break;
      if ((energies.length & 15) === 15 && !(await tick(0.4 + 0.6 * s0 / Math.max(1, kL.length)))) return null;
    }
    var gated = energies.filter(function (e) { return -0.691 + 10 * Math.log10(Math.max(e, 1e-20)) > -70; });
    if (!gated.length) {
      var m0 = energies.reduce(function (a, b) { return a + b; }, 0) / Math.max(energies.length, 1);
      return m0 > 1e-18 ? -0.691 + 10 * Math.log10(m0) : null; }
    var mean = gated.reduce(function (a, b) { return a + b; }, 0) / gated.length;
    var rel = -0.691 + 10 * Math.log10(Math.max(mean, 1e-20)) - 10;
    var g2 = gated.filter(function (e) { return -0.691 + 10 * Math.log10(Math.max(e, 1e-20)) > rel; });
    if (g2.length) mean = g2.reduce(function (a, b) { return a + b; }, 0) / g2.length;
    return -0.691 + 10 * Math.log10(Math.max(mean, 1e-20));
  }
  function samplePeakDb(L, R) { var p = 0;
    for (var i = 0; i < L.length; i++) { var a = Math.abs(sanitize(L[i])); if (a > p) p = a;
      if (R) { var b = Math.abs(sanitize(R[i])); if (b > p) p = b; } }
    return lin2db(p); }
  function autoAnalyse(L, R, sr, light) {
    R = R || L; var nMin = Math.min(L.length, R.length); if (nMin < L.length) L = L.slice(0, nMin); if (nMin < R.length) R = R.slice(0, nMin);
    var mid = new Float64Array(L.length), midE = 0, sideE = 0;
    for (var i = 0; i < L.length; i++) { var lv = sanitize(L[i]), rv = sanitize(R[i]);
      mid[i] = (lv + rv) / 2; midE += mid[i] * mid[i];
      var sd0 = (lv - rv) / 2; sideE += sd0 * sd0; }
    var pink = pinkCompliance(mid, sr);
    var bc = bandCorrelation(L, R, sr);
    var env = envelopeFollower(mid, sr, 1, 50), trans = 0;
    for (i = 1; i < env.length; i++) if (env[i] > env[i - 1] * 1.5 && env[i] > 0.01) trans++;
    var bp = bandPowersDb(mid, sr);
    var sibE = 0, totE = 0;
    bp.forEach(function (b) { var e = Math.pow(10, b.db / 10); totE += e; if (b.fc >= 4000) sibE += e; });
    return {
      lufs: lufsIntegrated(L, R, sr), truePeakDb: samplePeakDb(L, R) <= -200 ? null : (light ? samplePeakDb(L, R) : lin2db(truePeakFastLin([L, R]))), tpEstimated: true, // light=sample-peak proxy; full=fast polyphase TP (margin 1.0 dB, exact only winner/export)
      correlation: correlation(L, R), monoLossDb: monoLossDb(L, R),
      // measured stereo width: RMS(side)/RMS(mid); null only if mid is
      // silent (pure antiphase), never invented. Objective Tier3 term and
      // the width-preservation oracle read exactly this number.
      sideMidRatio: midE > 1e-20 ? Math.sqrt(sideE / midE) : null,
      crestDb: crestDb([L, R]), pinkScore: pink.score, pinkSlope: pink.slopeDbOct,
      tiltDbPerOct: pink.slopeDbOct,
      // No fallback to raw bandPowersDb here: on silence (or silent mid,
      // e.g. pure antiphase) pinkCompliance reports bands [] and the raw
      // powers are the -200 dB sentinel floor, not measurements; the raw
      // entries also lack devDb, which poisoned corrective EQ with NaN.
      bands: pink.bands && pink.bands.length ? pink.bands : [], bandCorrelation: bc,
      subCorrelation: bc && bc[0] ? bc[0].corr : null,
      transientDensity: trans / Math.max(L.length / sr, 1e-9),
      sibilanceRatio: totE > 1e-18 ? clamp(sibE / totE, 0, 1) : 0,
      stateWeights: (function () { // tonal/noisy/transient superposition model (QVTS analogy, not literal quantum)
        // Silent mid (silence or pure antiphase): no spectral state to
        // report. Nulls, never the flatness of the -200 dB floor reading
        // back as noisy ~= 1. Threshold = pinkCompliance silence gate.
        if (midE / Math.max(L.length, 1) < 1e-12)
          return { tonal: null, noisy: null, transient: null };
        var flat = bp.length ? Math.exp(bp.reduce(function (a, b) { return a + b.db; }, 0) / bp.length / 10 * Math.LN10) /
          Math.max(totE / bp.length, 1e-20) : 0;
        var tonal = clamp(1 - flat, 0, 1), noisy = clamp(flat, 0, 1);
        var transient = clamp(trans / Math.max(L.length / sr, 1e-9) / 20, 0, 1);
        var sum = tonal + noisy + transient || 1;
        return { tonal: tonal / sum, noisy: noisy / sum, transient: transient / sum };
      })()
    };
  }
  /* Chunked twin of autoAnalyse (light path): same quantities, same
     accumulation order per sum; yields per budget slice. Returns null
     on cancel. */
  async function autoAnalyseAsync(L, R, sr, opts) {
    opts = opts || {};
    var tick = makeYielder(opts);
    function sub(f0, f1) { return { budgetMs: opts.budgetMs, isCancelled: opts.isCancelled,
      onProgress: function (f) { tick(f0 + (f1 - f0) * f); } }; }
    R = R || L; var nMin = Math.min(L.length, R.length);
    if (nMin < L.length) L = L.slice(0, nMin); if (nMin < R.length) R = R.slice(0, nMin);
    var mid = new Float64Array(L.length), midE = 0, sideE = 0;
    var dot = 0, sl = 0, sr2 = 0, pm = 0, peak = 0, ss = 0;
    for (var i = 0; i < L.length; i++) { var lv = sanitize(L[i]), rv = sanitize(R[i]);
      mid[i] = (lv + rv) / 2; midE += mid[i] * mid[i];
      var sd0 = (lv - rv) / 2; sideE += sd0 * sd0;
      dot += lv * rv; sl += lv * lv; sr2 += rv * rv; pm += mid[i] * mid[i];
      peak = Math.max(peak, Math.abs(lv), Math.abs(rv)); ss += lv * lv + rv * rv;
      if ((i & 131071) === 131071 && !(await tick(0.1 * i / Math.max(1, L.length)))) return null; }
    var pink = await pinkComplianceAsync(mid, sr, sub(0.1, 0.4)); if (!pink) return null;
    var bc = await bandCorrelationAsync(L, R, sr, sub(0.4, 0.7)); if (!bc) return null;
    var env = envelopeFollower(mid, sr, 1, 50), trans = 0;
    for (i = 1; i < env.length; i++) { if (env[i] > env[i - 1] * 1.5 && env[i] > 0.01) trans++;
      if ((i & 131071) === 131071 && !(await tick(0.7))) return null; }
    var bp = await bandPowersDbAsync(mid, sr, sub(0.7, 0.85)); if (!bp) return null;
    var sibE = 0, totE = 0;
    bp.forEach(function (b) { var e = Math.pow(10, b.db / 10); totE += e; if (b.fc >= 4000) sibE += e; });
    var lufs = await lufsIntegratedAsync(L, R, sr, sub(0.85, 1));
    if (opts.isCancelled && opts.isCancelled()) return null; // cancel != silence
    var spDb = lin2db(peak);
    var ref2 = (sl + sr2) / 2;
    return {
      lufs: lufs, truePeakDb: spDb <= -200 ? null : spDb, tpEstimated: true,
      correlation: (sl <= 1e-20 || sr2 <= 1e-20) ? null : clamp(dot / Math.sqrt(sl * sr2), -1, 1),
      monoLossDb: ref2 <= 1e-20 ? null : Math.max(-120, 10 * Math.log10(Math.max(pm, 1e-20) / ref2)),
      sideMidRatio: midE > 1e-20 ? Math.sqrt(sideE / midE) : null,
      crestDb: (peak === 0 || ss === 0) ? null : lin2db(peak) - 10 * Math.log10(ss / (2 * L.length)),
      pinkScore: pink.score, pinkSlope: pink.slopeDbOct,
      tiltDbPerOct: pink.slopeDbOct,
      bands: pink.bands && pink.bands.length ? pink.bands : [], bandCorrelation: bc,
      subCorrelation: bc && bc[0] ? bc[0].corr : null,
      transientDensity: trans / Math.max(L.length / sr, 1e-9),
      sibilanceRatio: totE > 1e-18 ? clamp(sibE / totE, 0, 1) : 0,
      stateWeights: (function () {
        if (midE / Math.max(L.length, 1) < 1e-12)
          return { tonal: null, noisy: null, transient: null };
        var flat = bp.length ? Math.exp(bp.reduce(function (a, b) { return a + b.db; }, 0) / bp.length / 10 * Math.LN10) /
          Math.max(totE / bp.length, 1e-20) : 0;
        var tonal = clamp(1 - flat, 0, 1), noisy = clamp(flat, 0, 1);
        var transient = clamp(trans / Math.max(L.length / sr, 1e-9) / 20, 0, 1);
        var sum = tonal + noisy + transient || 1;
        return { tonal: tonal / sum, noisy: noisy / sum, transient: transient / sum };
      })()
    };
  }
  function autoObjective(an, targetLufs, ceilingDb, ref) {
    if (an.lufs === null) return 1e6; // gated-out/silence is worst, never best
    var o = Math.abs(an.lufs - targetLufs) * 2;                       // Tier2 loudness
    o += Math.max(0, an.truePeakDb - ceilingDb) * 100;               // Tier0
    o += Math.max(0, -(an.monoLossDb == null ? 0 : an.monoLossDb) - 3) * 2; // Tier1 mono, heavy
    o += Math.max(0, 40 - (an.pinkScore || 0)) * 0.005;              // Tier2 tilt sanity, light
    o += Math.max(0, 3 - (an.crestDb || 0)) * 0.3;                   // only crushed crest penalised
    // Tier3 width preservation (below Tier0 ceiling / Tier1 mono / Tier2
    // loudness lexicographically: capped at 1.0, i.e. never worth >0.5 LU
    // of loudness or >0.5 dB of mono repair). Without it the optimiser
    // collapsed healthy tonal width x0.225 (corr 0.714 -> 0.983 at monoLoss
    // -0.67) because narrowing was free. Narrowing below 0.85x of the
    // reference side/mid is penalised quadratically in octaves; the
    // penalty fades out as Tier1 repair need grows (ref monoLoss -3 -> -6
    // dB), so antiphase repair still wins. Expansion beyond 1.25x and
    // fake widening of near-mono are penalised too (width only when needed).
    if (ref && ref.sideMidRatio != null && an.sideMidRatio != null) {
      var repairNeed = ref.monoLossDb == null ? 0 :
        clamp((-ref.monoLossDb - 3) / 3, 0, 1);
      // Tier1 mono must not be WORSENED for Tier2 loudness: per-channel
      // loud dynamics on peaky wide material manufactured antiphase side
      // (measured mono -2.00 -> -4.01, width x1.61, LUFS exact). The
      // absolute mono term alone (2/dB past -3) was outbid by loudness;
      // worsening past 0.25 dB costs 4/dB extra, uncapped (Tier1 > Tier2).
      if (ref.monoLossDb != null && an.monoLossDb != null &&
          an.monoLossDb < ref.monoLossDb - 0.25)
        o += (ref.monoLossDb - an.monoLossDb - 0.25) * 4;
      if (ref.sideMidRatio > 0.02) {
        var wRatio = an.sideMidRatio / ref.sideMidRatio;
        if (wRatio < 0.85 && ref.sideMidRatio > 0.05)
          o += Math.min(1, Math.pow(Math.log2(0.85 / Math.max(wRatio, 1e-6)), 2) * 0.5) * (1 - repairNeed);
        else if (wRatio > 1.25)
          o += Math.min(0.5, Math.pow(Math.log2(wRatio / 1.25), 2) * 0.5);
      } else if (an.sideMidRatio > 0.15) {
        o += Math.min(0.5, (an.sideMidRatio - 0.15) * 2); // near-mono fake widening
      }
    }
    return o;
  }
  function translationGuard(L, R, sr, strength) {
    // Tier1 after width/M/S/reverb: reduce low side (<1.3kHz taper, declared
    // engineering crossover) so mono translation cannot collapse. Zero-phase.
    if (!strength) return [L, R];
    var side = new Float64Array(L.length), i;
    for (i = 0; i < L.length; i++) side[i] = (L[i] - R[i]) / 2;
    var lp = biquadCoeffs("lp", sr, 1300, 0.7071, 0);
    var sideLow = biquadRun(biquadRun(side, lp).reverse(), lp).reverse();
    var outL = new Float64Array(L.length), outR = new Float64Array(R.length);
    for (i = 0; i < L.length; i++) { var mid = (L[i] + R[i]) / 2;
      var sd = side[i] - sideLow[i] * clamp(strength, 0, 1);
      outL[i] = mid + sd; outR[i] = mid - sd; }
    return [outL, outR];
  }
  function autoChain(L, R, sr, p, an) {
    var xL = Float64Array.from(L), xR = Float64Array.from(R), i;
    if (p.raw) { for (i = 0; i < xL.length; i++) { xL[i] = sanitize(xL[i]); xR[i] = sanitize(xR[i]); } return [xL, xR]; }
    if (an.correlation !== null && an.correlation < -0.8) { // Tier1 polarity correction
      for (i = 0; i < xR.length; i++) xR[i] = -xR[i]; }
    // DC/subsonic cleanup (conditional, declared)
    var hp = biquadCoeffs("hp", sr, 18, 0.7071, 0);
    xL = biquadRun(xL, hp); xR = biquadRun(xR, hp);
    // corrective EQ from pink deviation, capped +-4 dB, strength-scaled
    if (p.eqAmt > 0 && an.bands) an.bands.forEach(function (b) {
      var g = clamp(-b.devDb * 0.4, -4, 4) * p.eqAmt;
      if (Math.abs(g) < 0.1 || b.fc < 40 || b.fc > sr * 0.4) return;
      var c = biquadCoeffs("peak", sr, b.fc, 1.0, g);
      xL = biquadRun(xL, c); xR = biquadRun(xR, c);
    });
    // air shelf (macro)
    if (p.air > 0.01) { var ac = biquadCoeffs("shelf", sr, 8000, 0.7071, p.air * 3);
      xL = biquadRun(xL, ac); xR = biquadRun(xR, ac); }
    // M/S: mono-bass guard + guarded width
    var lpC = biquadCoeffs("lp", sr, 120, 0.7071, 0);
    var side = new Float64Array(xL.length);
    for (i = 0; i < xL.length; i++) side[i] = (xL[i] - xR[i]) / 2;
    var sideLow = biquadRun(biquadRun(side, lpC).reverse(), lpC).reverse(); // zero-phase filtfilt: fold must not phase-shift
    // Mono-bass fold is need-scaled, not unconditional: the old fixed 0.5
    // fold stripped half the sub side even when sub correlation was
    // healthy. fold = 0 at subCorr >= 0.5, 1 at subCorr <= 0 (antiphase
    // sub repair unchanged), linear between.
    var fold = an.subCorrelation === null ? 0 :
      clamp((0.5 - an.subCorrelation) / 0.5, 0, 1);
    for (i = 0; i < xL.length; i++) {
      var mid = (xL[i] + xR[i]) / 2;
      var sd = (side[i] - sideLow[i] * fold) * p.width;
      xL[i] = mid + sd; xR[i] = mid - sd;
    }
    // de-ess: HF band gain reduction when sibilance ratio high
    if (an.sibilanceRatio > 0.15 && p.deess > 0) {
      var hc = biquadCoeffs("hp", sr, 5000, 0.7071, 0);
      [0, 1].forEach(function (ch) {
        var src = ch ? xR : xL, hf = biquadRun(src, hc);
        var e = envelopeFollower(hf, sr, 1, 60), out = new Float64Array(src.length);
        for (var j = 0; j < src.length; j++) {
          var gr = clamp((lin2db(Math.max(e[j], 1e-9)) + 30) / 20, 0, 1) * p.deess * 0.7;
          out[j] = src[j] - hf[j] * gr;
        }
        if (ch) xR = out; else xL = out;
      });
    }
    // tape warmth (JA hysteresis, bounded mix)
    if (p.warmth > 0.01) {
      var jaL = createJilesAtherton({ sr: sr, drive: 0.3 + p.warmth, bias: 0.5, asymmetry: 0.2, fast: !!p.proxy, oversample: 4 }); // Contract 3.12: >=4x (linear-interp up + box decimate, documented in createJilesAtherton)
      var jaR = createJilesAtherton({ sr: sr, drive: 0.3 + p.warmth, bias: 0.5, asymmetry: 0.2, fast: !!p.proxy, oversample: 4 });
      var wL = jaL.process(xL), wR = jaR.process(xR), mixAmt = p.warmth * 0.5;
      for (i = 0; i < xL.length; i++) { xL[i] += (wL[i] - xL[i]) * mixAmt; xR[i] += (wR[i] - xR[i]) * mixAmt; }
    }
    // dynamics: parallel comp + OTT lite + DET punch
    if (p.comp > 0.01) { xL = parallelComp(xL, sr, { wet: p.comp * 0.6 }); xR = parallelComp(xR, sr, { wet: p.comp * 0.6 }); }
    if (p.ott > 0.01) { xL = ottLite(xL, sr, { amount: p.ott * 0.5 }); xR = ottLite(xR, sr, { amount: p.ott * 0.5 }); }
    if (Math.abs(p.punch) > 0.01) { xL = transientShaper(xL, sr, { attackDb: p.punch * 4, sustainDb: -p.punch }); xR = transientShaper(xR, sr, { attackDb: p.punch * 4, sustainDb: -p.punch }); } // negative punch = attack taming (loud candidate D)
    // space: modal membrane send (collision-aware amount set by caller)
    if (p.space > 0.01) {
      var mbL = createModalBank({ sr: sr, f0: 110, t60: 1.2, wet: p.space * 0.25, strike: 0.5 });
      var mbR = createModalBank({ sr: sr, f0: 110, t60: 1.2, wet: p.space * 0.25, strike: 0.5 });
      xL = mbL.process(xL); xR = mbR.process(xR);
    }
    // translation guard Tier1 after width/M/S/reverb, before clipper.
    // Need-scaled by measured mono loss: 0 when monoLoss >= -2 dB (healthy
    // width untouched; the old unconditional 0.3 stripped 30% of low side
    // amplitude on healthy material), 1 when monoLoss <= -4 dB.
    if (p.translation > 0 || p.translationForce > 0) { var tg = translationGuard(xL, xR, sr,
        clamp(Math.max(p.translation * clamp((-(an.monoLossDb || 0) - 2) / 2, 0, 1),
          p.translationForce || 0), 0, 1)); // translationForce: candidate-declared full guard (loud-wide)
      xL = tg[0]; xR = tg[1]; }
    // clipper before limiter (drive bounded): ADAA1 ceiling, Contract
    // 3.12 (was 1x ceilingClip). Half-sample delay declared by caller
    // via autoMaster latencySamples when driveDb > 0.01.
    if (p.driveDb > 0.01) {
      createAdaaCeiling({ ceilingDb: p.ceilingDb, driveDb: p.driveDb }).processInto(xL, xL);
      createAdaaCeiling({ ceilingDb: p.ceilingDb, driveDb: p.driveDb }).processInto(xR, xR);
    }
    return [xL, xR];
  }
  function autoMaster(L, R, sr, opts) {
    opts = opts || {}; R = R || L; var nMin2 = Math.min(L.length, R.length); L = L.slice(0, nMin2); R = R.slice(0, nMin2);
    var strength = (opts.strength == null || !isFinite(opts.strength)) ? 1 : clamp(opts.strength, 0, 1);
    var before = autoAnalyse(L, R, sr);
    if (opts.bypass || strength === 0 || before.lufs === null || before.lufs < -70) {
      return { L: Float64Array.from(L), R: Float64Array.from(R), before: before, after: before,
        moves: [{ stage: "bypass", delta: 0, reason: (before.lufs === null || before.lufs < -70) ? "silence/below -70 LUFS gate: exact no-op, no artefact amplified" : "bypass/strength 0: bit-identical",
          evidence: { value: before.lufs, bound: -70, margin: before.lufs === null ? null : before.lufs + 70,
            firstFailure: null, seed: opts.seed == null ? 1337 : opts.seed, spectrum: [],
            metamorphic: "identity probe", coverage: "full-signal", sensitivity: "not measured", taxonomy: "bypass" } }],
        params: {}, objective: autoObjective(before, opts.targetLufs == null ? -14 : opts.targetLufs, opts.ceilingDb == null ? -1 : opts.ceilingDb, before),
        baselineObjective: autoObjective(before, opts.targetLufs == null ? -14 : opts.targetLufs, opts.ceilingDb == null ? -1 : opts.ceilingDb, before), trimDb: 0 };
    }
    var preset = AUTO_TARGETS[opts.preset] || null;
    var targetLufs = (opts.targetLufs == null || !isFinite(opts.targetLufs)) ? (preset ? preset.lufs : -14) : opts.targetLufs;
    var ceilingDb = opts.ceilingDb == null ? (preset ? preset.ceilingDb : -1) : opts.ceilingDb;
    // Stage-0 -6 dB headroom first, down-only (keep-building-0810):
    // chain operates at -6 peak-estimate point; loudness gain below is
    // the makeup, ceiling enforcement stays last. before = original.
    var hrStage0 = headroomStage0(before.truePeakDb);
    if (hrStage0.deltaDb < 0) { var hrG = db2lin(hrStage0.deltaDb);
      for (var hrI = 0; hrI < L.length; hrI++) { L[hrI] *= hrG; R[hrI] *= hrG; } }
    var macros = opts.macros || {}, pref = opts.preference || {};
    var base = {
      eqAmt: strength, air: clamp(((macros.air || 0) + clamp(pref.air || 0, -0.3, 0.3)) * strength, 0, 1),
      warmth: clamp(((macros.warmth || 0) + clamp(pref.warmth || 0, -0.3, 0.3)) * strength, 0, 1),
      punch: clamp((macros.punch || 0) * strength, 0, 1), space: clamp((macros.space || 0) * strength, 0, 1),
      width: 1, deess: strength, comp: 0.5 * strength, ott: 0.4 * strength,
      driveDb: 0, ceilingDb: ceilingDb, translation: strength
    };
    var rng = mulberry32(opts.seed == null ? 1337 : opts.seed);
    // Strength semantics: gain aims at the strength-scaled effective target,
    // so candidates are SCORED against that same target (previously the full
    // target, which made partial-strength selection chase full loudness and
    // undershoot the effective target on ceiling-limited signals).
    var effTarget = before.lufs + (targetLufs - before.lufs) * strength;
    var candidates = [{ raw: true, eqAmt: 0, air: 0, warmth: 0, punch: 0, space: 0, width: 1, deess: 0, comp: 0, ott: 0, driveDb: 0, ceilingDb: ceilingDb }, base];
    // Structured need-gated candidates (deterministic, inside the existing
    // declared parameter bounds comp/ott<=1, drive<=2dB): random-only search
    // left Tier1 mono unrepaired for HF-antiphase (width range 0.85..1.15
    // cannot fix it, translation guard is <1.3kHz only) and made peaky
    // loudness seed-luck (objective spread 5.7..10.2 across seeds).
    function variant(over) { var v = {}; for (var k in base) v[k] = base[k];
      for (var k2 in over) v[k2] = over[k2]; return v; }
    candidates.push(variant({ comp: 0, ott: 0, driveDb: 0, punch: 0,
      eqAmt: 0.5 * strength })); // gentle / minimum-change
    if (before.sideMidRatio !== null && before.sideMidRatio > 0.1)
      // width-preserving: width exactly 1 and translation guard OFF, so a
      // candidate exists that cannot strip low side; the Tier3 objective
      // term can then actually select preservation instead of raw. On
      // antiphase material it loses to mono-safe via the Tier1 mono term.
      candidates.push(variant({ width: 1, translation: 0,
        eqAmt: 0.5 * strength, comp: 0.25 * strength, ott: 0.2 * strength,
        punch: 0, space: 0, warmth: 0, driveDb: 0 }));
    if (before.monoLossDb !== null && before.monoLossDb < -3)
      // mono-safe: pure Tier1 repair (full-band side reduction only).
      // Corrective EQ/dynamics must be OFF here: measured, pink-deviation
      // EQ re-boosts the antiphase band and cancels the width repair, so
      // the raw candidate kept winning with mono loss unrepaired.
      candidates.push(variant({ width: clamp(1 - 0.65 * strength, 0.35, 1),
        eqAmt: 0, comp: 0, ott: 0, deess: 0, air: 0, warmth: 0, punch: 0,
        space: 0, driveDb: 0 }));
    if (before.monoLossDb !== null && before.monoLossDb < -3 && before.monoLossDb > -4.5)
      // mono-safe-lite: moderate repair band only. Full guard overshoots
      // here (measured side/mid x0.056, mono -4.09 -> -0.02 when >-3 was
      // enough); width 0.65 with translation OFF is the minimum-change
      // repair the Tier3 term can select. Excluded when monoLoss <= -4.5
      // so severe antiphase (HF -5.12 -> -1.06) keeps the full repair.
      candidates.push(variant({ width: clamp(1 - 0.35 * strength, 0.65, 1),
        translation: 0, eqAmt: 0, comp: 0, ott: 0, deess: 0, air: 0,
        warmth: 0, punch: 0, space: 0, driveDb: 0 }));
    if ((before.crestDb || 0) > 12 || (before.truePeakDb - before.lufs) > 14) {
      // loud A: crest reduction at declared bounds, full corrective EQ
      // (measured: EQ amount is the dominant loudness dimension on peaky
      // material, boosting body bands relative to transient peaks).
      candidates.push(variant({ comp: strength, ott: strength,
        driveDb: 2 * strength, punch: 0, space: 0, warmth: 0,
        eqAmt: strength }));
      // loud B: moderate dynamics + full EQ (less OTT/drive distortion
      // risk; measured better than max-dynamics on sparse-transient case).
      // On wide material B becomes loud-wide instead: max dynamics for
      // loudness, width 0.85 pre-dynamics and the translation guard forced
      // half post-dynamics (full force collapsed ratio to x0.06), because per-channel loud dynamics manufacture
      // antiphase side (measured mono -2.00 -> -4.01, width x1.61) and
      // the before-mono need estimate cannot see it coming.
      if (before.sideMidRatio !== null && before.sideMidRatio > 0.1)
        candidates.push(variant({ comp: strength, ott: strength,
          driveDb: 2 * strength, punch: 0, space: 0, warmth: 0,
          eqAmt: strength, width: clamp(1 - 0.15 * strength, 0.85, 1),
          translationForce: 0.5 * strength }));
      else
        candidates.push(variant({ comp: 0.7 * strength, ott: 0.3 * strength,
          driveDb: 0.8 * strength, punch: 0.15 * strength, space: 0,
          warmth: 0, eqAmt: strength }));
      // loud C: clipper-only. Measured (worker probe): parallelComp/OTT
      // WORSEN TP-LUFS by +2.5..+4.0 dB on sparse-transient material
      // (+12 dB wet makeup, onsets pass), so bundling them into every loud
      // candidate made raw/gentle win; clipper alone improves it.
      candidates.push(variant({ comp: 0, ott: 0, driveDb: 2 * strength,
        punch: 0, space: 0, warmth: 0, eqAmt: 0 }));
      // loud D: negative punch (attack taming + sustain lift), measured
      // TP-LUFS improvement -3.97 dB on kick+bed where comp/OTT worsened it.
      candidates.push(variant({ comp: 0, ott: 0, driveDb: 2 * strength,
        punch: -strength, space: 0, warmth: 0, eqAmt: strength }));
    }
    for (var c = candidates.length; c < 8; c++) candidates.push({
      eqAmt: strength * (0.5 + rng() * 0.5), air: clamp(base.air + (rng() - 0.5) * 0.4 * strength, 0, 1),
      warmth: clamp(base.warmth + (rng() - 0.5) * 0.4 * strength, 0, 1), punch: clamp(base.punch + (rng() - 0.5) * 0.4 * strength, 0, 1),
      space: clamp(base.space + (rng() - 0.5) * 0.3 * strength, 0, 1), width: clamp(1 + (rng() - 0.5) * 0.3 * strength, 0.7, 1.3),
      deess: strength, comp: clamp(base.comp + (rng() - 0.5) * 0.4 * strength, 0, 1),
      ott: clamp(base.ott + (rng() - 0.5) * 0.4 * strength, 0, 1),
      driveDb: rng() * 2 * strength, ceilingDb: ceilingDb, translation: strength });
    var best = null, baselineObjective = null;
    /* Duration-capped candidates (declared): search runs on the loudest
       8 s excerpt when the track is longer; winner is re-rendered on the
       full signal with exact ceiling enforcement. Objective/baseline are
       excerpt objectives in that case, labelled in the optimiser move. */
    var capN = Math.floor(sr * 8), cL = L, cR = R, capped = false;
    if (L.length > capN) {
      capped = true;
      var win = Math.floor(sr * 0.5), bestS = 0, bestE = -1;
      for (var s0 = 0; s0 + capN <= L.length; s0 += win) {
        var ee = 0; for (var ii2 = s0; ii2 < s0 + capN; ii2 += 16) ee += L[ii2] * L[ii2] + R[ii2] * R[ii2];
        if (ee > bestE) { bestE = ee; bestS = s0; }
      }
      cL = L.slice(bestS, bestS + capN); cR = R.slice(bestS, bestS + capN);
    }
    candidates.forEach(function (p, idx) {
      p.proxy = capped || L.length > sr * 4; // candidate proxy chain declared; winner exact
      var out = autoChain(cL, cR, sr, p, before);
      // gain to target (full-signal LUFS), then ceiling enforcement
      var an1 = autoAnalyse(out[0], out[1], sr, true);
      var gDb = an1.lufs === null ? 0 : clamp(effTarget - an1.lufs, -48, 48);
      var g = db2lin(gDb);
      for (var i = 0; i < out[0].length; i++) { out[0][i] *= g; out[1][i] *= g; }
      // Candidate scoring: sample-peak proxy analysis (light) + fast
      // polyphase TP ceiling trim with 1.0 dB margin. Exact radius-192
      // enforcement runs on the winner below, which also restores the
      // loudness the conservative proxy margin cost (declared there).
      var ceil = (function () {
        var tpF = truePeakFastLin([out[0], out[1]]);
        var ceilLin = db2lin(ceilingDb - FAST_TP_MARGIN_DB), gd = 0;
        if (tpF > ceilLin) { var gg = ceilLin / tpF; gd = 20 * Math.log10(gg);
          for (var ii = 0; ii < out[0].length; ii++) { out[0][ii] *= gg; out[1][ii] *= gg; } }
        return { gainDb: gd };
      })();
      var an2 = autoAnalyse(out[0], out[1], sr, true);
      var obj = autoObjective(an2, effTarget, ceilingDb, before); // Tier3 width vs reference
      if (!best || obj < best.objective) best = { out: out, params: p, objective: obj, after: an2, gainDb: gDb, ceilGainDb: ceil.gainDb, idx: idx };
      if (idx === 0) baselineObjective = obj;
    });
    var p = best.params;
    if (capped) { // winner re-rendered full-signal, gain re-aimed, exact ceiling
      p.proxy = false;
      var fullOut = autoChain(L, R, sr, p, before);
      var fan = autoAnalyse(fullOut[0], fullOut[1], sr, true);
      var fgDb = fan.lufs === null ? 0 : clamp(effTarget - fan.lufs, -48, 48);
      var fg = db2lin(fgDb);
      for (var fi = 0; fi < fullOut[0].length; fi++) { fullOut[0][fi] *= fg; fullOut[1][fi] *= fg; }
      best.out = fullOut; best.gainDb = fgDb; best.ceilGainDb = 0;
    }
    var winCeil = enforceCeiling(best.out[0], best.out[1], ceilingDb); // exact radius-192, winner only
    best.ceilGainDb += winCeil.gainDb;
    best.after = autoAnalyse(best.out[0], best.out[1], sr);
    best.after.truePeakDb = winCeil.tpDb; best.after.tpEstimated = false; // exact winner TP
    /* Exact-TP loudness restoration (winner only): candidates are trimmed
       to ceiling-FAST_TP_MARGIN_DB (1.0 dB) because the fast estimator can
       under-read; enforceCeiling only trims further, so without this step
       the delivered master permanently loses the 0.70 dB between the proxy
       margin and the exact bound ceiling-TP_MARGIN_DB (0.30 dB) whenever
       the ceiling binds (measured sparse-hits club: TP exactly
       ceiling-1.0, LUFS -14.84 vs -14.14 reachable). Restore gain capped
       by BOTH the exact-measured headroom to ceiling-0.30 and the LUFS
       deficit to the effective target (never overshoots loudness, never
       loosens either margin), then re-verify with exact enforcement.
       Gain is scale-only: mono/width/pink/crest terms are invariant, so
       the recomputed objective is the delivered signal's objective. */
    var restoreDb = 0;
    if (isFinite(winCeil.tpDb) && best.after.lufs !== null && isFinite(best.after.lufs))
      restoreDb = Math.min((ceilingDb - TP_MARGIN_DB) - winCeil.tpDb,
        effTarget - best.after.lufs);
    if (restoreDb > 0.01) {
      var rg = db2lin(restoreDb);
      for (var ri = 0; ri < best.out[0].length; ri++) { best.out[0][ri] *= rg; best.out[1][ri] *= rg; }
      var reCeil = enforceCeiling(best.out[0], best.out[1], ceilingDb); // exact re-verify
      best.ceilGainDb += restoreDb + reCeil.gainDb;
      best.gainDb += restoreDb;
      best.after = autoAnalyse(best.out[0], best.out[1], sr);
      best.after.truePeakDb = reCeil.tpDb; best.after.tpEstimated = false;
      best.objective = autoObjective(best.after, effTarget, ceilingDb, before);
    } else restoreDb = 0;
    var after = best.after;
    var moves = [
      headroomMove(hrStage0, "before.truePeakDb estimate (tpEstimated; fast polyphase sync / sample-peak proxy async)", opts.seed),
      { stage: "analyse", delta: before.lufs, reason: "LUFS " + before.lufs.toFixed(2) + " TP " + before.truePeakDb.toFixed(2) + " corr " + (before.correlation || 0).toFixed(3) + " pink " + Math.round(before.pinkScore) },
      { stage: "corrective-eq", delta: p.eqAmt, reason: "pink-deviation EQ capped +-4dB, amount " + p.eqAmt.toFixed(2) },
      { stage: "mono-bass-guard", delta: before.subCorrelation || 0, reason: (p.raw ? "not engaged (raw candidate won); " : "") + "sub corr " + (before.subCorrelation || 0).toFixed(3) + (before.subCorrelation < 0.3 ? " <0.3: fold sub to mono" : ": partial fold") },
      { stage: "de-ess", delta: before.sibilanceRatio, reason: before.sibilanceRatio > 0.15 ? "engaged, sibilance ratio " + before.sibilanceRatio.toFixed(3) : "not engaged, sibilance ratio " + before.sibilanceRatio.toFixed(3) },
      { stage: "tape-warmth", delta: p.warmth, reason: "JA hysteresis 4x-oversampled mix " + (p.warmth * 0.5).toFixed(2) },
      { stage: "dynamics", delta: p.comp + p.ott + p.punch, reason: "parallel comp " + p.comp.toFixed(2) + " OTT " + p.ott.toFixed(2) + " DET punch " + p.punch.toFixed(2) },
      { stage: "clipper-limiter", delta: best.ceilGainDb, reason: "drive " + p.driveDb.toFixed(2) + "dB then ADAA1 ceiling (half-sample delay) " + ceilingDb + " dBTP, trim " + best.ceilGainDb.toFixed(2) + "dB" },
      { stage: "loudness-target", delta: after.lufs - before.lufs, reason: "gain " + best.gainDb.toFixed(2) + "dB toward " + targetLufs + " LUFS, reached " + after.lufs.toFixed(2) },
      { stage: "polarity-hp-air-width-space", delta: p.width, reason: "polarity flip " + (before.correlation < -0.8 ? "engaged" : "not engaged") + ", 18Hz HP, air " + p.air.toFixed(2) + ", width " + p.width.toFixed(2) + ", space " + p.space.toFixed(2) },
      { stage: "optimiser", delta: baselineObjective - best.objective, reason: "seeded search on " + (capped ? "loudest 8s excerpt (duration-capped, winner re-rendered full)" : "full signal") + " (raw+base+gentle+need-gated mono/loud/width-preserving+random) vs raw+gain+ceiling baseline, candidate " + (best.idx + 1) + "/8, objective " + best.objective.toFixed(3) + " vs baseline " + baselineObjective.toFixed(3) + ", scored vs effective target " + effTarget.toFixed(2) + " LUFS (strength " + strength + ")" + (restoreDb > 0 ? ", exact-TP loudness restoration +" + restoreDb.toFixed(2) + "dB (proxy margin recovered, ceiling-" + TP_MARGIN_DB.toFixed(2) + " exact bound held, objective is delivered signal)" : "") + ", Tier3 width side/mid " + (before.sideMidRatio == null ? "n/a" : before.sideMidRatio.toFixed(3)) + " -> " + (after.sideMidRatio == null ? "n/a" : after.sideMidRatio.toFixed(3)) }
    ];
    moves.forEach(function (m) { if (m.evidence) return; m.evidence = { value: m.delta, bound: ceilingDb,
      margin: ceilingDb - after.truePeakDb, firstFailure: null, seed: opts.seed == null ? 1337 : opts.seed,
      spectrum: after.bands ? after.bands.map(function (b) { return b.db; }) : [],
      metamorphic: "candidate-vs-baseline objective", coverage: "full-signal",
      sensitivity: "not measured", taxonomy: m.stage }; });
    moves.push({ stage: "translation-guard", delta: (after.monoLossDb || 0) - (before.monoLossDb || 0),
      reason: "Tier1 guard after width/M/S/reverb; mono loss " + (before.monoLossDb || 0).toFixed(2) + " -> " + (after.monoLossDb || 0).toFixed(2) + " dB; harmonic-bass ratio is declared device model, dither once at export only",
      evidence: { value: after.monoLossDb, bound: -3, margin: (after.monoLossDb || 0) + 3, firstFailure: null,
        seed: opts.seed == null ? 1337 : opts.seed, spectrum: [], metamorphic: "antiphase probe",
        coverage: "full-signal", sensitivity: "strength", taxonomy: "translation" } });
    evidenceMoves(before, after).forEach(function (m) { moves.push(m); });
    return { L: best.out[0], R: best.out[1], before: before, after: after, moves: moves,
      params: p, objective: best.objective, baselineObjective: baselineObjective,
      latencySamples: p.driveDb > 0.01 ? 0.5 : 0, // ADAA1 clipper half-sample; scope declared in move log
      trimDb: before.lufs - after.lufs };
  }
  /* Chunked-async AUTO twins (Manager live-test freeze 2840 ms,
     2026-12-16): same candidates/objective/moves as sync autoMaster /
     autoMixStems, but every stage yields via makeYielder, progress +
     cancel checked per slice; cancel returns null, no partial result.
     JA/modal sliced statefully (bit-identical slices); analyses and
     exact ceiling use existing async twins. */
  async function autoChainAsync(L, R, sr, p, an, tick, f0, f1) {
    var xL = Float64Array.from(L), xR = Float64Array.from(R), i;
    function stage(f) { return tick(f0 + (f1 - f0) * f); }
    if (p.raw) { for (i = 0; i < xL.length; i++) { xL[i] = sanitize(xL[i]); xR[i] = sanitize(xR[i]);
      if ((i & 131071) === 131071 && !(await stage(0.5))) return null; } return [xL, xR]; }
    if (an.correlation !== null && an.correlation < -0.8)
      for (i = 0; i < xR.length; i++) xR[i] = -xR[i];
    var hp = biquadCoeffs("hp", sr, 18, 0.7071, 0);
    xL = await biquadRunAsync(xL, hp, function(){return stage(0.05);}); if(!xL) return null; xR = await biquadRunAsync(xR, hp, function(){return stage(0.08);}); if(!xR) return null;
    if (!(await stage(0.1))) return null;
    if (p.eqAmt > 0 && an.bands) { for (var bi = 0; bi < an.bands.length; bi++) { var b = an.bands[bi];
      var g = clamp(-b.devDb * 0.4, -4, 4) * p.eqAmt;
      if (Math.abs(g) < 0.1 || b.fc < 40 || b.fc > sr * 0.4) continue;
      var c = biquadCoeffs("peak", sr, b.fc, 1.0, g);
      xL = await biquadRunAsync(xL, c, function(){return stage(0.2);}); if(!xL) return null; xR = await biquadRunAsync(xR, c, function(){return stage(0.25);}); if(!xR) return null;
      if (!(await stage(0.1 + 0.2 * bi / an.bands.length))) return null; } }
    if (p.air > 0.01) { var ac = biquadCoeffs("shelf", sr, 8000, 0.7071, p.air * 3);
      xL = await biquadRunAsync(xL, ac, function(){return stage(0.3);}); if(!xL) return null; xR = await biquadRunAsync(xR, ac, function(){return stage(0.32);}); if(!xR) return null; }
    var lpC = biquadCoeffs("lp", sr, 120, 0.7071, 0);
    var side = new Float64Array(xL.length);
    for (i = 0; i < xL.length; i++) side[i] = (xL[i] - xR[i]) / 2;
    var sl1 = await biquadRunAsync(side, lpC, function(){return stage(0.33);}); if(!sl1) return null;
    var sl2 = await biquadRunAsync(sl1.reverse(), lpC, function(){return stage(0.34);}); if(!sl2) return null;
    var sideLow = sl2.reverse();
    var fold = an.subCorrelation === null ? 0 : clamp((0.5 - an.subCorrelation) / 0.5, 0, 1);
    for (i = 0; i < xL.length; i++) { var mid = (xL[i] + xR[i]) / 2;
      var sd = (side[i] - sideLow[i] * fold) * p.width; xL[i] = mid + sd; xR[i] = mid - sd; }
    if (!(await stage(0.35))) return null;
    if (an.sibilanceRatio > 0.15 && p.deess > 0) {
      var hc = biquadCoeffs("hp", sr, 5000, 0.7071, 0);
      for (var ch = 0; ch < 2; ch++) { var src = ch ? xR : xL, hf = await biquadRunAsync(src, hc, function(){return stage(0.4);}); if(!hf) return null;
        var e = envelopeFollower(hf, sr, 1, 60), out = new Float64Array(src.length);
        for (var j = 0; j < src.length; j++) { var gr = clamp((lin2db(Math.max(e[j], 1e-9)) + 30) / 20, 0, 1) * p.deess * 0.7;
          out[j] = src[j] - hf[j] * gr; }
        if (ch) xR = out; else xL = out; }
      if (!(await stage(0.45))) return null; }
    if (p.warmth > 0.01) {
      var jaL = createJilesAtherton({ sr: sr, drive: 0.3 + p.warmth, bias: 0.5, asymmetry: 0.2, fast: !!p.proxy, oversample: 4 });
      var jaR = createJilesAtherton({ sr: sr, drive: 0.3 + p.warmth, bias: 0.5, asymmetry: 0.2, fast: !!p.proxy, oversample: 4 });
      var jaTick = function(){ return stage(0.5); };
      var wL = await jaL.processAsync(xL, jaTick), wR = wL && await jaR.processAsync(xR, jaTick);
      if (!wL || !wR) return null;
      var mixAmt = p.warmth * 0.5;
      for (i = 0; i < xL.length; i++) { xL[i] += (wL[i] - xL[i]) * mixAmt; xR[i] += (wR[i] - xR[i]) * mixAmt; } }
    if (!(await stage(0.6))) return null;
    if (p.comp > 0.01) { xL = await parallelCompAsync(xL, sr, { wet: p.comp * 0.6 }, function(){return stage(0.65);}); if(!xL) return null; xR = await parallelCompAsync(xR, sr, { wet: p.comp * 0.6 }, function(){return stage(0.68);}); if(!xR) return null; }
    if (!(await stage(0.7))) return null;
    if (p.ott > 0.01) { xL = await ottLiteAsync(xL, sr, { amount: p.ott * 0.5 }, function(){return stage(0.72);}); if(!xL) return null; xR = await ottLiteAsync(xR, sr, { amount: p.ott * 0.5 }, function(){return stage(0.75);}); if(!xR) return null; }
    if (Math.abs(p.punch) > 0.01) { xL = await transientShaperAsync(xL, sr, { attackDb: p.punch * 4, sustainDb: -p.punch }, function(){return stage(0.78);}); if(!xL) return null; xR = await transientShaperAsync(xR, sr, { attackDb: p.punch * 4, sustainDb: -p.punch }, function(){return stage(0.8);}); if(!xR) return null; }
    if (!(await stage(0.8))) return null;
    if (p.space > 0.01) {
      var mbL = createModalBank({ sr: sr, f0: 110, t60: 1.2, wet: p.space * 0.25, strike: 0.5 });
      var mbR = createModalBank({ sr: sr, f0: 110, t60: 1.2, wet: p.space * 0.25, strike: 0.5 });
      var oL = new Float64Array(xL.length), oR = new Float64Array(xR.length), SL = 4096;
      for (var s0 = 0; s0 < xL.length; s0 += SL) { var e0 = Math.min(xL.length, s0 + SL);
        mbL.processInto(xL.subarray(s0, e0), oL.subarray(s0, e0));
        mbR.processInto(xR.subarray(s0, e0), oR.subarray(s0, e0));
        if (!(await stage(0.8 + 0.1 * e0 / xL.length))) return null; }
      xL = oL; xR = oR; }
    if (p.translation > 0 || p.translationForce > 0) { var tg = translationGuard(xL, xR, sr,
        clamp(Math.max(p.translation * clamp((-(an.monoLossDb || 0) - 2) / 2, 0, 1), p.translationForce || 0), 0, 1));
      xL = tg[0]; xR = tg[1]; }
    if (p.driveDb > 0.01) {
      for (var ac2 = 0; ac2 < 2; ac2++) { var ad = createAdaaCeiling({ ceilingDb: p.ceilingDb, driveDb: p.driveDb });
        var ax = ac2 ? xR : xL;
        for (var as0 = 0; as0 < ax.length; as0 += 16384) { var ae0 = Math.min(ax.length, as0 + 16384);
          ad.processInto(ax.subarray(as0, ae0), ax.subarray(as0, ae0));
          if (!(await stage(0.95))) return null; } } }
    if (!(await stage(1))) return null;
    return [xL, xR];
  }
  async function autoMasterAsync(L, R, sr, opts) {
    opts = opts || {}; var tick = makeYielder(opts);
    function sub(f0,f1){return {budgetMs:opts.budgetMs,isCancelled:opts.isCancelled,onProgress:function(f){tick(f0+(f1-f0)*f);}};} R = R || L; var nMin2 = Math.min(L.length, R.length); L = L.slice(0, nMin2); R = R.slice(0, nMin2);
    var strength = (opts.strength == null || !isFinite(opts.strength)) ? 1 : clamp(opts.strength, 0, 1);
    var before = await autoAnalyseAsync(L, R, sr, sub(0,0.08)); if(!before) return null;
    if (opts.bypass || strength === 0 || before.lufs === null || before.lufs < -70) {
      return { L: Float64Array.from(L), R: Float64Array.from(R), before: before, after: before,
        moves: [{ stage: "bypass", delta: 0, reason: (before.lufs === null || before.lufs < -70) ? "silence/below -70 LUFS gate: exact no-op, no artefact amplified" : "bypass/strength 0: bit-identical",
          evidence: { value: before.lufs, bound: -70, margin: before.lufs === null ? null : before.lufs + 70,
            firstFailure: null, seed: opts.seed == null ? 1337 : opts.seed, spectrum: [],
            metamorphic: "identity probe", coverage: "full-signal", sensitivity: "not measured", taxonomy: "bypass" } }],
        params: {}, objective: autoObjective(before, opts.targetLufs == null ? -14 : opts.targetLufs, opts.ceilingDb == null ? -1 : opts.ceilingDb, before),
        baselineObjective: autoObjective(before, opts.targetLufs == null ? -14 : opts.targetLufs, opts.ceilingDb == null ? -1 : opts.ceilingDb, before), trimDb: 0 };
    }
    var preset = AUTO_TARGETS[opts.preset] || null;
    var targetLufs = (opts.targetLufs == null || !isFinite(opts.targetLufs)) ? (preset ? preset.lufs : -14) : opts.targetLufs;
    var ceilingDb = opts.ceilingDb == null ? (preset ? preset.ceilingDb : -1) : opts.ceilingDb;
    // Stage-0 -6 dB headroom first, down-only (keep-building-0810):
    // chain operates at -6 peak-estimate point; loudness gain below is
    // the makeup, ceiling enforcement stays last. before = original.
    var hrStage0 = headroomStage0(before.truePeakDb);
    if (hrStage0.deltaDb < 0) { var hrG = db2lin(hrStage0.deltaDb);
      for (var hrI = 0; hrI < L.length; hrI++) { L[hrI] *= hrG; R[hrI] *= hrG; } }
    var macros = opts.macros || {}, pref = opts.preference || {};
    var base = {
      eqAmt: strength, air: clamp(((macros.air || 0) + clamp(pref.air || 0, -0.3, 0.3)) * strength, 0, 1),
      warmth: clamp(((macros.warmth || 0) + clamp(pref.warmth || 0, -0.3, 0.3)) * strength, 0, 1),
      punch: clamp((macros.punch || 0) * strength, 0, 1), space: clamp((macros.space || 0) * strength, 0, 1),
      width: 1, deess: strength, comp: 0.5 * strength, ott: 0.4 * strength,
      driveDb: 0, ceilingDb: ceilingDb, translation: strength
    };
    var rng = mulberry32(opts.seed == null ? 1337 : opts.seed);
    // Strength semantics: gain aims at the strength-scaled effective target,
    // so candidates are SCORED against that same target (previously the full
    // target, which made partial-strength selection chase full loudness and
    // undershoot the effective target on ceiling-limited signals).
    var effTarget = before.lufs + (targetLufs - before.lufs) * strength;
    var candidates = [{ raw: true, eqAmt: 0, air: 0, warmth: 0, punch: 0, space: 0, width: 1, deess: 0, comp: 0, ott: 0, driveDb: 0, ceilingDb: ceilingDb }, base];
    // Structured need-gated candidates (deterministic, inside the existing
    // declared parameter bounds comp/ott<=1, drive<=2dB): random-only search
    // left Tier1 mono unrepaired for HF-antiphase (width range 0.85..1.15
    // cannot fix it, translation guard is <1.3kHz only) and made peaky
    // loudness seed-luck (objective spread 5.7..10.2 across seeds).
    function variant(over) { var v = {}; for (var k in base) v[k] = base[k];
      for (var k2 in over) v[k2] = over[k2]; return v; }
    candidates.push(variant({ comp: 0, ott: 0, driveDb: 0, punch: 0,
      eqAmt: 0.5 * strength })); // gentle / minimum-change
    if (before.sideMidRatio !== null && before.sideMidRatio > 0.1)
      // width-preserving: width exactly 1 and translation guard OFF, so a
      // candidate exists that cannot strip low side; the Tier3 objective
      // term can then actually select preservation instead of raw. On
      // antiphase material it loses to mono-safe via the Tier1 mono term.
      candidates.push(variant({ width: 1, translation: 0,
        eqAmt: 0.5 * strength, comp: 0.25 * strength, ott: 0.2 * strength,
        punch: 0, space: 0, warmth: 0, driveDb: 0 }));
    if (before.monoLossDb !== null && before.monoLossDb < -3)
      // mono-safe: pure Tier1 repair (full-band side reduction only).
      // Corrective EQ/dynamics must be OFF here: measured, pink-deviation
      // EQ re-boosts the antiphase band and cancels the width repair, so
      // the raw candidate kept winning with mono loss unrepaired.
      candidates.push(variant({ width: clamp(1 - 0.65 * strength, 0.35, 1),
        eqAmt: 0, comp: 0, ott: 0, deess: 0, air: 0, warmth: 0, punch: 0,
        space: 0, driveDb: 0 }));
    if (before.monoLossDb !== null && before.monoLossDb < -3 && before.monoLossDb > -4.5)
      // mono-safe-lite: moderate repair band only. Full guard overshoots
      // here (measured side/mid x0.056, mono -4.09 -> -0.02 when >-3 was
      // enough); width 0.65 with translation OFF is the minimum-change
      // repair the Tier3 term can select. Excluded when monoLoss <= -4.5
      // so severe antiphase (HF -5.12 -> -1.06) keeps the full repair.
      candidates.push(variant({ width: clamp(1 - 0.35 * strength, 0.65, 1),
        translation: 0, eqAmt: 0, comp: 0, ott: 0, deess: 0, air: 0,
        warmth: 0, punch: 0, space: 0, driveDb: 0 }));
    if ((before.crestDb || 0) > 12 || (before.truePeakDb - before.lufs) > 14) {
      // loud A: crest reduction at declared bounds, full corrective EQ
      // (measured: EQ amount is the dominant loudness dimension on peaky
      // material, boosting body bands relative to transient peaks).
      candidates.push(variant({ comp: strength, ott: strength,
        driveDb: 2 * strength, punch: 0, space: 0, warmth: 0,
        eqAmt: strength }));
      // loud B: moderate dynamics + full EQ (less OTT/drive distortion
      // risk; measured better than max-dynamics on sparse-transient case).
      // On wide material B becomes loud-wide instead: max dynamics for
      // loudness, width 0.85 pre-dynamics and the translation guard forced
      // half post-dynamics (full force collapsed ratio to x0.06), because per-channel loud dynamics manufacture
      // antiphase side (measured mono -2.00 -> -4.01, width x1.61) and
      // the before-mono need estimate cannot see it coming.
      if (before.sideMidRatio !== null && before.sideMidRatio > 0.1)
        candidates.push(variant({ comp: strength, ott: strength,
          driveDb: 2 * strength, punch: 0, space: 0, warmth: 0,
          eqAmt: strength, width: clamp(1 - 0.15 * strength, 0.85, 1),
          translationForce: 0.5 * strength }));
      else
        candidates.push(variant({ comp: 0.7 * strength, ott: 0.3 * strength,
          driveDb: 0.8 * strength, punch: 0.15 * strength, space: 0,
          warmth: 0, eqAmt: strength }));
      // loud C: clipper-only. Measured (worker probe): parallelComp/OTT
      // WORSEN TP-LUFS by +2.5..+4.0 dB on sparse-transient material
      // (+12 dB wet makeup, onsets pass), so bundling them into every loud
      // candidate made raw/gentle win; clipper alone improves it.
      candidates.push(variant({ comp: 0, ott: 0, driveDb: 2 * strength,
        punch: 0, space: 0, warmth: 0, eqAmt: 0 }));
      // loud D: negative punch (attack taming + sustain lift), measured
      // TP-LUFS improvement -3.97 dB on kick+bed where comp/OTT worsened it.
      candidates.push(variant({ comp: 0, ott: 0, driveDb: 2 * strength,
        punch: -strength, space: 0, warmth: 0, eqAmt: strength }));
    }
    for (var c = candidates.length; c < 8; c++) candidates.push({
      eqAmt: strength * (0.5 + rng() * 0.5), air: clamp(base.air + (rng() - 0.5) * 0.4 * strength, 0, 1),
      warmth: clamp(base.warmth + (rng() - 0.5) * 0.4 * strength, 0, 1), punch: clamp(base.punch + (rng() - 0.5) * 0.4 * strength, 0, 1),
      space: clamp(base.space + (rng() - 0.5) * 0.3 * strength, 0, 1), width: clamp(1 + (rng() - 0.5) * 0.3 * strength, 0.7, 1.3),
      deess: strength, comp: clamp(base.comp + (rng() - 0.5) * 0.4 * strength, 0, 1),
      ott: clamp(base.ott + (rng() - 0.5) * 0.4 * strength, 0, 1),
      driveDb: rng() * 2 * strength, ceilingDb: ceilingDb, translation: strength });
    var best = null, baselineObjective = null;
    /* Duration-capped candidates (declared): search runs on the loudest
       8 s excerpt when the track is longer; winner is re-rendered on the
       full signal with exact ceiling enforcement. Objective/baseline are
       excerpt objectives in that case, labelled in the optimiser move. */
    var capN = Math.floor(sr * 8), cL = L, cR = R, capped = false;
    if (L.length > capN) {
      capped = true;
      var win = Math.floor(sr * 0.5), bestS = 0, bestE = -1;
      for (var s0 = 0; s0 + capN <= L.length; s0 += win) {
        var ee = 0; for (var ii2 = s0; ii2 < s0 + capN; ii2 += 16) ee += L[ii2] * L[ii2] + R[ii2] * R[ii2];
        if (ee > bestE) { bestE = ee; bestS = s0; }
      }
      cL = L.slice(bestS, bestS + capN); cR = R.slice(bestS, bestS + capN);
    }
    for (var idx = 0; idx < candidates.length; idx++) { var p = candidates[idx];
      p.proxy = capped || L.length > sr * 4; // candidate proxy chain declared; winner exact
      var cf0=0.08+0.62*idx/candidates.length, cf1=0.08+0.62*(idx+1)/candidates.length;
      var out = await autoChainAsync(cL, cR, sr, p, before, tick, cf0, cf0+(cf1-cf0)*0.6); if(!out) return null;
      // gain to target (full-signal LUFS), then ceiling enforcement
      var an1 = await autoAnalyseAsync(out[0], out[1], sr, sub(cf0+(cf1-cf0)*0.6,cf0+(cf1-cf0)*0.75)); if(!an1) return null;
      var gDb = an1.lufs === null ? 0 : clamp(effTarget - an1.lufs, -48, 48);
      var g = db2lin(gDb);
      for (var i = 0; i < out[0].length; i++) { out[0][i] *= g; out[1][i] *= g; }
      // Candidate scoring: sample-peak proxy analysis (light) + fast
      // polyphase TP ceiling trim with 1.0 dB margin. Exact radius-192
      // enforcement runs on the winner below, which also restores the
      // loudness the conservative proxy margin cost (declared there).
      var ceil = await (async function () {
        var tpF = await truePeakFastLinAsync([out[0], out[1]], sub(cf0+(cf1-cf0)*0.75,cf0+(cf1-cf0)*0.85)); if(tpF===null) return null;
        var ceilLin = db2lin(ceilingDb - FAST_TP_MARGIN_DB), gd = 0;
        if (tpF > ceilLin) { var gg = ceilLin / tpF; gd = 20 * Math.log10(gg);
          for (var ii = 0; ii < out[0].length; ii++) { out[0][ii] *= gg; out[1][ii] *= gg; } }
        return { gainDb: gd };
      })();
      var an2 = await autoAnalyseAsync(out[0], out[1], sr, sub(cf0+(cf1-cf0)*0.85,cf1)); if(!an2) return null;
      var obj = autoObjective(an2, effTarget, ceilingDb, before); // Tier3 width vs reference
      if (!best || obj < best.objective) best = { out: out, params: p, objective: obj, after: an2, gainDb: gDb, ceilGainDb: ceil.gainDb, idx: idx };
      if (idx === 0) baselineObjective = obj;
      if(!(await tick(cf1))) return null;
    }
    var p = best.params;
    if (capped) { // winner re-rendered full-signal, gain re-aimed, exact ceiling
      p.proxy = false;
      var fullOut = await autoChainAsync(L, R, sr, p, before, tick, 0.7, 0.8); if(!fullOut) return null;
      var fan = await autoAnalyseAsync(fullOut[0], fullOut[1], sr, sub(0.8,0.84)); if(!fan) return null;
      var fgDb = fan.lufs === null ? 0 : clamp(effTarget - fan.lufs, -48, 48);
      var fg = db2lin(fgDb);
      for (var fi = 0; fi < fullOut[0].length; fi++) { fullOut[0][fi] *= fg; fullOut[1][fi] *= fg; }
      best.out = fullOut; best.gainDb = fgDb; best.ceilGainDb = 0;
    }
    var winCeil = await enforceCeilingAsync(best.out[0], best.out[1], ceilingDb, sub(0.84,0.92)); if(!winCeil) return null; // exact radius-192, winner only
    best.ceilGainDb += winCeil.gainDb;
    best.after = await autoAnalyseAsync(best.out[0], best.out[1], sr, sub(0.92,0.95)); if(!best.after) return null;
    best.after.truePeakDb = winCeil.tpDb; best.after.tpEstimated = false; // exact winner TP
    /* Exact-TP loudness restoration (winner only): candidates are trimmed
       to ceiling-FAST_TP_MARGIN_DB (1.0 dB) because the fast estimator can
       under-read; enforceCeiling only trims further, so without this step
       the delivered master permanently loses the 0.70 dB between the proxy
       margin and the exact bound ceiling-TP_MARGIN_DB (0.30 dB) whenever
       the ceiling binds (measured sparse-hits club: TP exactly
       ceiling-1.0, LUFS -14.84 vs -14.14 reachable). Restore gain capped
       by BOTH the exact-measured headroom to ceiling-0.30 and the LUFS
       deficit to the effective target (never overshoots loudness, never
       loosens either margin), then re-verify with exact enforcement.
       Gain is scale-only: mono/width/pink/crest terms are invariant, so
       the recomputed objective is the delivered signal's objective. */
    var restoreDb = 0;
    if (isFinite(winCeil.tpDb) && best.after.lufs !== null && isFinite(best.after.lufs))
      restoreDb = Math.min((ceilingDb - TP_MARGIN_DB) - winCeil.tpDb,
        effTarget - best.after.lufs);
    if (restoreDb > 0.01) {
      var rg = db2lin(restoreDb);
      for (var ri = 0; ri < best.out[0].length; ri++) { best.out[0][ri] *= rg; best.out[1][ri] *= rg; }
      var reCeil = await enforceCeilingAsync(best.out[0], best.out[1], ceilingDb, sub(0.95,0.98)); if(!reCeil) return null; // exact re-verify
      best.ceilGainDb += restoreDb + reCeil.gainDb;
      best.gainDb += restoreDb;
      best.after = await autoAnalyseAsync(best.out[0], best.out[1], sr, sub(0.98,1)); if(!best.after) return null;
      best.after.truePeakDb = reCeil.tpDb; best.after.tpEstimated = false;
      best.objective = autoObjective(best.after, effTarget, ceilingDb, before);
    } else restoreDb = 0;
    var after = best.after;
    var moves = [
      headroomMove(hrStage0, "before.truePeakDb estimate (tpEstimated; fast polyphase sync / sample-peak proxy async)", opts.seed),
      { stage: "analyse", delta: before.lufs, reason: "LUFS " + before.lufs.toFixed(2) + " TP " + before.truePeakDb.toFixed(2) + " corr " + (before.correlation || 0).toFixed(3) + " pink " + Math.round(before.pinkScore) },
      { stage: "corrective-eq", delta: p.eqAmt, reason: "pink-deviation EQ capped +-4dB, amount " + p.eqAmt.toFixed(2) },
      { stage: "mono-bass-guard", delta: before.subCorrelation || 0, reason: (p.raw ? "not engaged (raw candidate won); " : "") + "sub corr " + (before.subCorrelation || 0).toFixed(3) + (before.subCorrelation < 0.3 ? " <0.3: fold sub to mono" : ": partial fold") },
      { stage: "de-ess", delta: before.sibilanceRatio, reason: before.sibilanceRatio > 0.15 ? "engaged, sibilance ratio " + before.sibilanceRatio.toFixed(3) : "not engaged, sibilance ratio " + before.sibilanceRatio.toFixed(3) },
      { stage: "tape-warmth", delta: p.warmth, reason: "JA hysteresis 4x-oversampled mix " + (p.warmth * 0.5).toFixed(2) },
      { stage: "dynamics", delta: p.comp + p.ott + p.punch, reason: "parallel comp " + p.comp.toFixed(2) + " OTT " + p.ott.toFixed(2) + " DET punch " + p.punch.toFixed(2) },
      { stage: "clipper-limiter", delta: best.ceilGainDb, reason: "drive " + p.driveDb.toFixed(2) + "dB then ADAA1 ceiling (half-sample delay) " + ceilingDb + " dBTP, trim " + best.ceilGainDb.toFixed(2) + "dB" },
      { stage: "loudness-target", delta: after.lufs - before.lufs, reason: "gain " + best.gainDb.toFixed(2) + "dB toward " + targetLufs + " LUFS, reached " + after.lufs.toFixed(2) },
      { stage: "polarity-hp-air-width-space", delta: p.width, reason: "polarity flip " + (before.correlation < -0.8 ? "engaged" : "not engaged") + ", 18Hz HP, air " + p.air.toFixed(2) + ", width " + p.width.toFixed(2) + ", space " + p.space.toFixed(2) },
      { stage: "optimiser", delta: baselineObjective - best.objective, reason: "seeded search on " + (capped ? "loudest 8s excerpt (duration-capped, winner re-rendered full)" : "full signal") + " (raw+base+gentle+need-gated mono/loud/width-preserving+random) vs raw+gain+ceiling baseline, candidate " + (best.idx + 1) + "/8, objective " + best.objective.toFixed(3) + " vs baseline " + baselineObjective.toFixed(3) + ", scored vs effective target " + effTarget.toFixed(2) + " LUFS (strength " + strength + ")" + (restoreDb > 0 ? ", exact-TP loudness restoration +" + restoreDb.toFixed(2) + "dB (proxy margin recovered, ceiling-" + TP_MARGIN_DB.toFixed(2) + " exact bound held, objective is delivered signal)" : "") + ", Tier3 width side/mid " + (before.sideMidRatio == null ? "n/a" : before.sideMidRatio.toFixed(3)) + " -> " + (after.sideMidRatio == null ? "n/a" : after.sideMidRatio.toFixed(3)) }
    ];
    moves.forEach(function (m) { if (m.evidence) return; m.evidence = { value: m.delta, bound: ceilingDb,
      margin: ceilingDb - after.truePeakDb, firstFailure: null, seed: opts.seed == null ? 1337 : opts.seed,
      spectrum: after.bands ? after.bands.map(function (b) { return b.db; }) : [],
      metamorphic: "candidate-vs-baseline objective", coverage: "full-signal",
      sensitivity: "not measured", taxonomy: m.stage }; });
    moves.push({ stage: "translation-guard", delta: (after.monoLossDb || 0) - (before.monoLossDb || 0),
      reason: "Tier1 guard after width/M/S/reverb; mono loss " + (before.monoLossDb || 0).toFixed(2) + " -> " + (after.monoLossDb || 0).toFixed(2) + " dB; harmonic-bass ratio is declared device model, dither once at export only",
      evidence: { value: after.monoLossDb, bound: -3, margin: (after.monoLossDb || 0) + 3, firstFailure: null,
        seed: opts.seed == null ? 1337 : opts.seed, spectrum: [], metamorphic: "antiphase probe",
        coverage: "full-signal", sensitivity: "strength", taxonomy: "translation" } });
    evidenceMoves(before, after).forEach(function (m) { moves.push(m); });
    if(!(await tick(1))) return null;
    return { L: best.out[0], R: best.out[1], before: before, after: after, moves: moves,
      params: p, objective: best.objective, baselineObjective: baselineObjective,
      latencySamples: p.driveDb > 0.01 ? 0.5 : 0,
      trimDb: before.lufs - after.lufs };
  }
  async function autoMixStemsAsync(stems, sr, opts) {
    opts = opts || {}; var tick = makeYielder(opts);
    function sub(f0,f1){return {budgetMs:opts.budgetMs,isCancelled:opts.isCancelled,onProgress:function(f){tick(f0+(f1-f0)*f);}};}
    if (!stems || !stems.length) return { L: new Float64Array(0), R: new Float64Array(0),
      before: null, after: null, moves: [{ stage: "empty", delta: 0, reason: "no stems: empty mix, nothing invented" }],
      stemGainsDb: {}, maskingReductionDb: 0, objective: 0, baselineObjective: 0, trimDb: 0 };
    var mixStrength = opts.strength == null ? 1 : clamp(opts.strength, 0, 1);
    if (opts.bypass || mixStrength === 0) {
      var bn = Math.max.apply(null, stems.map(function (s) { return s.L.length; }));
      var bL = new Float64Array(bn), bR = new Float64Array(bn);
      stems.forEach(function (st) { for (var i = 0; i < bn; i++) {
        bL[i] += sanitize(st.L[i]); bR[i] += sanitize((st.R || st.L)[i]); } });
      var ban = await autoAnalyseAsync(bL, bR, sr, sub(0.02,0.2));
      return { L: bL, R: bR, before: ban, after: ban,
        moves: [{ stage: "bypass", delta: 0, reason: "raw stem sum, bit-identical to summing stems" }],
        stemGainsDb: {}, maskingReductionDb: 0, objective: 0, baselineObjective: 0, trimDb: 0 };
    }
    var mPreset = AUTO_TARGETS[opts.preset] || null;
    var targetLufs = opts.targetLufs == null ? (mPreset ? mPreset.lufs : -14) : opts.targetLufs;
    var ceilingDb = opts.ceilingDb == null ? (mPreset ? mPreset.ceilingDb : -1) : opts.ceilingDb;
    var allQuiet = true;
    for (var qi = 0; qi < stems.length; qi++) { var a = await autoAnalyseAsync(stems[qi].L, stems[qi].R || stems[qi].L, sr, sub(0.02,0.1)); if(!a) return null;
      if (!(a.lufs === null || a.lufs < -70)) allQuiet = false; }

    if (allQuiet) { var qn = Math.max.apply(null, stems.map(function (s) { return s.L.length; }));
      var qL = new Float64Array(qn), qR = new Float64Array(qn);
      stems.forEach(function (st) { for (var i = 0; i < qn; i++) {
        qL[i] += sanitize(st.L[i]); qR[i] += sanitize((st.R || st.L)[i]); } });
      var qan = await autoAnalyseAsync(qL, qR, sr, sub(0.02,0.2));
      return { L: qL, R: qR, before: qan, after: qan,
        moves: [{ stage: "near-silence-gate", delta: 0, reason: "all stems below -70 LUFS: raw sum, no artefact amplification",
          evidence: { value: qan.lufs, bound: -70, margin: null, firstFailure: null, seed: opts.seed || 1337,
            spectrum: [], metamorphic: "epsilon probe", coverage: "full-signal", sensitivity: "not measured", taxonomy: "gate" } }],
        stemGainsDb: {}, maskingReductionDb: 0, objective: 0, baselineObjective: 0, trimDb: 0 }; }
    var sorted = stems.slice().sort(function (a, b) { return (b.priority || 0) - (a.priority || 0); });
    var top = sorted[0];
    var moves = [], stemGainsDb = {}, maskingReductionDb = 0;
    var n = Math.max.apply(null, stems.map(function (s) { return s.L.length; }));
    var mixL = new Float64Array(n), mixR = new Float64Array(n);
    // FxNorm-style levels, guard ordering: (1) per-stem gain toward the
    // priority-weighted target, boost capped +12 dB (quiet-stem noise is
    // never amplified past that); (2) relative priority enforcement: a
    // lower-priority stem still sitting above its allowed post-gain level
    // (top post-gain minus priority gap x 0.8 dB) is attenuated further
    // (cap 24 dB extra, strength-scaled) instead of boosting the priority
    // stem -- previously a -42 LUFS priority vocal ended 11 dB BELOW a
    // loud synth; (3) collision ducking against the GAINED priority stem
    // (previously pre-gain levels, so ducking vanished exactly when the
    // priority stem was quiet). Masking aggregate is energy-weighted over
    // all ducked stems/channels, not the max.
    var prepared = [];
    for (var pi = 0; pi < stems.length; pi++) { var st = stems[pi];
      var an = await autoAnalyseAsync(st.L, st.R || st.L, sr, sub(0.1,0.2)); if(!an) return null;
      var want = -20 + (st.priority || 0) * 0.8;
      var gDb = (an.lufs === null || an.lufs < -60) ? 0 : clamp(want - an.lufs, -12, 12) * mixStrength; // per-stem gate
      prepared.push({ st: st, an: an, want: want, gDb: gDb, post: an.lufs === null ? null : an.lufs + gDb, extraDb: 0 }); }
    var topPrep = null;
    prepared.forEach(function (pr) { if (pr.st === top) topPrep = pr; });
    if (topPrep && topPrep.post !== null && topPrep.an.lufs >= -60) {
      prepared.forEach(function (pr) {
        if (pr.st === top || pr.post === null) return;
        var allowed = topPrep.post - Math.max(0, (top.priority || 0) - (pr.st.priority || 0)) * 0.8;
        var excess = pr.post - allowed;
        if (excess > 0) { pr.extraDb = -Math.min(excess, 24) * mixStrength;
          pr.gDb += pr.extraDb; pr.post += pr.extraDb; }
      });
    }
    prepared.forEach(function (pr) {
      var g = db2lin(pr.gDb);
      pr.gL = new Float64Array(n); pr.gR = new Float64Array(n);
      for (var i = 0; i < n; i++) { pr.gL[i] = sanitize(pr.st.L[i]) * g;
        pr.gR[i] = sanitize((pr.st.R || pr.st.L)[i]) * g; }
      stemGainsDb[pr.st.name] = pr.gDb;
      moves.push({ stage: "fxnorm-level:" + pr.st.name, delta: pr.gDb,
        reason: "stem LUFS " + (pr.an.lufs === null ? "silence" : pr.an.lufs.toFixed(2)) +
          " -> priority target " + pr.want.toFixed(1) +
          (pr.extraDb ? "; relative priority attenuation " + pr.extraDb.toFixed(2) +
            " dB (masker pulled down, quiet priority stem not boosted past +12)" : "") });
    });
    var duckEnergyTot = 0, duckTotalTot = 0;
    for (var di = 0; di < prepared.length; di++) { var pr = prepared[di];
      var sL = pr.gL, sR = pr.gR;
      if (pr.st !== top) {
        var dL = spectralDuck(sL, topPrep.gL, sr, 6 * mixStrength),
            dR = spectralDuck(sR, topPrep.gR, sr, 6 * mixStrength);
        sL = dL.out; sR = dR.out;
        duckEnergyTot += dL.duckEnergy + dR.duckEnergy;
        duckTotalTot += dL.totalEnergy + dR.totalEnergy;
        moves.push({ stage: "collision-duck:" + pr.st.name, delta: -dL.reductionDb, reason: "masker energy removed in colliding bins under gained priority stem " + top.name + " (energy metric, not audibility)" });
      }
      for (var i = 0; i < n; i++) { mixL[i] += sanitize(sL[i]); mixR[i] += sanitize(sR[i]); }
      if(!(await tick(0.22))) return null;
    }
    maskingReductionDb = duckTotalTot > 0 ?
      -10 * Math.log10(Math.max(1 - duckEnergyTot / duckTotalTot, 1e-9)) : 0;
    moves.forEach(function (m) { if (!m.evidence) m.evidence = { value: m.delta, bound: ceilingDb,
      margin: null, firstFailure: null, seed: opts.seed || 1337, spectrum: [],
      metamorphic: "collision ground-truth probe", coverage: "full-signal",
      sensitivity: "not measured", taxonomy: m.stage }; });
    if(!(await tick(0.25))) return null;
    var mastered = await autoMasterAsync(mixL, mixR, sr, { targetLufs: targetLufs, ceilingDb: ceilingDb,
      seed: opts.seed, macros: opts.macros, strength: opts.strength, budgetMs: opts.budgetMs,
      isCancelled: opts.isCancelled, onProgress: function(f){ tick(0.25+0.75*f); } });
    if(!mastered) return null;
    return { L: mastered.L, R: mastered.R, before: mastered.before, after: mastered.after,
      moves: moves.concat(mastered.moves), stemGainsDb: stemGainsDb,
      maskingReductionDb: maskingReductionDb, objective: mastered.objective,
      baselineObjective: mastered.baselineObjective, trimDb: mastered.trimDb };
  }
  function spectralDuck(masker0, priority0, sr, depthDb) {
    // STFT duck masker bins where priority dominates same bin (collision).
    // Zero-pad by N on both sides and crop after: without padding the WOLA
    // norm sum(win^2) -> 0 at the first/last samples and non-uniform bin
    // modification blows up there (measured pre-master TP +17..+35 dB,
    // edge clicks 23.5 dB above programme, mix LUFS 14.6 dB short).
    var N = 2048, hop = 512, win = new Float64Array(N), i, k;
    for (i = 0; i < N; i++) win[i] = 0.5 - 0.5 * Math.cos(2 * Math.PI * i / N);
    var origLen = masker0.length;
    var masker = new Float64Array(origLen + 2 * N), priority = new Float64Array(origLen + 2 * N);
    for (i = 0; i < origLen; i++) { masker[N + i] = sanitize(masker0[i]);
      priority[N + i] = sanitize(priority0[i]); }
    var out = new Float64Array(masker.length), norm = new Float64Array(masker.length);
    var duckEnergy = 0, totalEnergy = 0;
    for (var s = 0; s + N <= masker.length; s += hop) {
      var mr = new Float64Array(N), mi = new Float64Array(N), pr = new Float64Array(N), pi = new Float64Array(N);
      for (i = 0; i < N; i++) { mr[i] = sanitize(masker[s + i]) * win[i]; pr[i] = sanitize(priority[s + i]) * win[i]; }
      fft(mr, mi, false); fft(pr, pi, false);
      for (k = 0; k < N; k++) {
        var mm = Math.hypot(mr[k], mi[k]), pm = Math.hypot(pr[k], pi[k]);
        totalEnergy += mm * mm;
        if (pm > mm * 0.5 && mm > 1e-9) { var g = db2lin(-depthDb * clamp(pm / (pm + mm), 0, 1));
          duckEnergy += mm * mm * (1 - g * g); mr[k] *= g; mi[k] *= g; }
      }
      fft(mr, mi, true);
      for (i = 0; i < N; i++) { out[s + i] += mr[i] * win[i]; norm[s + i] += win[i] * win[i]; }
    }
    // norm floor relative to interior COLA level: never divide by a
    // near-zero norm (dry fallback), even in the padded region.
    var normMax = 0; for (i = 0; i < norm.length; i++) if (norm[i] > normMax) normMax = norm[i];
    var cropped = new Float64Array(origLen);
    for (i = 0; i < origLen; i++) { var j = N + i;
      cropped[i] = norm[j] > 0.25 * normMax ? out[j] / norm[j] : sanitize(masker[j]); }
    return { out: cropped, duckEnergy: duckEnergy, totalEnergy: totalEnergy,
      reductionDb: totalEnergy > 0 ? -10 * Math.log10(Math.max(1 - duckEnergy / totalEnergy, 1e-9)) : 0 };
  }
  function autoMixStems(stems, sr, opts) {
    opts = opts || {};
    if (!stems || !stems.length) return { L: new Float64Array(0), R: new Float64Array(0),
      before: null, after: null, moves: [{ stage: "empty", delta: 0, reason: "no stems: empty mix, nothing invented" }],
      stemGainsDb: {}, maskingReductionDb: 0, objective: 0, baselineObjective: 0, trimDb: 0 };
    var mixStrength = opts.strength == null ? 1 : clamp(opts.strength, 0, 1);
    if (opts.bypass || mixStrength === 0) {
      var bn = Math.max.apply(null, stems.map(function (s) { return s.L.length; }));
      var bL = new Float64Array(bn), bR = new Float64Array(bn);
      stems.forEach(function (st) { for (var i = 0; i < bn; i++) {
        bL[i] += sanitize(st.L[i]); bR[i] += sanitize((st.R || st.L)[i]); } });
      var ban = autoAnalyse(bL, bR, sr);
      return { L: bL, R: bR, before: ban, after: ban,
        moves: [{ stage: "bypass", delta: 0, reason: "raw stem sum, bit-identical to summing stems" }],
        stemGainsDb: {}, maskingReductionDb: 0, objective: 0, baselineObjective: 0, trimDb: 0 };
    }
    var mPreset = AUTO_TARGETS[opts.preset] || null;
    var targetLufs = opts.targetLufs == null ? (mPreset ? mPreset.lufs : -14) : opts.targetLufs;
    var ceilingDb = opts.ceilingDb == null ? (mPreset ? mPreset.ceilingDb : -1) : opts.ceilingDb;
    var allQuiet = stems.every(function (st) { var a = autoAnalyse(st.L, st.R || st.L, sr, true);
      return a.lufs === null || a.lufs < -70; });
    if (allQuiet) { var qn = Math.max.apply(null, stems.map(function (s) { return s.L.length; }));
      var qL = new Float64Array(qn), qR = new Float64Array(qn);
      stems.forEach(function (st) { for (var i = 0; i < qn; i++) {
        qL[i] += sanitize(st.L[i]); qR[i] += sanitize((st.R || st.L)[i]); } });
      var qan = autoAnalyse(qL, qR, sr);
      return { L: qL, R: qR, before: qan, after: qan,
        moves: [{ stage: "near-silence-gate", delta: 0, reason: "all stems below -70 LUFS: raw sum, no artefact amplification",
          evidence: { value: qan.lufs, bound: -70, margin: null, firstFailure: null, seed: opts.seed || 1337,
            spectrum: [], metamorphic: "epsilon probe", coverage: "full-signal", sensitivity: "not measured", taxonomy: "gate" } }],
        stemGainsDb: {}, maskingReductionDb: 0, objective: 0, baselineObjective: 0, trimDb: 0 }; }
    var sorted = stems.slice().sort(function (a, b) { return (b.priority || 0) - (a.priority || 0); });
    var top = sorted[0];
    var moves = [], stemGainsDb = {}, maskingReductionDb = 0;
    var n = Math.max.apply(null, stems.map(function (s) { return s.L.length; }));
    var mixL = new Float64Array(n), mixR = new Float64Array(n);
    // FxNorm-style levels, guard ordering: (1) per-stem gain toward the
    // priority-weighted target, boost capped +12 dB (quiet-stem noise is
    // never amplified past that); (2) relative priority enforcement: a
    // lower-priority stem still sitting above its allowed post-gain level
    // (top post-gain minus priority gap x 0.8 dB) is attenuated further
    // (cap 24 dB extra, strength-scaled) instead of boosting the priority
    // stem -- previously a -42 LUFS priority vocal ended 11 dB BELOW a
    // loud synth; (3) collision ducking against the GAINED priority stem
    // (previously pre-gain levels, so ducking vanished exactly when the
    // priority stem was quiet). Masking aggregate is energy-weighted over
    // all ducked stems/channels, not the max.
    var prepared = stems.map(function (st) {
      var an = autoAnalyse(st.L, st.R || st.L, sr);
      var want = -20 + (st.priority || 0) * 0.8;
      var gDb = (an.lufs === null || an.lufs < -60) ? 0 : clamp(want - an.lufs, -12, 12) * mixStrength; // per-stem gate
      return { st: st, an: an, want: want, gDb: gDb,
        post: an.lufs === null ? null : an.lufs + gDb, extraDb: 0 };
    });
    var topPrep = null;
    prepared.forEach(function (pr) { if (pr.st === top) topPrep = pr; });
    if (topPrep && topPrep.post !== null && topPrep.an.lufs >= -60) {
      prepared.forEach(function (pr) {
        if (pr.st === top || pr.post === null) return;
        var allowed = topPrep.post - Math.max(0, (top.priority || 0) - (pr.st.priority || 0)) * 0.8;
        var excess = pr.post - allowed;
        if (excess > 0) { pr.extraDb = -Math.min(excess, 24) * mixStrength;
          pr.gDb += pr.extraDb; pr.post += pr.extraDb; }
      });
    }
    prepared.forEach(function (pr) {
      var g = db2lin(pr.gDb);
      pr.gL = new Float64Array(n); pr.gR = new Float64Array(n);
      for (var i = 0; i < n; i++) { pr.gL[i] = sanitize(pr.st.L[i]) * g;
        pr.gR[i] = sanitize((pr.st.R || pr.st.L)[i]) * g; }
      stemGainsDb[pr.st.name] = pr.gDb;
      moves.push({ stage: "fxnorm-level:" + pr.st.name, delta: pr.gDb,
        reason: "stem LUFS " + (pr.an.lufs === null ? "silence" : pr.an.lufs.toFixed(2)) +
          " -> priority target " + pr.want.toFixed(1) +
          (pr.extraDb ? "; relative priority attenuation " + pr.extraDb.toFixed(2) +
            " dB (masker pulled down, quiet priority stem not boosted past +12)" : "") });
    });
    var duckEnergyTot = 0, duckTotalTot = 0;
    prepared.forEach(function (pr) {
      var sL = pr.gL, sR = pr.gR;
      if (pr.st !== top) {
        var dL = spectralDuck(sL, topPrep.gL, sr, 6 * mixStrength),
            dR = spectralDuck(sR, topPrep.gR, sr, 6 * mixStrength);
        sL = dL.out; sR = dR.out;
        duckEnergyTot += dL.duckEnergy + dR.duckEnergy;
        duckTotalTot += dL.totalEnergy + dR.totalEnergy;
        moves.push({ stage: "collision-duck:" + pr.st.name, delta: -dL.reductionDb, reason: "masker energy removed in colliding bins under gained priority stem " + top.name + " (energy metric, not audibility)" });
      }
      for (var i = 0; i < n; i++) { mixL[i] += sanitize(sL[i]); mixR[i] += sanitize(sR[i]); }
    });
    maskingReductionDb = duckTotalTot > 0 ?
      -10 * Math.log10(Math.max(1 - duckEnergyTot / duckTotalTot, 1e-9)) : 0;
    moves.forEach(function (m) { if (!m.evidence) m.evidence = { value: m.delta, bound: ceilingDb,
      margin: null, firstFailure: null, seed: opts.seed || 1337, spectrum: [],
      metamorphic: "collision ground-truth probe", coverage: "full-signal",
      sensitivity: "not measured", taxonomy: m.stage }; });
    var mastered = autoMaster(mixL, mixR, sr, { targetLufs: targetLufs, ceilingDb: ceilingDb,
      seed: opts.seed, macros: opts.macros, strength: opts.strength });
    return { L: mastered.L, R: mastered.R, before: mastered.before, after: mastered.after,
      moves: moves.concat(mastered.moves), stemGainsDb: stemGainsDb,
      maskingReductionDb: maskingReductionDb, objective: mastered.objective,
      baselineObjective: mastered.baselineObjective, trimDb: mastered.trimDb };
  }
  /* ---------- lock-free SPSC ring (RT transport) ----------
     Single-producer/single-consumer, power-of-two frames, monotonic
     sequence counters in a header (Int32[0]=writeSeq, [1]=readSeq,
     rest reserved). Available = unsigned (writeSeq-readSeq), so full
     (==capacity) and empty (==0) are distinct and counters wrap safely.
     SharedArrayBuffer path uses Atomics load/store (seq-cst) for
     cross-thread producer/consumer; the ArrayBuffer fallback has
     identical single-thread semantics and is mandatory where SAB is
     unavailable (e.g. GitHub Pages without COOP/COEP) -- it is NOT
     cross-thread safe and says so via isShared=false. write/read are
     allocation-free, bounded by frames requested, never overwrite
     unread frames, sanitise NaN/Inf to 0 and flush |x|<1e-30.
     Fixed latency 0; latencySamples() = frames currently buffered
     (queueing delay, measured -- not a fixed PDC figure). */
  var SPSC_HEADER_INTS = 8, SPSC_HEADER_BYTES = 32;
  function spscRingFromBuffer(buffer, opts) {
    opts = opts || {};
    var channels = opts.channels === 1 ? 1 : 2;
    var cap = 16;
    while (cap < (opts.capacityFrames || 1024) && cap < 1048576) cap <<= 1;
    if (!buffer || buffer.byteLength < SPSC_HEADER_BYTES + cap * channels * 4)
      throw new Error("spscRingFromBuffer: buffer too small for capacity/channels");
    var shared = typeof SharedArrayBuffer !== "undefined" && buffer instanceof SharedArrayBuffer;
    var hdr = new Int32Array(buffer, 0, SPSC_HEADER_INTS);
    if (hdr[2] !== 0 && (hdr[2] !== cap || hdr[3] !== channels))
      throw new Error("spscRingFromBuffer: capacity/channels mismatch with header");
    if (hdr[2] === 0) { hdr[2] = cap; hdr[3] = channels; } // first endpoint stamps
    var data = new Float32Array(buffer, SPSC_HEADER_BYTES, cap * channels);
    var mask = cap - 1;
    function loadSeq(i) { return shared ? Atomics.load(hdr, i) : hdr[i]; }
    function storeSeq(i, v) { if (shared) Atomics.store(hdr, i, v); else hdr[i] = v; }
    function available() { return (loadSeq(0) - loadSeq(1)) >>> 0; }
    function write(L, R, frames) {
      var want = frames == null ? L.length : (isFinite(frames) ? Math.max(0, Math.floor(frames)) : 0);
      if (want > L.length) want = L.length;
      if (channels === 2 && R && want > R.length) want = R.length;
      var w = loadSeq(0), free = cap - ((w - loadSeq(1)) >>> 0);
      var n = want < free ? want : free;
      if (n < 0) n = 0;
      for (var i = 0; i < n; i++) {
        var pos = ((w + i) & mask) * channels;
        var l = sanitize(L[i]);
        data[pos] = Math.abs(l) < 1e-30 ? 0 : l;
        if (channels === 2) {
          var r = sanitize(R ? R[i] : L[i]);
          data[pos + 1] = Math.abs(r) < 1e-30 ? 0 : r;
        }
      }
      if (n > 0) storeSeq(0, (w + n) | 0);
      return n;
    }
    function read(outL, outR, frames) {
      var want = frames == null ? outL.length : (isFinite(frames) ? Math.max(0, Math.floor(frames)) : 0);
      if (want > outL.length) want = outL.length;
      if (channels === 2 && outR && want > outR.length) want = outR.length;
      var r = loadSeq(1), avail = (loadSeq(0) - r) >>> 0;
      var n = want < avail ? want : avail;
      if (n < 0) n = 0;
      for (var i = 0; i < n; i++) {
        var pos = ((r + i) & mask) * channels;
        outL[i] = data[pos];
        if (channels === 2 && outR) outR[i] = data[pos + 1];
      }
      if (n > 0) storeSeq(1, (r + n) | 0);
      return n;
    }
    return {
      buffer: buffer, capacityFrames: cap, channels: channels, isShared: shared,
      fixedLatencySamples: 0,
      write: write, read: read, available: available,
      free: function () { return cap - available(); },
      latencySamples: available,
      writeSequence: function () { return loadSeq(0) >>> 0; },
      readSequence: function () { return loadSeq(1) >>> 0; }
    };
  }
  function createSpscRing(opts) {
    opts = opts || {};
    var channels = opts.channels === 1 ? 1 : 2;
    var cap = 16;
    while (cap < (opts.capacityFrames || 1024) && cap < 1048576) cap <<= 1;
    var bytes = SPSC_HEADER_BYTES + cap * channels * 4;
    var buffer = (opts.shared !== false && typeof SharedArrayBuffer !== "undefined")
      ? new SharedArrayBuffer(bytes) : new ArrayBuffer(bytes);
    var ring = spscRingFromBuffer(buffer, { capacityFrames: cap, channels: channels });
    var hdr = new Int32Array(buffer, 0, SPSC_HEADER_INTS);
    hdr[2] = cap; hdr[3] = channels;
    return ring;
  }

  /* ---------- realtime auto controller ----------
     RT contract: processBlock(L,R,outL,outR) is the audio-thread entry:
     caller-owned preallocated outputs (Float64Array for bit-identical
     bypass), reused state object (retained references mutate -- copy
     fields you keep), zero allocation, bounded loops, no locks/IO,
     flush |x|<1e-30, exact latency 0 samples, or 0.5 samples when
     warmth > 0.01 (ADAA1 tanh interval average, Contract 3.12; dry
     path half-sample aligned (x+prev)/2 before blending, declared in
     state.latencySamples and api.latencySamples). Whole-current-block
     ceiling gain; block-quantum arrival is inherent, not added PDC.
     Blocks over maxBlockSize, cross-aliased outputs, fail closed:
     frames=0, state.error set, outputs untouched. Empty block is a
     no-op preserving ceiling context. In-place L===outL/R===outR safe.
     pushBlock is a labelled non-RT convenience wrapper allocating
     fresh output copies with the same values. prepare()/setMacros()
     are control-thread (may allocate); modal banks are preconstructed
     here, never inside processBlock, space wet slews click-free. */
  function createAutoController(opts) {
    opts = opts || {};
    var sr = opts.sr || 48000;
    var targetLufs = isFinite(opts.targetLufs) ? opts.targetLufs : -14;
    var ceilingDb = isFinite(opts.ceilingDb) ? opts.ceilingDb : -1;
    var macros = opts.macros || {};
    var maxBlockSize = Math.max(16, Math.min(65536, opts.maxBlockSize || 8192));
    var gainDb = 0, fold = 0, foldState = 0, lpSide = 0, lpAirL = 0, lpAirR = 0, envFast = 0, envSlow = 0;
    var prevL = new Float64Array(16), prevR = new Float64Array(16), ceilGainPrev = 1;
    var aLp = 1 - Math.exp(-2 * Math.PI * 120 / sr);
    var aAir = 1 - Math.exp(-2 * Math.PI * 8000 / sr);
    var ceilLin = db2lin(ceilingDb - 4.0); // declared margin incl. estimator error, measured
    // precomputed 3-phase x 24-tap windowed-sinc ceiling kernel (no per-tap trig)
    var kernel = new Float64Array(72);
    for (var ph = 1; ph < 4; ph++) for (var k = -11; k <= 12; k++) {
      var d = ph / 4 - k;
      kernel[(ph - 1) * 24 + (k + 11)] = (Math.abs(d) < 1e-9 ? 1 : Math.sin(Math.PI * d) / (Math.PI * d)) *
        (0.5 + 0.5 * Math.cos(Math.PI * d / 12));
    }
    function spaceTarget() {
      var sp = sanitize(macros.space);
      return sp > 0.01 ? clamp(sp, 0, 1) * 0.25 : 0;
    }
    var mbL = createModalBank({ sr: sr, f0: 110, t60: 1.2, wet: 0, strike: 0.5 });
    var mbR = createModalBank({ sr: sr, f0: 110, t60: 1.2, wet: 0, strike: 0.5 });
    // ADAA1 warmth saturation preconstructed (control thread); step()
    // runs every sample so state stays warm across warmth toggles.
    var adaaL = createAdaaTanh({ k: 1 }), adaaR = createAdaaTanh({ k: 1 });
    var prevOl = 0, prevOrr = 0; // dry half-sample alignment history
    var spaceWet = spaceTarget();
    var pushL = new Float64Array(maxBlockSize), pushR = new Float64Array(maxBlockSize);
    var state = { gainDb: 0, fold: 0, foldState: 0, latencySamples: 0, rmsDb: -200,
      subCorrelation: null, analysisRateHz: 0, frames: 0, error: null };
    function blockPeak(x, prev, n) {
      var peak = 0;
      for (var j = 0; j < n; j++) {
        var a = Math.abs(x[j]); if (a > peak) peak = a;
        for (var p = 0; p < 3; p++) {
          var acc = 0, base = p * 24;
          for (var kk = -11; kk <= 12; kk++) {
            var idx = j + kk;
            var xv = idx < 0 ? prev[16 + idx] : (idx >= n ? x[n - 1] : x[idx]);
            acc += xv * kernel[base + kk + 11];
          }
          if (Math.abs(acc) > peak) peak = Math.abs(acc);
        }
      }
      return peak;
    }
    function overlaps(a, b) {
      if (!a.buffer || !b.buffer) return a === b;
      return a.buffer === b.buffer &&
        a.byteOffset < b.byteOffset + b.byteLength &&
        b.byteOffset < a.byteOffset + a.byteLength;
    }
    function sameStart(a, b) {
      return a.buffer && b.buffer && a.buffer === b.buffer && a.byteOffset === b.byteOffset;
    }
    function processBlock(L, R, outL, outR) {
      R = R || L;
      state.error = null;
      state.analysisRateHz = sr / Math.max(L.length, 1);
      if (L.length > maxBlockSize || R.length > maxBlockSize) {
        state.frames = 0; state.error = "block-too-large"; return state;
      }
      var n = Math.min(L.length, R.length, outL.length, outR.length);
      state.frames = n;
      if (n === 0) return state;
      if (overlaps(outL, outR) ||
          (overlaps(outL, L) && !sameStart(outL, L)) ||
          (overlaps(outR, R) && !sameStart(outR, R)) ||
          (overlaps(outL, R) && !(sameStart(outL, L) && sameStart(R, L))) ||
          (overlaps(outR, L) && !(sameStart(outR, R) && sameStart(L, R)))) {
        state.frames = 0; state.error = "alias"; return state;
      }
      if (opts.bypass) {
        for (var b = 0; b < n; b++) { outL[b] = L[b]; outR[b] = R[b]; }
        state.gainDb = 0; state.fold = 0; state.foldState = 0;
        state.latencySamples = 0;
        state.rmsDb = -200; state.subCorrelation = null;
        return state;
      }
      var ss = 0, sll = 0, srr = 0, slr = 0, lpL = 0, lpR = 0;
      for (var i = 0; i < n; i++) { var l0 = sanitize(L[i]), r0 = sanitize(R[i]);
        ss += (l0 * l0 + r0 * r0) / 2; lpL += aLp * (l0 - lpL); lpR += aLp * (r0 - lpR);
        sll += lpL * lpL; srr += lpR * lpR; slr += lpL * lpR; }
      var rmsDb = 10 * Math.log10(ss / n + 1e-20);
      var subCorr = (sll > 1e-16 && srr > 1e-16) ? clamp(slr / Math.sqrt(sll * srr), -1, 1) : null;
      if (ss > 1e-16) {
        var want = clamp(targetLufs + 3 - rmsDb, -12, 18);
        var maxStep = 6 * n / sr;
        gainDb += clamp(want - gainDb, -maxStep, maxStep);
      }
      if (subCorr !== null) {
        if (foldState === 0 && subCorr < 0.2) foldState = 1;
        else if (foldState === 1 && subCorr > 0.5) foldState = 0;
      }
      fold += (foldState - fold) * Math.min(1, 10 * n / sr);
      var g = db2lin(gainDb);
      var warmth = sanitize(macros.warmth), air = sanitize(macros.air), punch = sanitize(macros.punch);
      adaaL.setK(1 + warmth * 2); adaaR.setK(1 + warmth * 2);
      state.latencySamples = warmth > 0.01 ? 0.5 : 0;
      for (i = 0; i < n; i++) {
        var li = sanitize(L[i]), ri = sanitize(R[i]);
        var mid = (li + ri) / 2, side = (li - ri) / 2;
        lpSide += aLp * (side - lpSide);
        if (Math.abs(lpSide) < 1e-30) lpSide = 0;
        var sd = side - lpSide * fold;
        var ol = (mid + sd) * g, orr = (mid - sd) * g;
        var satL = adaaL.step(ol), satR = adaaR.step(orr);
        if (warmth > 0.01) { var dryL = (ol + prevOl) / 2, dryR = (orr + prevOrr) / 2;
          ol = dryL + (satL - dryL) * warmth * 0.3;
          orr = dryR + (satR - dryR) * warmth * 0.3; }
        prevOl = (mid + sd) * g; prevOrr = (mid - sd) * g;
        if (air > 0.01) { lpAirL += aAir * (ol - lpAirL); lpAirR += aAir * (orr - lpAirR);
          if (Math.abs(lpAirL) < 1e-30) lpAirL = 0;
          if (Math.abs(lpAirR) < 1e-30) lpAirR = 0;
          ol += (ol - lpAirL) * air * 0.5; orr += (orr - lpAirR) * air * 0.5; }
        if (punch > 0.01) { var pa = Math.max(Math.abs(ol), Math.abs(orr));
          envFast += (pa - envFast) * 0.1; envSlow += (pa - envSlow) * 0.001;
          if (envFast < 1e-30) envFast = 0;
          if (envSlow < 1e-30) envSlow = 0;
          var pg = db2lin(clamp((lin2db(Math.max(envFast, 1e-9)) - lin2db(Math.max(envSlow, 1e-9))) / 6, -1, 1) * punch * 3);
          ol *= pg; orr *= pg; }
        outL[i] = Math.abs(ol) < 1e-30 ? 0 : ol;
        outR[i] = Math.abs(orr) < 1e-30 ? 0 : orr;
      }
      var target = spaceTarget();
      spaceWet += (target - spaceWet) * Math.min(1, 10 * n / sr);
      if (Math.abs(spaceWet) < 1e-30) spaceWet = 0;
      if (spaceWet > 0.0001) {
        mbL.setWet(spaceWet); mbR.setWet(spaceWet);
        mbL.processInto(outL, outL, n);
        mbR.processInto(outR, outR, n);
      }
      var peak = blockPeak(outL, prevL, n);
      var peakR = blockPeak(outR, prevR, n);
      if (peakR > peak) peak = peakR;
      var cg = peak > ceilLin ? ceilLin / peak : 1;
      for (i = 0; i < n; i++) {
        var gg = Math.min(cg, ceilGainPrev + (cg - ceilGainPrev) * (i + 1) / n);
        var vl = outL[i] * gg, vr = outR[i] * gg;
        outL[i] = Math.abs(vl) < 1e-30 ? 0 : vl;
        outR[i] = Math.abs(vr) < 1e-30 ? 0 : vr;
      }
      ceilGainPrev = cg;
      if (n >= 16) {
        for (i = 0; i < 16; i++) { prevL[i] = outL[n - 16 + i]; prevR[i] = outR[n - 16 + i]; }
      } else {
        for (i = 0; i < 16 - n; i++) { prevL[i] = prevL[i + n]; prevR[i] = prevR[i + n]; }
        for (i = 0; i < n; i++) { prevL[16 - n + i] = outL[i]; prevR[16 - n + i] = outR[i]; }
      }
      state.gainDb = gainDb; state.fold = fold; state.foldState = foldState;
      state.rmsDb = rmsDb; state.subCorrelation = subCorr;
      return state;
    }
    var api = {
      get latencySamples() { return sanitize(macros.warmth) > 0.01 ? 0.5 : 0; },
      maxBlockSize: maxBlockSize,
      setMacros: function (m) { macros = m || {}; },
      prepare: function (newMax) {
        maxBlockSize = Math.max(16, Math.min(65536, newMax || 8192));
        pushL = new Float64Array(maxBlockSize); pushR = new Float64Array(maxBlockSize);
        api.maxBlockSize = maxBlockSize;
        return maxBlockSize;
      },
      processBlock: processBlock,
      pushBlock: function (L, R) { // non-RT convenience: allocates fresh copies
        R = R || L;
        if (L.length > maxBlockSize) api.prepare(L.length);
        var s = processBlock(L, R, pushL, pushR);
        var n = s.frames;
        return { L: Float64Array.from(pushL.subarray(0, n)),
          R: Float64Array.from(pushR.subarray(0, n)),
          state: { gainDb: s.gainDb, fold: s.fold, foldState: s.foldState,
            latencySamples: s.latencySamples, rmsDb: s.rmsDb, subCorrelation: s.subCorrelation,
            analysisRateHz: s.analysisRateHz, frames: n, error: s.error } };
      }
    };
    return api;
  }

  /* ---------- fast polyphase true-peak (upload-freeze fix round 2) ----------
     4x polyphase windowed-sinc, radius 16 (16 taps/phase, 3 intersample
     phases = 48 mult/sample/channel vs 2688 for radius-192 8-phase:
     ~56x fewer multiplies before pruning). Intervals whose endpoint
     max <= 0.45*samplePeak are pruned (declared heuristic; accuracy vs
     radius-192 estimator is oracle-tested on sine/noise/square/edge
     fixtures in tests/upload-chunk.test.mjs and the measured worst
     under-read is covered by FAST_TP_MARGIN_DB when used for ceiling
     decisions). Exact radius-192 remains for final export enforcement. */
  var FAST_TP_R = 16, FAST_TP_MARGIN_DB = 1.0;
  var FAST_TP_KERNELS = [];
  (function () {
    for (var p = 1; p < 4; p++) {
      var w = new Float64Array(2 * FAST_TP_R), sum = 0, j, d, sv;
      for (j = 0; j < 2 * FAST_TP_R; j++) {
        d = p / 4 - (j - FAST_TP_R + 1);
        sv = Math.sin(Math.PI * d) / (Math.PI * d);
        w[j] = sv * (0.5 + 0.5 * Math.cos(Math.PI * d / FAST_TP_R));
        sum += w[j];
      }
      for (j = 0; j < 2 * FAST_TP_R; j++) w[j] /= sum;
      FAST_TP_KERNELS.push(w);
    }
  })();
  function* fastTpScan(channels) {
    var peak = 0, i;
    var chans = channels.map(function (x) {
      var clean = x, dirty = false;
      for (i = 0; i < x.length; i++) if (!isFinite(x[i])) { dirty = true; break; }
      if (dirty) clean = Float64Array.from(x, sanitize);
      for (i = 0; i < clean.length; i++) { var a = Math.abs(clean[i]); if (a > peak) peak = a; }
      return clean;
    });
    if (peak === 0) return 0;
    var thresh = peak * 0.45, total = 0, done = 0;
    chans.forEach(function (c) { total += Math.max(0, c.length - 1); });
    for (var ci = 0; ci < chans.length; ci++) {
      var ch = chans[ci], n = ch.length;
      for (i = 0; i < n - 1; i++) {
        if ((i & 16383) === 16383) { done += 16384; yield { done: Math.min(done, total), total: total }; }
        var e0 = Math.abs(ch[i]), e1 = Math.abs(ch[i + 1]);
        if (e0 <= thresh && e1 <= thresh) continue;
        var lo = i - FAST_TP_R + 1;
        for (var ph = 0; ph < 3; ph++) {
          var w = FAST_TP_KERNELS[ph], v = 0;
          for (var j = 0; j < 2 * FAST_TP_R; j++) {
            var idx = lo + j;
            if (idx >= 0 && idx < n) v += ch[idx] * w[j];
          }
          var av = Math.abs(v); if (av > peak) peak = av;
        }
      }
      yield { done: Math.min(total, done + n), total: total };
    }
    return peak;
  }
  function truePeakFastLin(channels) {
    var g = fastTpScan(channels), r = g.next();
    while (!r.done) r = g.next();
    return r.value;
  }
  async function truePeakFastLinAsync(channels, opts) {
    opts = opts || {};
    var budget = opts.budgetMs || 12, g = fastTpScan(channels), r = g.next(), t0 = Date.now();
    while (!r.done) {
      if (opts.onProgress && r.value && r.value.total) opts.onProgress(r.value.done / r.value.total);
      if (opts.isCancelled && opts.isCancelled()) return null;
      if (Date.now() - t0 >= budget) {
        await new Promise(function (res) { setTimeout(res, 0); });
        t0 = Date.now();
      }
      r = g.next();
    }
    if (opts.onProgress) opts.onProgress(1);
    return r.value;
  }


  /* ---------- chunked async analysis (upload-freeze fix 2026-12-15) ----------
     Same measurements as the workstation page analyze(): stats, K-weighted
     gated LUFS exact BS.1770, noise floor, 24-band spectral deviation.
     Every heavy pass is sliced and yields to the event loop whenever a
     slice exceeds budgetMs (default 12 ms), reporting monotonic progress
     and honouring cancellation, so uploading a full track never freezes
     the UI. True peak: opts.tpLin may supply a pre-measured value (the
     page uses native 4x OfflineAudioContext resampling, labelled); else
     the exact sinc estimator runs chunked via truePeakLinAsync.
     Returns null when cancelled. */
  var BAND_CENTERS_Q = [];
  for (var bci = 0; bci < 24; bci++) BAND_CENTERS_Q.push(30 * Math.pow(16000 / 30, bci / 23));
  function biquadCoeffsQ(type, f, q, gainDb, sr) {
    var A = Math.pow(10, gainDb / 40), w = 2 * Math.PI * f / sr;
    var al = Math.sin(w) / (2 * q), cw = Math.cos(w), b0, b1, b2, a0, a1, a2;
    if (type === "highshelf") { var ss = 2 * Math.sqrt(A) * al;
      b0 = A * ((A + 1) + (A - 1) * cw + ss); b1 = -2 * A * ((A - 1) + (A + 1) * cw); b2 = A * ((A + 1) + (A - 1) * cw - ss);
      a0 = (A + 1) - (A - 1) * cw + ss; a1 = 2 * ((A - 1) - (A + 1) * cw); a2 = (A + 1) - (A - 1) * cw - ss; }
    else { b0 = (1 + cw) / 2; b1 = -(1 + cw); b2 = (1 + cw) / 2; a0 = 1 + al; a1 = -2 * cw; a2 = 1 - al; }
    return [b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0];
  }
  async function analyzeAsync(L, R, sr, opts) {
    opts = opts || {};
    var budget = opts.budgetMs || 12, quick = !!opts.quick;
    var lastYield = Date.now(), frac = 0;
    async function tick(f) {
      if (f > frac) frac = f;
      if (opts.onProgress) opts.onProgress(Math.min(1, frac));
      if (opts.isCancelled && opts.isCancelled()) return false;
      if (Date.now() - lastYield >= budget) {
        await new Promise(function (res) { setTimeout(res, 0); });
        lastYield = Date.now();
        if (opts.isCancelled && opts.isCancelled()) return false;
      }
      return true;
    }
    var n = L.length, i;
    var peak = 0, sumSq = 0, sumL = 0, sumR = 0, dot = 0, sqL = 0, sqR = 0, monoSq = 0, clip = 0;
    for (i = 0; i < n; i++) {
      var l = L[i], r = R[i];
      if (Math.abs(l) > peak) peak = Math.abs(l);
      if (Math.abs(r) > peak) peak = Math.abs(r);
      sumSq += l * l + r * r; sumL += l; sumR += r; dot += l * r; sqL += l * l; sqR += r * r;
      var m = (l + r) / 2; monoSq += m * m;
      if (Math.abs(l) >= 0.999 || Math.abs(r) >= 0.999) clip++;
      if ((i & 262143) === 262143 && !(await tick(0.15 * i / Math.max(1, n)))) return null;
    }
    var rms = n ? Math.sqrt(sumSq / (2 * n)) : 0, monoRms = n ? Math.sqrt(monoSq / n) : 0;
    var hasSignal = n > 0 && peak > 0;
    var corr = (sqL > 0 && sqR > 0) ? dot / Math.sqrt(sqL * sqR) : null;
    var dc = n ? Math.max(Math.abs(sumL / n), Math.abs(sumR / n)) : 0;
    var tp;
    if (opts.tpLin != null) tp = opts.tpLin;
    else {
      tp = opts.tpExact
        ? await truePeakLinAsync([L, R], { budgetMs: budget, isCancelled: opts.isCancelled,
            onProgress: function (f) { tick(0.15 + 0.45 * f); } })
        : await truePeakFastLinAsync([L, R], { budgetMs: budget, isCancelled: opts.isCancelled,
            onProgress: function (f) { tick(0.15 + 0.45 * f); } });
      if (tp === null) return null;
    }
    if (!(await tick(0.6))) return null;
    var kw2 = bs1770Coeffs(sr), shelf = kw2.pre, hp = kw2.rlb;  // exact BS.1770
    function runBiquadChunked(x, c) {
      var y = new Float32Array(x.length), x1 = 0, x2 = 0, y1 = 0, y2 = 0;
      return (async function () {
        for (var j = 0; j < x.length; j++) {
          var v = c[0] * x[j] + c[1] * x1 + c[2] * x2 - c[3] * y1 - c[4] * y2;
          x2 = x1; x1 = x[j]; y2 = y1; y1 = v; y[j] = v;
          if ((j & 262143) === 262143 && !(await tick(0.6 + 0.1 * j / Math.max(1, x.length)))) return null;
        }
        return y;
      })();
    }
    var kL1 = await runBiquadChunked(L, shelf); if (!kL1) return null;
    var kL = await runBiquadChunked(kL1, hp); if (!kL) return null;
    var kR1 = await runBiquadChunked(R, shelf); if (!kR1) return null;
    var kR = await runBiquadChunked(kR1, hp); if (!kR) return null;
    var block = Math.floor(sr * 0.4), blocks = [];
    for (var s0 = 0; s0 + block <= n; s0 += Math.floor(block / 4)) {
      var e = 0; for (i = s0; i < s0 + block; i++) e += kL[i] * kL[i] + kR[i] * kR[i];
      blocks.push(e / block);
      if ((blocks.length & 31) === 31 && !(await tick(0.72))) return null;
    }
    if (!blocks.length) blocks = [rms * rms * 2];
    var ungated = blocks.reduce(function (a, b) { return a + b; }, 0) / blocks.length;
    var gate = ungated * Math.pow(10, -1);
    var gated = blocks.filter(function (b) { return b > gate; });
    var meanE = gated.length ? gated.reduce(function (a, b) { return a + b; }, 0) / gated.length : ungated;
    var lufs = (hasSignal && meanE > 0) ? -0.691 + 10 * Math.log10(meanE) : null;
    var wlen = Math.floor(sr * 0.1), wins = [];
    for (s0 = 0; s0 + wlen <= n; s0 += wlen) {
      var e2 = 0; for (i = s0; i < s0 + wlen; i += 4) e2 += L[i] * L[i] + R[i] * R[i];
      wins.push(Math.sqrt(e2 / (wlen / 2)));
    }
    wins.sort(function (a, b) { return a - b; });
    var noise = wins.length ? wins[Math.floor(wins.length * 0.05)] : 0;
    var medianWin = wins.length ? wins[Math.floor(wins.length / 2)] : 0;
    var noiseValid = wins.length > 0;
    var noiseDb = (noiseValid && noise > 0) ? lin2db(noise) : null;
    var hasQuiet = noiseValid && medianWin > 0 && (noise === 0 || lin2db(medianWin) - lin2db(noise) > 12);
    if (!(await tick(0.78))) return null;
    var N = 4096, maxWin = quick ? 14 : 56;
    var hop = Math.max(N, Math.floor(n / maxWin));
    var sideMag = new Float64Array(N / 2), midMag = new Float64Array(N / 2);
    var hann = new Float64Array(N);
    for (i = 0; i < N; i++) hann[i] = 0.5 - 0.5 * Math.cos(2 * Math.PI * i / (N - 1));
    var winCount = 0;
    for (s0 = 0; hasSignal && s0 + N <= n; s0 += hop) {
      var pair = [["side", sideMag], ["mid", midMag]];
      for (var pi = 0; pi < 2; pi++) {
        var re = new Float64Array(N), im = new Float64Array(N), out = pair[pi][1], isSide = pair[pi][0] === "side";
        for (i = 0; i < N; i++) { var ll = L[s0 + i], rr = R[s0 + i]; re[i] = (isSide ? (ll - rr) / 2 : (ll + rr) / 2) * hann[i]; }
        fft(re, im);
        for (var k = 0; k < N / 2; k++) out[k] += Math.sqrt(re[k] * re[k] + im[k] * im[k]);
      }
      winCount++;
      if (!(await tick(0.78 + 0.2 * winCount / maxWin))) return null;
      if (winCount >= maxWin) break;
    }
    var binHz = sr / N, midEnergy = 0;
    for (i = 0; i < N / 2; i++) midEnergy += midMag[i] * midMag[i];
    var spectralValid = hasSignal && winCount > 0 && midEnergy > 0;
    var bandDb = new Array(24).fill(null), skeleton = new Array(24).fill(null);
    var deviation = new Array(24).fill(0), corridorErr = null, harsh = null;
    var resonance = null, resFreq = null, lowSideRatio = null, tilt = null;
    if (spectralValid) {
      bandDb = BAND_CENTERS_Q.map(function (c, bi) {
        var lo = bi === 0 ? 20 : Math.sqrt(BAND_CENTERS_Q[bi - 1] * c);
        var hi = bi === 23 ? 20000 : Math.sqrt(c * BAND_CENTERS_Q[bi + 1]);
        var e3 = 0, cnt = 0;
        for (var k2 = Math.max(1, Math.floor(lo / binHz)); k2 < Math.min(N / 2, Math.ceil(hi / binHz)); k2++) { e3 += midMag[k2] * midMag[k2]; cnt++; }
        return 10 * Math.log10(Math.max(e3 / Math.max(cnt, 1), 1e-12));
      });
      var xs = BAND_CENTERS_Q.map(function (c) { return Math.log2(c / 1000); });
      var mx = xs.reduce(function (a, b) { return a + b; }, 0) / 24;
      var my = bandDb.reduce(function (a, b) { return a + b; }, 0) / 24;
      var num = 0, den = 0;
      xs.forEach(function (x, xi) { num += (x - mx) * (bandDb[xi] - my); den += (x - mx) * (x - mx); });
      var slope = clamp(den ? num / den : -3, -6, -1.5);
      skeleton = xs.map(function (x) { return my + slope * (x - mx); });
      deviation = bandDb.map(function (v, di) { return v - skeleton[di]; });
      corridorErr = Math.sqrt(deviation.reduce(function (a, d) { return a + Math.pow(Math.max(0, Math.abs(d) - 2.5), 2); }, 0) / 24);
      var harshIdx = BAND_CENTERS_Q.map(function (c, hi2) { return [c, hi2]; })
        .filter(function (cc) { return cc[0] >= 1800 && cc[0] <= 5600; })
        .map(function (cc) { return cc[1]; });
      harsh = harshIdx.reduce(function (a, hi3) { return a + deviation[hi3]; }, 0) / harshIdx.length;
      resonance = 0; resFreq = BAND_CENTERS_Q[0];
      for (i = 1; i < 23; i++) { var d2 = bandDb[i] - (bandDb[i - 1] + bandDb[i + 1]) / 2; if (d2 > resonance) { resonance = d2; resFreq = BAND_CENTERS_Q[i]; } }
      var lowSide = 0, lowTot = 0;
      for (i = 1; i < N / 2; i++) { var f = i * binHz; if (f < 130) { lowSide += sideMag[i] * sideMag[i]; lowTot += midMag[i] * midMag[i] + sideMag[i] * sideMag[i]; } }
      lowSideRatio = lowTot > 0 ? lowSide / lowTot : null;
      tilt = slope;
    }
    if (opts.onProgress) opts.onProgress(1);
    return {
      hasSignal: hasSignal, spectralValid: spectralValid, noiseValid: noiseValid,
      peakDb: hasSignal ? lin2db(peak) : null, truePeakDb: tp > 0 ? lin2db(tp) : null,
      rmsDb: rms > 0 ? lin2db(rms) : null, lufs: lufs,
      crestDb: (peak > 0 && rms > 0) ? lin2db(peak) - lin2db(rms) : null, corr: corr,
      dcDb: dc > 0 ? lin2db(dc) : null,
      monoLossDb: (monoRms > 0 && rms > 0) ? lin2db(monoRms) - lin2db(rms) : null,
      clipPct: n ? 100 * clip / n : 0,
      noiseDb: noiseDb, hasQuiet: hasQuiet, bandDb: bandDb, deviation: deviation,
      skeleton: skeleton, corridorErr: corridorErr, harshDb: harsh,
      resonanceDb: resonance, resFreq: resFreq, lowSideRatio: lowSideRatio, tiltDbOct: tilt
    };
  }

  /* ---------- bounded error/correction log (Manager 2026-12-15) ----------
     Pure + storage-injected so Node tests verify capture, bound and
     export format. Entries: {t, page, kind, context, message, stack,
     recovery}. No audio content, no file names beyond what callers pass
     as context labels; callers must not log private data. Bounded to
     max entries (default 200), oldest dropped, persisted as JSON. */
  function createErrorLog(opts) {
    opts = opts || {};
    var max = opts.max || 200, page = opts.page || "unknown";
    var storage = opts.storage || null, key = opts.key || "qleebo-error-log-v1";
    var entries = [];
    if (storage) {
      try {
        var raw = storage.getItem(key);
        if (raw) { var parsed = JSON.parse(raw); if (Array.isArray(parsed)) entries = parsed.slice(-max); }
      } catch (e) { entries = []; }
    }
    function persist() {
      if (!storage) return;
      try { storage.setItem(key, JSON.stringify(entries)); } catch (e) { /* quota: keep in-memory */ }
    }
    function trimStack(st) {
      if (!st) return "";
      return String(st).split("\n").slice(0, 6).join("\n").slice(0, 1200);
    }
    return {
      add: function (kind, context, err, recovery) {
        var msg = err && err.message ? err.message : String(err == null ? "" : err);
        var entry = {
          t: new Date().toISOString(), page: page, kind: String(kind || "error"),
          context: String(context || ""), message: msg.slice(0, 500),
          stack: trimStack(err && err.stack), recovery: String(recovery || "")
        };
        entries.push(entry);
        if (entries.length > max) entries = entries.slice(entries.length - max);
        persist();
        return entry;
      },
      list: function () { return entries.slice(); },
      clear: function () { entries = []; persist(); },
      exportText: function () {
        return entries.map(function (e) {
          return [e.t, e.page, e.kind, e.context, e.message,
            e.recovery ? "recovery: " + e.recovery : "", e.stack].filter(Boolean).join(" | ");
        }).join("\n");
      },
      exportJson: function () { return JSON.stringify(entries, null, 2); }
    };
  }


  /* ---------- clean-room plugin-class integration (2026-12-15) ----------
     Generic names only; no proprietary code/assets/presets. Lab-verified
     designs ported as pure primitives: parallel dynamic EQ + dynamic
     sidechain EQ (60/60), 10-step BPM sidechain (55/55, verifier R5),
     dual-release mastering compressor (45/45), modulated FDN space
     (51/51), evidence-carrying assistant proposals (39/39), unified
     AUTO orchestration with duck-budget arbitration (no double-duck).
     Honest scope: offline/block processing on this page, synthetic-demo
     AUTO wiring; approximations labelled where they exist (one-pole
     complementary sub split, detector equal-loudness shelf, sample-peak
     guard is NOT true-peak). Bypass/mix-0 bit-identical at declared
     latency; silence invents nothing. */
  function rbjWeb(type, freq, Q, gainDb, sr) {
    freq = clamp(freq, 10, sr * 0.45); Q = clamp(Q || 0.7071, 0.1, 24);
    var w = 2 * Math.PI * freq / sr, cw = Math.cos(w), sw = Math.sin(w);
    var al = sw / (2 * Q), A = Math.pow(10, (gainDb || 0) / 40), sq = 2 * Math.sqrt(A) * al;
    var b0, b1, b2, a0, a1, a2;
    if (type === "highpass") { b0 = (1 + cw) / 2; b1 = -(1 + cw); b2 = (1 + cw) / 2; a0 = 1 + al; a1 = -2 * cw; a2 = 1 - al; }
    else if (type === "lowpass") { b0 = (1 - cw) / 2; b1 = 1 - cw; b2 = (1 - cw) / 2; a0 = 1 + al; a1 = -2 * cw; a2 = 1 - al; }
    else if (type === "bandpass") { b0 = al; b1 = 0; b2 = -al; a0 = 1 + al; a1 = -2 * cw; a2 = 1 - al; }
    else if (type === "lowshelf") { b0 = A * ((A + 1) - (A - 1) * cw + sq); b1 = 2 * A * ((A - 1) - (A + 1) * cw); b2 = A * ((A + 1) - (A - 1) * cw - sq); a0 = (A + 1) + (A - 1) * cw + sq; a1 = -2 * ((A - 1) + (A + 1) * cw); a2 = (A + 1) + (A - 1) * cw - sq; }
    else if (type === "highshelf") { b0 = A * ((A + 1) + (A - 1) * cw + sq); b1 = -2 * A * ((A - 1) + (A + 1) * cw); b2 = A * ((A + 1) + (A - 1) * cw - sq); a0 = (A + 1) - (A - 1) * cw + sq; a1 = 2 * ((A - 1) - (A + 1) * cw); a2 = (A + 1) - (A - 1) * cw - sq; }
    else { b0 = 1 + al * A; b1 = -2 * cw; b2 = 1 - al * A; a0 = 1 + al / A; a1 = -2 * cw; a2 = 1 - al / A; } // bell
    return [b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0];
  }
  function divisionSamplesWeb(bpm, division, sr) {
    var beats = { "1/2": 2, "1/4": 1, "1/8": 0.5, "1/16": 0.25, "1/8T": 1 / 3, "1/4T": 2 / 3 }[division];
    if (!beats || !(bpm > 0)) throw new RangeError("divisionSamples: bpm>0 and known division required");
    return Math.round(beats * 60 / bpm * sr);
  }
  function delayLine(n) { // exact-latency ring; n=0 identity
    var buf = new Float64Array(Math.max(n, 1)), idx = 0;
    return { push: function (x) { if (!n) return x; var y = buf[idx]; buf[idx] = x; idx = (idx + 1) % n; return y; } };
  }
  /* Dynamic EQ core (stateful, block-wise, no per-sample allocation in
     the loop beyond caller buffers). Bands <=24. detect: band|wide|
     external; external without sidechain falls back to band detection
     (fallback flag in evidence). rangeDb signed (cut<0, boost>0). */
  function createDynamicEqWeb(sr, bands, opts) {
    opts = opts || {}; bands = bands || [];
    if (bands.length > 24) throw new RangeError("dynamicEq: max 24 bands");
    var mix = opts.mix == null ? 1 : opts.mix;
    if (!(mix >= 0 && mix <= 1)) throw new RangeError("dynamicEq: mix 0..1");
    var look = Math.max(0, Math.floor(opts.lookaheadSamples || 0));
    var dL = delayLine(look), dR = delayLine(look);
    var smooth = 1 - Math.exp(-1 / (0.005 * sr)); // 5 ms gain smoothing
    var st = bands.map(function (b) {
      if (!isFinite(b.freq) || !(b.ratio == null || b.ratio >= 1)) throw new RangeError("dynamicEq: invalid band");
      var relMs = b.releaseDivision ? divisionSamplesWeb(b.bpm || 128, b.releaseDivision, sr) / sr * 1000 : (b.releaseMs || 120);
      return { b: b, relMs: relMs,
        atkC: 1 - Math.exp(-1 / (((b.attackMs || 5) / 1000) * sr)),
        relC: 1 - Math.exp(-1 / ((relMs / 1000) * sr)),
        envDb: (b.thresholdDb == null ? -18 : b.thresholdDb) - 30,
        gainDb: b.gainDb || 0, coeffGain: null, c: null, dc: rbjWeb("bandpass", b.freq, b.Q || 1, 0, sr),
        x1: [0, 0], x2: [0, 0], y1: [0, 0], y2: [0, 0], dx1: 0, dx2: 0, dy1: 0, dy2: 0,
        peakGrDb: 0, fallback: false };
    });
    function processBlock(L, R, scL, scR) {
      var n = L.length, oL = new Float64Array(n), oR = new Float64Array(n);
      for (var i = 0; i < n; i++) {
        var dryL = dL.push(sanitize(L[i])), dryR = dR.push(sanitize(R[i]));
        var wetL = dryL, wetR = dryR;
        for (var bi = 0; bi < st.length; bi++) {
          var s = st[bi], b = s.b, thr = b.thresholdDb == null ? -18 : b.thresholdDb;
          var det;
          if (b.detect === "external" && scL) det = Math.max(Math.abs(sanitize(scL[i])), Math.abs(sanitize(scR ? scR[i] : scL[i])));
          else {
            if (b.detect === "external") s.fallback = true;
            if (b.detect === "wide") det = Math.max(Math.abs(sanitize(L[i])), Math.abs(sanitize(R[i])));
            else { var m = (sanitize(L[i]) + sanitize(R[i])) / 2;
              var dy = s.dc[0] * m + s.dc[1] * s.dx1 + s.dc[2] * s.dx2 - s.dc[3] * s.dy1 - s.dc[4] * s.dy2;
              s.dx2 = s.dx1; s.dx1 = m; s.dy2 = s.dy1; s.dy1 = dy; det = Math.abs(dy) * 2; }
          }
          var lvlDb = 20 * Math.log10(Math.max(det, 1e-9));
          s.envDb += (lvlDb > s.envDb ? s.atkC : s.relC) * (lvlDb - s.envDb);
          var knee = b.kneeDb || 0, over = s.envDb - thr, eff = 0;
          if (knee > 0 && over > -knee / 2 && over < knee / 2) eff = (over + knee / 2) * (over + knee / 2) / (2 * knee);
          else if (over >= knee / 2) eff = over;
          var range = b.rangeDb == null ? -12 : b.rangeDb;
          var gr = Math.sign(range) * Math.min(Math.abs(range), Math.max(0, eff) * (1 - 1 / (b.ratio || 4)));
          if (Math.abs(gr) > Math.abs(s.peakGrDb)) s.peakGrDb = gr;
          var target = (b.gainDb || 0) + gr;
          s.gainDb += smooth * (target - s.gainDb);
          if (s.coeffGain === null || Math.abs(s.gainDb - s.coeffGain) > 1e-4) {
            s.c = rbjWeb(b.type || "bell", b.freq, b.Q || 1, s.gainDb, sr); s.coeffGain = s.gainDb;
          }
          var c = s.c;
          var yL = c[0] * wetL + c[1] * s.x1[0] + c[2] * s.x2[0] - c[3] * s.y1[0] - c[4] * s.y2[0];
          if (Math.abs(yL) < 1e-30) yL = 0;
          s.x2[0] = s.x1[0]; s.x1[0] = wetL; s.y2[0] = s.y1[0]; s.y1[0] = yL;
          var yR = c[0] * wetR + c[1] * s.x1[1] + c[2] * s.x2[1] - c[3] * s.y1[1] - c[4] * s.y2[1];
          if (Math.abs(yR) < 1e-30) yR = 0;
          s.x2[1] = s.x1[1]; s.x1[1] = wetR; s.y2[1] = s.y1[1]; s.y1[1] = yR;
          wetL = yL; wetR = yR;
        }
        oL[i] = mix === 0 ? dryL : (1 - mix) * dryL + mix * wetL;
        oR[i] = mix === 0 ? dryR : (1 - mix) * dryR + mix * wetR;
      }
      return [oL, oR];
    }
    return { processBlock: processBlock, latencySamples: look,
      evidence: function () { return st.map(function (s) { return { freq: s.b.freq, peakGrDb: s.peakGrDb, releaseMs: s.relMs, fallback: s.fallback }; }); } };
  }
  function runBlocks(core, L, R, scL, scR) {
    var oL = new Float64Array(L.length), oR = new Float64Array(R.length), B = 4096;
    for (var s = 0; s < L.length; s += B) {
      var e = Math.min(L.length, s + B);
      var r = core.processBlock(L.subarray(s, e), R.subarray(s, e),
        scL ? scL.subarray(s, e) : null, scR ? scR.subarray(s, e) : null);
      oL.set(r[0], s); oR.set(r[1], s);
    }
    return [oL, oR];
  }
  /* Chunked twin of runBlocks: identical block order/math, yields to the
     event loop per budget slice so the page never freezes. */
  async function runBlocksAsync(core, L, R, scL, scR, opts) {
    var oL = new Float64Array(L.length), oR = new Float64Array(R.length), B = 2048;
    var tick = makeYielder(opts);
    for (var s = 0; s < L.length; s += B) {
      var e = Math.min(L.length, s + B);
      var r = core.processBlock(L.subarray(s, e), R.subarray(s, e),
        scL ? scL.subarray(s, e) : null, scR ? scR.subarray(s, e) : null);
      oL.set(r[0], s); oR.set(r[1], s);
      if (!(await tick(e / Math.max(1, L.length)))) return null;
    }
    return [oL, oR];
  }
  function dynamicEqProcess(L, R, sr, opts) {
    opts = opts || {};
    if (opts.bypass) return { L: Float64Array.from(L), R: Float64Array.from(R), latencySamples: 0, evidence: [] };
    var core = createDynamicEqWeb(sr, opts.bands || [], opts);
    var r = runBlocks(core, L, R, opts.sidechainL, opts.sidechainR);
    return { L: r[0], R: r[1], latencySamples: core.latencySamples, evidence: core.evidence() };
  }
  /* 10-step sidechain (web port): BPM grid lock (cap 512-sample snap),
     low-band onset detection, lookahead-funded attack, division
     release with taper, sub-only duck (one-pole complementary split,
     declared approximation), collision gate (no sub energy = no duck),
     evidence per hit. Kick stem optional; else detector derived. */
  function sidechainDuckProcess(L, R, sr, opts) {
    opts = opts || {};
    var depth = opts.depthDb == null ? 6 : Math.abs(opts.depthDb);
    var look = Math.max(0, Math.floor(opts.lookaheadSamples == null ? 256 : opts.lookaheadSamples));
    if (opts.bypass || depth === 0) return { L: Float64Array.from(L), R: Float64Array.from(R), latencySamples: 0, evidence: { onsets: [], bpm: opts.bpm || null, maxDuckDb: 0 } };
    var n = L.length, det = new Float64Array(n), aLP = 1 - Math.exp(-2 * Math.PI * 150 / sr), lp = 0;
    for (var i = 0; i < n; i++) {
      var src = opts.kickL ? sanitize(opts.kickL[i]) : (sanitize(L[i]) + sanitize(R[i])) / 2;
      lp += aLP * (src - lp); det[i] = opts.kickL ? Math.abs(src) : Math.abs(lp);
    }
    var onsets = [], last = -sr, peak = 0;
    for (i = 0; i < n; i++) if (det[i] > peak) peak = det[i];
    var thr = Math.max(peak * 0.35, 1e-4);
    if (n && det[0] > thr) { onsets.push(0); last = 0; }
    for (i = 1; i < n; i++) {
      if (det[i] > thr && det[i - 1] <= thr && i - last > sr * 0.12) { onsets.push(i); last = i; }
    }
    var bpm = opts.bpm || null;
    if (!bpm && onsets.length > 2) {
      var iv = []; for (i = 1; i < onsets.length; i++) iv.push(onsets[i] - onsets[i - 1]);
      iv.sort(function (x, y) { return x - y; });
      bpm = 60 * sr / iv[Math.floor(iv.length / 2)];
      while (bpm < 90) bpm *= 2; while (bpm > 180) bpm /= 2;
    }
    var relSamp = bpm ? divisionSamplesWeb(bpm, opts.division || "1/8", sr) : Math.round(0.18 * sr);
    var gain = new Float64Array(n).fill(1), maxDuck = 0, hits = [];
    var subA = 1 - Math.exp(-2 * Math.PI * 120 / sr), subL = 0, subR = 0, subEnv = 0;
    var subAt = new Float64Array(n);
    for (i = 0; i < n; i++) { var m2 = (sanitize(L[i]) + sanitize(R[i])) / 2;
      subEnv += (Math.abs(m2) > subEnv ? 0.01 : 0.0005) * (Math.abs(m2) - subEnv); subAt[i] = subEnv; }
    onsets.forEach(function (o) {
      var snapped = o;
      if (bpm) { var grid = divisionSamplesWeb(bpm, "1/16", sr);
        var cand = Math.round(o / grid) * grid;
        if (Math.abs(cand - o) <= 512) snapped = cand; }
      if (subAt[Math.min(n - 1, o)] < 0.005 && !opts.kickL) { hits.push({ onset: o, snapped: snapped, duckDb: 0, collision: false }); return; }
      hits.push({ onset: o, snapped: snapped, duckDb: -depth, collision: true });
      var start = Math.max(0, snapped - look), atkLen = Math.max(1, snapped - start);
      for (var j = start; j < Math.min(n, snapped + relSamp); j++) {
        var gDb;
        if (j < snapped) gDb = -depth * (j - start + 1) / atkLen;
        else { var t = (j - snapped) / relSamp; gDb = -depth * (1 - t) * (1 - t); }
        var g = db2lin(gDb); if (g < gain[j]) gain[j] = g;
        if (-gDb > maxDuck) maxDuck = -gDb;
      }
    });
    var oL = new Float64Array(n), oR = new Float64Array(n);
    for (i = 0; i < n; i++) {
      subL += subA * (sanitize(L[i]) - subL); subR += subA * (sanitize(R[i]) - subR);
      oL[i] = sanitize(L[i]) - subL * (1 - gain[i]);
      oR[i] = sanitize(R[i]) - subR * (1 - gain[i]);
    }
    return { L: oL, R: oR, latencySamples: 0, // offline: envelope precomputed, audio undelayed; lookahead shapes attack only
      evidence: { onsets: hits, lookaheadSamples: look, bpm: bpm, releaseSamples: relSamp, maxDuckDb: -maxDuck } };
  }
  /* Dual-release mastering compressor core. No internal ceiling (makeup can exceed 0 dBFS);
     ceiling stage downstream owns true-peak. */
  function createMasterCompWeb(sr, opts) {
    opts = opts || {};
    var thr = opts.thresholdDb == null ? -18 : opts.thresholdDb, ratio = opts.ratio || 3;
    var knee = opts.kneeDb == null ? 6 : opts.kneeDb, look = Math.max(0, Math.floor(opts.lookaheadSamples || 0));
    var mix = opts.mix == null ? 1 : opts.mix, crest = clamp(opts.crestBlend == null ? 0.5 : opts.crestBlend, 0, 1);
    var dL = delayLine(look), dR = delayLine(look);
    var envPeak = -90, envRms = 0, maxGr = 0, sumGr = 0, cnt = 0;
    var aAtk = 1 - Math.exp(-1 / (0.003 * sr)), aRelFast = 1 - Math.exp(-1 / (0.06 * sr));
    var aRms = 1 - Math.exp(-1 / (0.25 * sr));
    function staticGr(levelDb) {
      var over = levelDb - thr, eff = 0;
      if (knee > 0 && over > -knee / 2 && over < knee / 2) eff = (over + knee / 2) * (over + knee / 2) / (2 * knee);
      else if (over >= knee / 2) eff = over;
      return -eff * (1 - 1 / ratio);
    }
    return { latencySamples: look,
      processBlock: function (L, R) {
        var n = L.length, oL = new Float64Array(n), oR = new Float64Array(n);
        for (var i = 0; i < n; i++) {
          var dryL = dL.push(sanitize(L[i])), dryR = dR.push(sanitize(R[i]));
          var det = Math.max(Math.abs(sanitize(L[i])), Math.abs(sanitize(R[i])));
          var lvl = 20 * Math.log10(Math.max(det, 1e-9));
          envPeak += (lvl > envPeak ? aAtk : aRelFast) * (lvl - envPeak);
          envRms += aRms * (det * det - envRms);
          var rmsDb = 10 * Math.log10(Math.max(envRms, 1e-18));
          var gr = crest * staticGr(envPeak) + (1 - crest) * staticGr(rmsDb + 3);
          if (-gr > maxGr) maxGr = -gr; sumGr += -gr; cnt++;
          var g = db2lin(gr * mix + (opts.makeupDb || 0));
          oL[i] = dryL * (mix === 0 ? 1 : g); oR[i] = dryR * (mix === 0 ? 1 : g);
        }
        return [oL, oR];
      },
      evidence: function () { return { maxGrDb: -maxGr, meanGrDb: cnt ? -sumGr / cnt : 0, guard: "no internal ceiling; downstream ceiling stage owns limiting" }; } };
  }
  function masterCompProcess(L, R, sr, opts) {
    opts = opts || {};
    if (opts.bypass) return { L: Float64Array.from(L), R: Float64Array.from(R), latencySamples: 0, evidence: { maxGrDb: 0, meanGrDb: 0 } };
    var core = createMasterCompWeb(sr, opts), r = runBlocks(core, L, R);
    return { L: r[0], R: r[1], latencySamples: core.latencySamples, evidence: core.evidence() };
  }
  /* Modulated 8-line Hadamard FDN space. Width 0 => wet mono exact, dry stereo preserved (mono-safe);
     freeze bounded (feedback < 1 always). Wet-only return optional. */
  function createFdnWeb(sr, opts) {
    opts = opts || {};
    var rt60 = clamp(opts.rt60Sec || 1.8, 0.2, 12), wet = clamp(opts.wet == null ? 0.25 : opts.wet, 0, 1);
    var width = clamp(opts.width == null ? 0.7 : opts.width, 0, 1);
    var damp = clamp(opts.damping == null ? 0.35 : opts.damping, 0, 0.95);
    var base = [1557, 1617, 1491, 1422, 1277, 1356, 1188, 1116];
    var lines = base.map(function (d) {
      var len = Math.max(64, Math.round(d * sr / 44100));
      return { buf: new Float64Array(len + 64), len: len, idx: 0, lp: 0,
        g: Math.pow(10, -3 * (len / sr) / rt60) * (opts.freeze ? 0.999 : 1) };
    });
    var pre = delayLine(Math.round((opts.predelayMs || 12) / 1000 * sr));
    var phase = 0;
    // Hadamard signs precomputed (was toString/split per tap per sample —
    // the 18 s freeze). Same signs, same summation order, bit-exact.
    var HSIGN = [];
    for (var hk = 0; hk < 8; hk++) { var row = new Float64Array(8);
      for (var hj = 0; hj < 8; hj++) row[hj] = (((hk & hj).toString(2).split("1").length - 1) % 2 ? -1 : 1);
      HSIGN.push(row); }
    var reads = new Float64Array(8), SQ8 = Math.sqrt(8);
    return { latencySamples: 0,
      processBlock: function (L, R) {
        var n = L.length, oL = new Float64Array(n), oR = new Float64Array(n);
        for (var i = 0; i < n; i++) {
          var inp = pre.push((sanitize(L[i]) + sanitize(R[i])) / 2);
          phase += 2 * Math.PI * 0.7 / sr;
          for (var k = 0; k < 8; k++) {
            var ln = lines[k], mod = Math.round(12 * Math.sin(phase + k * 1.7));
            var ri = ((ln.idx - ln.len + mod) % ln.buf.length + ln.buf.length) % ln.buf.length;
            ln.lp += (1 - damp) * (ln.buf[ri] - ln.lp);
            reads[k] = ln.lp;
          }
          // Hadamard mix (unitary /sqrt(8)) then feedback write
          for (k = 0; k < 8; k++) {
            var s2 = 0, sgn = HSIGN[k];
            for (var j = 0; j < 8; j++) s2 += sgn[j] * reads[j];
            var ln2 = lines[k];
            ln2.buf[ln2.idx] = inp * 0.35 + (s2 / SQ8) * ln2.g;
            ln2.idx = (ln2.idx + 1) % ln2.buf.length;
          }
          var wetL = (reads[0] + reads[1] + reads[2] + reads[3]) / 4;
          var wetR = (reads[4] + reads[5] + reads[6] + reads[7]) / 4;
          var mid = (wetL + wetR) / 2, side = (wetL - wetR) / 2;
          oL[i] = sanitize(L[i]) * (1 - wet * 0.5) + wet * (mid + width * side);
          oR[i] = sanitize(R[i]) * (1 - wet * 0.5) + wet * (mid - width * side);
          if (wet === 0) { oL[i] = sanitize(L[i]); oR[i] = sanitize(R[i]); }
        }
        return [oL, oR];
      },
      evidence: function () { return { rt60Sec: rt60, wet: wet, width: width }; } };
  }
  function fdnReverbProcess(L, R, sr, opts) {
    opts = opts || {};
    if (opts.bypass || opts.wet === 0) return { L: Float64Array.from(L), R: Float64Array.from(R), latencySamples: 0, evidence: { rt60Sec: opts.rt60Sec || 1.8, wet: 0 } };
    var core = createFdnWeb(sr, opts), r = runBlocks(core, L, R);
    return { L: r[0], R: r[1], latencySamples: 0, evidence: core.evidence() };
  }
  async function dynamicEqProcessAsync(L, R, sr, opts) {
    opts = opts || {};
    if (opts.bypass) return { L: Float64Array.from(L), R: Float64Array.from(R), latencySamples: 0, evidence: [] };
    var core = createDynamicEqWeb(sr, opts.bands || [], opts);
    var r = await runBlocksAsync(core, L, R, opts.sidechainL, opts.sidechainR, opts);
    if (!r) return null;
    return { L: r[0], R: r[1], latencySamples: core.latencySamples, evidence: core.evidence() };
  }
  async function masterCompProcessAsync(L, R, sr, opts) {
    opts = opts || {};
    if (opts.bypass) return { L: Float64Array.from(L), R: Float64Array.from(R), latencySamples: 0, evidence: { maxGrDb: 0, meanGrDb: 0 } };
    var core = createMasterCompWeb(sr, opts);
    var r = await runBlocksAsync(core, L, R, null, null, opts);
    if (!r) return null;
    return { L: r[0], R: r[1], latencySamples: core.latencySamples, evidence: core.evidence() };
  }
  async function fdnReverbProcessAsync(L, R, sr, opts) {
    opts = opts || {};
    if (opts.bypass || opts.wet === 0) return { L: Float64Array.from(L), R: Float64Array.from(R), latencySamples: 0, evidence: { rt60Sec: opts.rt60Sec || 1.8, wet: 0 } };
    var core = createFdnWeb(sr, opts);
    var r = await runBlocksAsync(core, L, R, null, null, opts);
    if (!r) return null;
    return { L: r[0], R: r[1], latencySamples: 0, evidence: core.evidence() };
  }
  /* Chunked twin of sidechainDuckProcess: identical math/order, yields
     per budget slice. Oracle-checked bit-identical vs sync twin. */
  async function sidechainDuckProcessAsync(L, R, sr, opts) {
    opts = opts || {};
    var depth = opts.depthDb == null ? 6 : Math.abs(opts.depthDb);
    var look = Math.max(0, Math.floor(opts.lookaheadSamples == null ? 256 : opts.lookaheadSamples));
    if (opts.bypass || depth === 0) return { L: Float64Array.from(L), R: Float64Array.from(R), latencySamples: 0, evidence: { onsets: [], bpm: opts.bpm || null, maxDuckDb: 0 } };
    var tick = makeYielder(opts);
    var n = L.length, det = new Float64Array(n), aLP = 1 - Math.exp(-2 * Math.PI * 150 / sr), lp = 0, i;
    for (i = 0; i < n; i++) {
      var src = opts.kickL ? sanitize(opts.kickL[i]) : (sanitize(L[i]) + sanitize(R[i])) / 2;
      lp += aLP * (src - lp); det[i] = opts.kickL ? Math.abs(src) : Math.abs(lp);
      if ((i & 131071) === 131071 && !(await tick(0.25 * i / Math.max(1, n)))) return null;
    }
    var onsets = [], last = -sr, peak = 0;
    for (i = 0; i < n; i++) if (det[i] > peak) peak = det[i];
    var thr = Math.max(peak * 0.35, 1e-4);
    if (n && det[0] > thr) { onsets.push(0); last = 0; }
    for (i = 1; i < n; i++) {
      if (det[i] > thr && det[i - 1] <= thr && i - last > sr * 0.12) { onsets.push(i); last = i; }
    }
    var bpm = opts.bpm || null;
    if (!bpm && onsets.length > 2) {
      var iv = []; for (i = 1; i < onsets.length; i++) iv.push(onsets[i] - onsets[i - 1]);
      iv.sort(function (x, y) { return x - y; });
      bpm = 60 * sr / iv[Math.floor(iv.length / 2)];
      while (bpm < 90) bpm *= 2; while (bpm > 180) bpm /= 2;
    }
    var relSamp = bpm ? divisionSamplesWeb(bpm, opts.division || "1/8", sr) : Math.round(0.18 * sr);
    var gain = new Float64Array(n).fill(1), maxDuck = 0, hits = [];
    var subA = 1 - Math.exp(-2 * Math.PI * 120 / sr), subL = 0, subR = 0, subEnv = 0;
    var subAt = new Float64Array(n);
    for (i = 0; i < n; i++) { var m2 = (sanitize(L[i]) + sanitize(R[i])) / 2;
      subEnv += (Math.abs(m2) > subEnv ? 0.01 : 0.0005) * (Math.abs(m2) - subEnv); subAt[i] = subEnv;
      if ((i & 131071) === 131071 && !(await tick(0.25 + 0.25 * i / Math.max(1, n)))) return null; }
    for (var oi = 0; oi < onsets.length; oi++) {
      var o = onsets[oi], snapped = o;
      if (bpm) { var grid = divisionSamplesWeb(bpm, "1/16", sr);
        var cand = Math.round(o / grid) * grid;
        if (Math.abs(cand - o) <= 512) snapped = cand; }
      if (subAt[Math.min(n - 1, o)] < 0.005 && !opts.kickL) { hits.push({ onset: o, snapped: snapped, duckDb: 0, collision: false }); continue; }
      hits.push({ onset: o, snapped: snapped, duckDb: -depth, collision: true });
      var start = Math.max(0, snapped - look), atkLen = Math.max(1, snapped - start);
      for (var j = start; j < Math.min(n, snapped + relSamp); j++) {
        var gDb;
        if (j < snapped) gDb = -depth * (j - start + 1) / atkLen;
        else { var t = (j - snapped) / relSamp; gDb = -depth * (1 - t) * (1 - t); }
        var g = db2lin(gDb); if (g < gain[j]) gain[j] = g;
        if (-gDb > maxDuck) maxDuck = -gDb;
      }
      if ((oi & 63) === 63 && !(await tick(0.5 + 0.25 * oi / Math.max(1, onsets.length)))) return null;
    }
    var oL = new Float64Array(n), oR = new Float64Array(n);
    for (i = 0; i < n; i++) {
      subL += subA * (sanitize(L[i]) - subL); subR += subA * (sanitize(R[i]) - subR);
      oL[i] = sanitize(L[i]) - subL * (1 - gain[i]);
      oR[i] = sanitize(R[i]) - subR * (1 - gain[i]);
      if ((i & 131071) === 131071 && !(await tick(0.75 + 0.25 * i / Math.max(1, n)))) return null;
    }
    return { L: oL, R: oR, latencySamples: 0,
      evidence: { onsets: hits, lookaheadSamples: look, bpm: bpm, releaseSamples: relSamp, maxDuckDb: -maxDuck } };
  }
  /* Assistant proposals: measured feature -> bounded move + evidence.
     Silence/no-source => empty chain, nothing invented. */
  function assistantProposals(analysis, opts) {
    opts = opts || {};
    if (!analysis || typeof analysis.lufs !== "number" || !isFinite(analysis.lufs)) return { moves: [], noSource: true };
    var moves = [], target = opts.targetLufs == null ? -14 : opts.targetLufs;
    function add(feature, measured, bound, tgt, move) {
      moves.push({ feature: feature, measured: measured, bound: bound, target: tgt, move: move });
    }
    if (Math.abs(analysis.lufs - target) > 1)
      add("loudness", +analysis.lufs.toFixed(2), 1, target, "loudness gain " + clamp(target - analysis.lufs, -12, 12).toFixed(2) + " dB (ceiling-guarded)");
    if (analysis.monoLossDb != null && analysis.monoLossDb < -3)
      add("monoLoss", +analysis.monoLossDb.toFixed(2), -3, -1, "per-band width repair + mono-bass guard");
    if (analysis.sibilanceRatio > 0.18)
      add("sibilance", +analysis.sibilanceRatio.toFixed(3), 0.18, 0.12, "dynamic EQ de-ess band 6.5 kHz, range capped -8 dB");
    if (analysis.crestDb != null && analysis.crestDb > 18)
      add("crest", +analysis.crestDb.toFixed(2), 18, 14, "dual-release mastering compression, crest blend");
    if (analysis.correlation != null && analysis.correlation < 0)
      add("correlation", +analysis.correlation.toFixed(3), 0, 0.3, "translation guard before any width increase (Tier1 blocks Tier4)");
    // Labelled estimate/proxy proposals (keep-building-0810): existing
    // web analysis only, no vocal detector / timbre model / lab claim.
    if (typeof analysis.pinkScore === "number" && isFinite(analysis.pinkScore))
      add("timbre-estimate", +analysis.pinkScore.toFixed(1), 70, 85,
        "timbre estimate (proxy: pink score " + analysis.pinkScore.toFixed(0) +
        ", slope " + (isFinite(analysis.pinkSlope) ? analysis.pinkSlope.toFixed(2) : "n/a") +
        " dB/oct): corrective EQ toward pink corridor, capped +-4 dB");
    if (typeof analysis.sibilanceRatio === "number" && isFinite(analysis.sibilanceRatio))
      add("vocal-estimate", +analysis.sibilanceRatio.toFixed(3), 0.15, 0.12,
        "vocal/sibilance estimate (proxy: >=4 kHz energy ratio " +
        analysis.sibilanceRatio.toFixed(3) + ", no vocal detector): " +
        (analysis.sibilanceRatio > 0.15 ? "de-ess candidate, range capped" : "no de-ess need indicated"));
    if (typeof analysis.sideMidRatio === "number" && isFinite(analysis.sideMidRatio))
      add("ms-image", +analysis.sideMidRatio.toFixed(3), 1, 0.5,
        "M-S image estimate (proxy: side/mid " + analysis.sideMidRatio.toFixed(3) +
        ", sub corr " + (isFinite(analysis.subCorrelation) ? analysis.subCorrelation.toFixed(3) : "n/a") +
        "): mono-bass guard + guarded width, mono loss bound -3 dB");
    if (typeof analysis.transientDensity === "number" && isFinite(analysis.transientDensity))
      add("sidechain-estimate", +analysis.transientDensity.toFixed(1), 4, 2,
        "sidechain-need estimate (proxy: " + analysis.transientDensity.toFixed(1) +
        " transients/s, crest " + (isFinite(analysis.crestDb) ? analysis.crestDb.toFixed(1) : "n/a") +
        " dB): " + (analysis.transientDensity > 4 ? "BPM duck candidate within duck budget" : "duck need low"));
    return { moves: moves, noSource: false };
  }
  /* Duck-budget arbitration: sidechain + dynamic-EQ sub duck share one
     budget so they never double-duck. Returns scaled depths. */
  function arbitrateDuckWeb(budgetDb, sidechainDepthDb, dynEqRangeDb) {
    budgetDb = isFinite(budgetDb) ? Math.max(0, budgetDb) : 0;
    var sc = isFinite(sidechainDepthDb) ? Math.abs(sidechainDepthDb) : 0;
    var eq = isFinite(dynEqRangeDb) ? Math.abs(dynEqRangeDb) : 0, tot = sc + eq;
    if (tot <= budgetDb || tot === 0) return { sidechainDepthDb: sc, dynEqRangeDb: eq, scaled: false };
    var f = budgetDb / tot;
    return { sidechainDepthDb: sc * f, dynEqRangeDb: eq * f, scaled: true };
  }
  /* Unified AUTO orchestration, stage-wise async (yields between stages,
     cancellable, progress). Shared analysis -> assistant proposals ->
     arbitrated sidechain + dynamic EQ -> compressor -> space ->
     loudness/ceiling. Every decision in move log with evidence.
     Tier gates evaluated on measured output; ceiling sole owner last. */
  async function autoOrchestrateAsync(L, R, sr, opts) {
    opts = opts || {};
    var preset = AUTO_TARGETS[opts.preset || "streaming"] || AUTO_TARGETS.streaming;
    var strength = clamp(isFinite(opts.strength) ? opts.strength : 1, 0, 1);
    var macros = opts.macros || {};
    var moves = [], latency = 0;
    // Chunked stages (hang fix 2026-12-16): every stage is the async
    // twin slicing work per budgetMs; progress is granular per stage.
    var tick = makeYielder(opts);
    function stage(f0, f1, extra) {
      var o = { budgetMs: opts.budgetMs, isCancelled: opts.isCancelled,
        onProgress: function (f) { tick(f0 + (f1 - f0) * Math.min(1, f)); } };
      if (extra) for (var k in extra) o[k] = extra[k];
      return o;
    }
    if (strength === 0) return { L: Float64Array.from(L), R: Float64Array.from(R), moves: [{ move: "strength 0: bit-identical bypass" }], latencySamples: 0, bypass: true };
    var an = await autoAnalyseAsync(L, R, sr, stage(0, 0.15));
    if (!an) return null;
    if (an.lufs == null) { var sL = new Float64Array(L.length), sR = new Float64Array(R.length);
      for (var si = 0; si < L.length; si++) { sL[si] = sanitize(L[si]); sR[si] = sanitize(R[si]); }
      return { L: sL, R: sR, moves: [{ move: "no-source (silence/non-finite): empty chain, nothing invented, non-finite sanitised to 0" }], latencySamples: 0, noSource: true }; }
    // Stage-0 -6 dB headroom first, down-only (keep-building-0810).
    // Copies scaled; caller buffers never mutated. Loudness gain at
    // the end is the makeup, ceiling enforcement stays last.
    var hrStage0 = headroomStage0(an.truePeakDb);
    var hL = Float64Array.from(L), hR = Float64Array.from(R);
    if (hrStage0.deltaDb < 0) { var hrG = db2lin(hrStage0.deltaDb);
      for (var hrI = 0; hrI < hL.length; hrI++) { hL[hrI] *= hrG; hR[hrI] *= hrG; } }
    var hrMv = headroomMove(hrStage0,
      "analysis truePeakDb estimate (sample-peak proxy, tpEstimated)", opts.seed);
    moves.push({ stage: hrMv.stage, delta: hrMv.delta,
      move: hrMv.stage + ": " + hrMv.reason, evidence: hrMv.evidence });
    var prop = assistantProposals(an, { targetLufs: preset.lufs });
    prop.moves.forEach(function (m) { moves.push({ move: "assistant: " + m.move, evidence: m }); });
    if (!(await tick(0.15))) return null;
    var punch = macros.punch == null ? 0.3 : macros.punch;
    var arb = arbitrateDuckWeb(9, (3 + 6 * punch) * strength, 6 * strength);
    moves.push({ move: "duck arbitration: sidechain " + arb.sidechainDepthDb.toFixed(2) + " dB + dynamic-EQ sub " + arb.dynEqRangeDb.toFixed(2) + " dB within 9 dB budget" + (arb.scaled ? " (scaled, no double-duck)" : "") });
    var sc = await sidechainDuckProcessAsync(hL, hR, sr, stage(0.15, 0.3, { bpm: opts.bpm, depthDb: arb.sidechainDepthDb, division: "1/8" }));
    if (!sc) return null;
    latency += sc.latencySamples;
    moves.push({ move: "10-step BPM sidechain: bpm " + (sc.evidence.bpm ? sc.evidence.bpm.toFixed(1) : "unmeasured") + ", hits " + sc.evidence.onsets.length + ", max duck " + sc.evidence.maxDuckDb.toFixed(2) + " dB, release " + sc.evidence.releaseSamples + " samples" });
    if (!(await tick(0.35))) return null;
    var deq = await dynamicEqProcessAsync(sc.L, sc.R, sr, stage(0.35, 0.55, { lookaheadSamples: 240, bands: [
      { type: "bell", freq: 60, Q: 0.9, thresholdDb: -24, ratio: 4, attackMs: 2, releaseDivision: "1/8", bpm: sc.evidence.bpm || 128, rangeDb: -arb.dynEqRangeDb, detect: "external" },
      { type: "bell", freq: 3200, Q: 1.2, thresholdDb: -20, ratio: 3, attackMs: 3, releaseMs: 90, rangeDb: -6 * strength, detect: "band" },
      { type: "bell", freq: 6500, Q: 1.4, thresholdDb: -22, ratio: 4, attackMs: 2, releaseMs: 70, rangeDb: -8 * strength, detect: "band" },
      { type: "highshelf", freq: 9000, Q: 0.7, gainDb: 2 * ((macros.air == null ? 0.3 : macros.air) - 0.3), thresholdDb: -18, ratio: 2, attackMs: 10, releaseMs: 150, rangeDb: -3 * strength, detect: "wide" }
    ], sidechainL: hL, sidechainR: hR }));
    if (!deq) return null;
    latency += deq.latencySamples;
    moves.push({ move: "dynamic EQ + dynamic sidechain EQ: peak GR " + deq.evidence.map(function (e) { return e.freq + "Hz " + e.peakGrDb.toFixed(2) + "dB"; }).join(", ") });
    if (!(await tick(0.55))) return null;
    var comp = await masterCompProcessAsync(deq.L, deq.R, sr, stage(0.55, 0.65, { thresholdDb: -16, ratio: 2 + 2 * (macros.warmth == null ? 0.4 : macros.warmth), lookaheadSamples: 128, crestBlend: 0.5 }));
    if (!comp) return null;
    latency += comp.latencySamples;
    moves.push({ move: "dual-release mastering compressor: max GR " + comp.evidence.maxGrDb.toFixed(2) + " dB, mean " + comp.evidence.meanGrDb.toFixed(2) + " dB (" + comp.evidence.guard + ")" });
    if (!(await tick(0.7))) return null;
    var spaceWet = 0.35 * (macros.space == null ? 0.2 : macros.space) * strength;
    var sp = await fdnReverbProcessAsync(comp.L, comp.R, sr, stage(0.7, 0.82, { wet: spaceWet, rt60Sec: 1.8, width: 0.7 }));
    if (!sp) return null;
    moves.push({ move: "modulated FDN space: wet " + spaceWet.toFixed(3) + ", RT60 target 1.8 s, mono-safe width" });
    if (!(await tick(0.85))) return null;
    var outL = sp.L, outR = sp.R;
    var curLufs = await lufsIntegratedAsync(outL, outR, sr, stage(0.85, 0.9));
    if (curLufs != null) {
      var gDb = clamp(preset.lufs - curLufs, -12, 12) * strength, g = db2lin(gDb);
      for (var i = 0; i < outL.length; i++) { outL[i] *= g; outR[i] *= g;
        if ((i & 262143) === 262143 && !(await tick(0.9))) return null; }
      moves.push({ move: "loudness gain " + gDb.toFixed(2) + " dB toward " + preset.lufs + " LUFS (measured " + curLufs.toFixed(2) + ")" });
    }
    // Preview ceiling: fast 4x estimator + 1.0 dB margin, chunked. The
    // exact radius-192 scan measured ~20 s on a 30 s excerpt and stays
    // the export path; this stage is labelled fast in the move log.
    var ceil = await enforceCeilingAsync(outL, outR, preset.ceilingDb, stage(0.9, 0.96, { fast: true }));
    if (!ceil) return null;
    moves.push({ move: "ceiling enforcement last (sole owner) at " + preset.ceilingDb + " dBTP target, fast-estimator TP " + ceil.tpDb.toFixed(2) + " dB (1.0 dB margin; exact scan at export)" });
    var after = await autoAnalyseAsync(outL, outR, sr, stage(0.96, 1));
    if (!after) return null;
    var dcMean = 0; for (i = 0; i < outL.length; i++) dcMean += (outL[i] + outR[i]) / 2;
    dcMean = outL.length ? Math.abs(dcMean / outL.length) : 0;
    var pinkRms = null;
    if (after.bands && after.bands.length) { var pe = 0, pc = 0;
      after.bands.forEach(function (b) { if (isFinite(b.devDb)) { pe += b.devDb * b.devDb; pc++; } });
      if (pc) pinkRms = Math.sqrt(pe / pc); }
    var tiers = evaluateTiers({ tpDb: ceil.tpDb, ceilingDb: preset.ceilingDb,
      dcDb: dcMean > 0 ? lin2db(dcMean) : -120,
      corr: after.correlation, monoLossDb: after.monoLossDb, pinkRmsDb: pinkRms });
    evidenceMoves(an, after).forEach(function (m) {
      moves.push({ stage: m.stage, delta: m.delta,
        move: m.stage + ": " + m.reason, evidence: m.evidence }); });
    moves.push({ move: "tier gates: " + (tiers.failures.length ? tiers.failures.join("; ") : "all measured tiers pass") });
    if (!(await tick(1))) return null;
    return { L: outL, R: outR, moves: moves, latencySamples: latency,
      before: an, after: after, tiers: tiers, proposals: prop.moves };
  }

  return {
    clamp: clamp, db2lin: db2lin, lin2db: lin2db, sanitize: sanitize,
    mulberry32: mulberry32, fft: fft,
    tanhSat: tanhSat, makeTanhCurve: makeTanhCurve,
    tanhAntiderivative: tanhAntiderivative, ceilingAntiderivative: ceilingAntiderivative,
    createAdaaTanh: createAdaaTanh, createAdaaCeiling: createAdaaCeiling,
    ceilingClip: ceilingClip, makeCeilingCurve: makeCeilingCurve,
    truePeakLin: truePeakLin, truePeakLinAsync: truePeakLinAsync, truePeakDb: truePeakDb, enforceCeiling: enforceCeiling, enforceCeilingAsync: enforceCeilingAsync,
    TP_RADIUS: TP_R, TP_MARGIN_DB: TP_MARGIN_DB,
    tpdfDither: tpdfDither, encodeWav24Data: encodeWav24Data, LSB24: LSB24,
    correlation: correlation, monoLossDb: monoLossDb, invert: invert,
    bandCorrelation: bandCorrelation, crestDb: crestDb,
    allpassRotator: allpassRotator, evaluateRotator: evaluateRotator,
    MODAL_RATIOS: MODAL_RATIOS, createModalBank: createModalBank,
    createJilesAtherton: createJilesAtherton,
    pinkNoise: pinkNoise, pinkCompliance: pinkCompliance, bandPowersDb: bandPowersDb,
    smileyFromBandDev: smileyFromBandDev, pinkExcitedMembrane: pinkExcitedMembrane,
    bark: bark, bs1770Coeffs: bs1770Coeffs, maskingThresholdDb: maskingThresholdDb, audibilityDelta: audibilityDelta,
    evaluateTiers: evaluateTiers, morphParams: morphParams, repairGap: repairGap,
    karplusStrong: karplusStrong, plateDisperser: plateDisperser, plateGroupDelayMs: plateGroupDelayMs,
    springDisperser: springDisperser, springGroupDelayMs: springGroupDelayMs, // deprecated aliases: plate dispersion, NOT spring
    referenceMatchProposal: referenceMatchProposal, verifyProposal: verifyProposal,
    fxNormLevels: fxNormLevels, harmonicNoiseDecompose: harmonicNoiseDecompose,
    wienerMaskGain: wienerMaskGain, applySpectralMask: applySpectralMask,
    bandMaskDuck: bandMaskDuck, residualBudget: residualBudget,
    headBumpGainDb: headBumpGainDb, magnetisePartial: magnetisePartial, formantAttractionDb: formantAttractionDb,
    parallelComp: parallelComp, ottLite: ottLite, transientShaper: transientShaper,
    clipper: clipper, missingFundamental: missingFundamental, envelopeFollower: envelopeFollower,
    createBoundedResidualSlot: createBoundedResidualSlot,
    AUTO_TARGETS: AUTO_TARGETS, autoAnalyse: autoAnalyse, autoMaster: autoMaster,
    autoMixStems: autoMixStems, autoMasterAsync: autoMasterAsync, autoMixStemsAsync: autoMixStemsAsync, createAutoController: createAutoController, lufsIntegrated: lufsIntegrated, translationGuard: translationGuard,
    createSpscRing: createSpscRing, spscRingFromBuffer: spscRingFromBuffer, SPSC_HEADER_INTS: SPSC_HEADER_INTS,
    analyzeAsync: analyzeAsync, truePeakFastLin: truePeakFastLin, truePeakFastLinAsync: truePeakFastLinAsync, FAST_TP_MARGIN_DB: FAST_TP_MARGIN_DB, createErrorLog: createErrorLog, dynamicEqProcess: dynamicEqProcess, sidechainDuckProcess: sidechainDuckProcess,
    masterCompProcess: masterCompProcess, fdnReverbProcess: fdnReverbProcess, assistantProposals: assistantProposals,
    arbitrateDuckWeb: arbitrateDuckWeb, autoOrchestrateAsync: autoOrchestrateAsync, divisionSamplesWeb: divisionSamplesWeb,
    autoAnalyseAsync: autoAnalyseAsync, lufsIntegratedAsync: lufsIntegratedAsync,
    sidechainDuckProcessAsync: sidechainDuckProcessAsync, dynamicEqProcessAsync: dynamicEqProcessAsync,
    masterCompProcessAsync: masterCompProcessAsync, fdnReverbProcessAsync: fdnReverbProcessAsync,
    bandCorrelationAsync: bandCorrelationAsync, pinkComplianceAsync: pinkComplianceAsync,
    CPU_SHED_ORDER: CPU_SHED_ORDER, CPU_NEVER_SHED: CPU_NEVER_SHED,
    shellModePlan: shellModePlan, qaCertificationGate: qaCertificationGate,
    aiDiffPlan: aiDiffPlan, chainNodePlan: chainNodePlan,
    raisedCosineCurve: raisedCosineCurve, crossfadeBuffers: crossfadeBuffers,
    gainSlewTauSec: gainSlewTauSec, applyGainSlewDb: applyGainSlewDb,
    headroomStage0: headroomStage0, HEADROOM_TARGET_DB: HEADROOM_TARGET_DB,
    evidenceMoves: evidenceMoves
  };
});
