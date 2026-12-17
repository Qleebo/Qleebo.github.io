// Track2 2026-12-17 website delta oracle: vocal/repair readiness panel +
// dated build state. Presence/efficacy/leak. Run: node website/tests/track2-website-0320.test.mjs
import { readFileSync } from "node:fs";
import { createRequire } from "node:module";
const Q = createRequire(import.meta.url)("../qleebo-dsp.js");
const html = readFileSync(new URL("../index.html", import.meta.url), "utf8");
let pass = 0, fail = 0;
const check = (n, c, d = "") => { if (c) { pass++; console.log("ok  ", n, d); } else { fail++; console.log("FAIL", n, d); } };
// presence: impossible-to-miss in the ONE workstation, no split page
check("vocal panel button+readout", html.includes('id="vocalBtn"') && html.includes('id="vocalRead"'));
check("vocal panel labelled", /Vocal \/ repair readiness/.test(html));
check("banner dated 2026-12-17 external SC + removal", /NEW 2026-12-17:/.test(html) && /External sidechain WAV input/.test(html) && /REMOVAL COMPENSATION/.test(html)); // banner now leads AUTO OPTIMAL, SC+removal still in banner
check("build state CLI 452/452 external sidechain WAV", html.includes("452/452") && /external sidechain WAV input/.test(html));
check("no daw.html link split", !/href="daw\.html"/.test(html));
// wiring: real chunked analysis on loudest excerpt, errors to Error Log
const h0 = html.indexOf('$("vocalBtn")');
const handler = h0 >= 0 ? html.slice(h0, h0 + 2600) : "";
check("handler wired", h0 >= 0);
check("handler chunked autoAnalyseAsync+excerpt", handler.includes("autoAnalyseAsync") && handler.includes("excerpt(src,8)"));
check("handler silence honest", handler.includes("no values invented"));
check("handler errors logged", handler.includes('err("vocal"'));
check("handler proxy honesty", handler.includes("no vocal detector") && handler.includes("native-core"));
// efficacy: sibilant vs vowel ordering via the exact engine the button calls
const SR = 48000, N = SR * 2;
const tone = f => Float64Array.from({ length: N }, (_, i) => 0.4 * Math.sin(2 * Math.PI * f * i / SR));
const sib = await Q.autoAnalyseAsync(tone(7000), tone(7000), SR, { budgetMs: 12 });
const vow = await Q.autoAnalyseAsync(tone(300), tone(300), SR, { budgetMs: 12 });
check("sibilance efficacy sib>vowel+0.3", sib && vow && sib.sibilanceRatio > vow.sibilanceRatio + 0.3,
  `sib=${sib?.sibilanceRatio?.toFixed(3)} vow=${vow?.sibilanceRatio?.toFixed(3)}`);
// leak: silence invents nothing (lufs null, ratio 0, stateWeights null)
const sil = await Q.autoAnalyseAsync(new Float64Array(N), new Float64Array(N), SR, { budgetMs: 12 });
check("silence leak-free", sil && sil.lufs === null && sil.sibilanceRatio === 0 && sil.stateWeights.tonal === null,
  JSON.stringify([sil?.lufs, sil?.sibilanceRatio]));
// error-test pins: invalid upload + narrow layout already-live behaviour
check("invalid upload keeps previous source", html.includes("previous source kept") && html.includes("Could not decode"));
check("narrow layout media queries", html.includes("@media(max-width:820px)") && html.includes("@media(max-width:560px)"));
check("AUTO chunked cancel present", html.includes("autoOrchestrateAsync") && /Cancel orchestration/.test(html));
console.log(`${pass}/${pass + fail}`);
process.exit(fail ? 1 : 0);
