// Oracle: clean dynamic-automatic declutter (Manager 2026-12-17
// "fix my Qleebo daw it's so messy and functions should be dynamic
// automatic"). Hero = upload/drop + 1 PERFECT + 2 AUTO OPTIMAL +
// hierarchy [0]-[7] stages; advanced/manual collapsed initially;
// no duplicate ids; every static button wired; cancel never locked.
import { readFileSync } from "node:fs";
const html = readFileSync(new URL("../index.html", import.meta.url), "utf8");
let pass=0,fail=0; const ok=(c,m)=>{if(c){pass++;console.log("ok  ",m)}else{fail++;console.log("FAIL",m)}};
const body = html.split("<script")[0], js = html.slice(body.length);
const hero = body.slice(body.indexOf('<header class="hero">'), body.indexOf("</header>"));
// 1 hero order: drop/upload, then 1 PERFECT, then 2 AUTO OPTIMAL, before nav/source
ok(hero.includes('id="heroDrop"') && /for="fileIn"/.test(hero), "hero drop/upload obvious, wired to real fileIn");
ok(hero.indexOf('id="heroDrop"') < hero.indexOf('id="topPerfectBtn"'), "upload before hero buttons");
ok(hero.indexOf('id="topPerfectBtn"') < hero.indexOf('id="topAutoOptimalBtn"'), "1 PERFECT before 2 AUTO OPTIMAL");
ok(body.indexOf('id="topAutoOptimalBtn"') < body.indexOf('id="uniNav"'), "hero buttons before nav (first screen)");
ok((hero.match(/<button/g)||[]).length===2, "hero has exactly 2 buttons (only 1-2 prominent)");
// 2 hierarchy stages clean + defaults optimal automatic + removal comp stated
for (let i=0;i<8;i++) ok(hero.includes(`[${i}]`), `hero hierarchy stage [${i}] visible`);
ok(/30 Hz/.test(hero) && /16 kHz/.test(hero) && /compensat/i.test(hero), "hero states 30Hz/16kHz removal compensation");
ok(/−14 LUFS/.test(hero) && /−1 dBTP/.test(hero) && /automatic/i.test(hero), "hero states optimal automatic defaults");
// 3 banner decluttered: collapsed details, short summary, ids/links kept
ok(/<details[^>]*id="newBanner"/.test(body) && !/<details[^>]*id="newBanner"[^>]*\bopen\b/.test(body), "changelog banner collapsed initially");
ok(body.indexOf('id="newBanner"') < body.indexOf('id="uniNav"'), "banner id/order kept for existing pins");
// 4 advanced collapsed initially (manual editable, not first-screen clutter)
for (const id of ["advAnalysis","advDaw","advLab","advAbout"])
  ok(new RegExp(`<details[^>]*id="${id}"`).test(body) && !new RegExp(`<details[^>]*id="${id}"[^>]*\\bopen\\b`).test(body), `${id} collapsed initially`);
ok(body.indexOf('id="advAnalysis"') < body.indexOf('id="analysisPanel"'), "analysis/manual inside advanced");
ok(body.indexOf('id="scDynPanel"') > body.indexOf('id="autoPanel"'), "sidechain dynamic EQ panel present in AUTO card");
ok(!body.slice(body.indexOf('id="advDaw"'), body.indexOf('id="autoPanel"')).includes('id="scDynPanel"'), "sidechain panel not buried in collapsed DAW");
// 5 no duplicate ids in static HTML
const ids=[...body.matchAll(/ id="([^"]+)"/g)].map(m=>m[1]);
ok(new Set(ids).size===ids.length, `no duplicate ids (${ids.length} ids)`);
// 6 every static button wired (id referenced in JS, or data-* handler)
const btns=[...body.matchAll(/<button([^>]*)>/g)].map(m=>m[1]);
const unwired=btns.filter(a=>{const m=a.match(/id="([^"]+)"/);
  return m ? !(js.includes(`"${m[1]}"`)||js.includes(`'${m[1]}'`)) : !a.includes("data-");});
ok(unwired.length===0, `all ${btns.length} static buttons wired${unwired.length?" unwired:"+unwired.join(","):""}`);
// 7 drag-drop reuses real upload path; cancel safe; run-lock intact
ok(/heroDrop/.test(js) && /addEventListener\("drop"/.test(js) && /fileIn/.test(js.slice(js.indexOf("heroDrop"))), "drop handler feeds real fileIn change path");
for (const id of ["autoCancelBtn","autoOrchCancel","autoOptimalCancelBtn"])
  ok(!new RegExp(`RUN_LOCK_IDS=\\[[^\\]]*"${id}"`).test(html), `cancel ${id} never locked (no partial run)`);
ok(html.includes('qleeboAcquireRunLock("auto-optimal")') && html.includes('qleeboAcquireRunLock("perfect")'), "AUTO/PERFECT hierarchy run-lock intact");
// 8 responsive no-clip guards
ok(/overflow-x:clip/.test(html) && /@media\(max-width:700px\)/.test(html), "responsive overflow guards present");
ok(!/<div class="wrap">\s*<div class="wrap">/.test(body), "no duplicate nested .wrap");
console.log(`declutter-clean: ${pass}/${pass+fail}`); process.exit(fail?1:0);
