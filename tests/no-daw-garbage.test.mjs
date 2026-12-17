// Oracle: QLEEBO = clean dynamic automatic MIX+MASTER workstation only
// (Manager 2026-12-17 17:45). No piano roll / sequencer / DAW transport /
// mixer-as-DAW / instrument shell / plugin lab visible; 1-2 hero buttons;
// verifier Q2 pre-h1 words <=120, Q4 engine buttons outside <details> <=2.
import { readFileSync } from "node:fs";
const html = readFileSync(new URL("../index.html", import.meta.url), "utf8");
let pass=0,fail=0; const ok=(c,m)=>{if(c){pass++;console.log("ok  ",m)}else{fail++;console.log("FAIL",m)}};
const body = html.split("<script")[0];
const visible = body.replace(/<style[\s\S]*?<\/style>/g," ").replace(/<!--[\s\S]*?-->/g," ")
  .replace(/<[^>]+>/g," ").replace(/\s+/g," ");
for (const w of ["piano","sequencer","metronome","plugin lab","instrument shell"])
  ok(!new RegExp(w,"i").test(visible), `visible UI: no "${w}"`);
ok(!/\bDAW\b/.test(visible), "visible UI: no DAW");
ok(!/\bmixer\b/i.test(visible), "visible UI: no mixer-as-DAW");
for (const id of ["piano","seq","mixer","playBtn","stopBtn","metroBtn","seqClear","seqDefault","barBeat","ksBtn","shellRoute"])
  ok(!body.includes(`id="${id}"`), `removed DOM id ${id} absent`);
for (const id of ["playBtn","stopBtn","metroBtn","seqClear","piano","mixer","barBeat","leadEngineNote","ksBtn","shellRoute"])
  ok(!html.includes(`$("${id}")`) && !html.includes(`getElementById("${id}")`) && !html.includes(`getElementById('${id}')`),
     `no dead JS lookup ${id}`);
// Q2: visible words before h1 <= 120 (banner below hero)
const preH1 = visible.slice(0, visible.search(/Upload\. Press one button/));
ok(preH1.trim().split(/\s+/).filter(Boolean).length <= 120,
   `Q2 pre-h1 words=${preH1.trim().split(/\s+/).filter(Boolean).length} <=120`);
// Q4: engine buttons outside <details> <= 2 (hero pair only)
const spans=[]; { const st=[]; for (const m of body.matchAll(/<(\/?)details\b[^>]*>/gi))
  { if (m[1]) { if (st.length) spans.push([st.pop(), m.index+m[0].length]); } else st.push(m.index); } }
const engines=[...body.matchAll(/<button[^>]*>([\s\S]*?)<\/button>/gi)]
  .map(m=>({pos:m.index,lab:m[1].replace(/<[^>]+>/g," ").replace(/\s+/g," ").trim()}))
  .filter(b=>/PERFECT MIX|AUTO OPTIMAL|AUTO MIX|AUTO ORCHESTRATE/i.test(b.lab)
             && !/cancel|audition|export|a\/b|loudness-matched/i.test(b.lab));
const outside=engines.filter(b=>!spans.some(([a,z])=>a<=b.pos&&b.pos<z));
ok(outside.length<=2, `Q4 engine buttons outside details=${outside.length} [${outside.map(b=>b.lab.slice(0,40)).join(" | ")}]`);
// kept: needed dynamic automatic mastering only
for (const id of ["heroDrop","fileIn","topPerfectBtn","topAutoOptimalBtn","perfectBtn","autoOptimalBtn",
  "autoBtn","autoOrchBtn","scDynPanel","remCompRunBtn","vocalBtn","refRunBtn","exportPanel","dlWav",
  "verifyBtn","errorLogPanel","advDaw","bpm","startBtn","mPeakL","p-trim","p-ceil","qaRun"])
  ok(body.includes(`id="${id}"`), `kept id ${id}`);
ok(body.indexOf('id="bpm"') > body.indexOf('id="autoPanel"'), "sidechain BPM lives in AUTO card, not DAW transport");
ok(/Advanced — manual mastering/.test(body), "manual mastering chain collapsed+labelled (advDaw)");
ok(!/<details[^>]*id="advDaw"[^>]*\bopen\b/.test(body), "advDaw collapsed initially");
// every static button wired, no duplicate ids
const ids=[...body.matchAll(/ id="([^"]+)"/g)].map(m=>m[1]);
ok(new Set(ids).size===ids.length, `no duplicate ids (${ids.length})`);
const js=html.slice(body.length);
const btns=[...body.matchAll(/<button([^>]*)>/g)].map(m=>m[1]);
const unwired=btns.filter(a=>{const m=a.match(/id="([^"]+)"/);
  return m ? !(js.includes(`"${m[1]}"`)||js.includes(`'${m[1]}'`)) : !a.includes("data-");});
ok(unwired.length===0, `all ${btns.length} static buttons wired${unwired.length?" unwired:"+unwired.join(","):""}`);
console.log(`no-daw-garbage: ${pass}/${pass+fail}`); process.exit(fail?1:0);
