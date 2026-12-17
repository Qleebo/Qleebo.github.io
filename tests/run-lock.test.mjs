// Oracle: mutual run lock AUTO/PERFECT/Verify/Orchestrate + top
// 1-2 button mirrors. Static wiring pins (DOM behaviour mirrors these
// exact acquire/release calls; cancel buttons never in lock list).
import { readFileSync } from "node:fs";
const html = readFileSync(new URL("../index.html", import.meta.url), "utf8");
let pass=0,fail=0; const ok=(c,m)=>{if(c){pass++;console.log("ok  ",m)}else{fail++;console.log("FAIL",m)}};
ok(html.includes("qleeboAcquireRunLock")&&html.includes("qleeboReleaseRunLock"),"lock acquire/release defined");
for (const id of ["perfectBtn","autoBtn","autoOptimalBtn","autoOrchBtn","verifyBtn","qaRun","topPerfectBtn","topAutoOptimalBtn"])
  ok(html.includes(`"${id}"`)&&new RegExp(`RUN_LOCK_IDS=\\[[^\\]]*"${id}"`).test(html),`lock list disables ${id}`);
for (const id of ["autoCancelBtn","autoOrchCancel","autoOptimalCancelBtn"])
  ok(!new RegExp(`RUN_LOCK_IDS=\\[[^\\]]*"${id}"`).test(html),`cancel ${id} never locked (cancel safe)`);
for (const owner of ["perfect","verify","auto","orchestrate","auto-optimal"])
  ok(html.includes(`qleeboAcquireRunLock("${owner}")`)&&html.includes(`qleeboReleaseRunLock("${owner}")`),`handler ${owner} acquires+releases`);
ok(/if\(window\.__qleeboRunLock\)return false/.test(html),"second acquire refused while held");
ok(/__qleeboRunLock!==owner/.test(html),"release only by owner");
ok(html.includes('id="topPerfectBtn"')&&html.includes('id="topAutoOptimalBtn"'),"top PERFECT + AUTO OPTIMAL buttons present");
ok(html.indexOf('id="topAutoOptimalBtn"')<html.indexOf('id="perfectBtn"'),"top buttons above PERFECT panel (simple 1-2 at top)");
ok(/topPerfectBtn"\)\.addEventListener\("click"[^}]*perfectBtn"\)\.click\(\)/.test(html.replace(/\s+/g," ")),"top PERFECT forwards to real PERFECT");
ok(/topAutoOptimalBtn"\)\.addEventListener\("click"[^}]*autoOptimalBtn"\)\.click\(\)/.test(html.replace(/\s+/g," ")),"top AUTO OPTIMAL forwards to real AUTO OPTIMAL");
ok(!html.includes("not in AUTO/PERFECT export yet"),"no stale removal-compensation export claim");
console.log(`run-lock: ${pass}/${pass+fail}`); process.exit(fail?1:0);
