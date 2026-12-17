// Track B 2026-12-17 13:56 CET: AUTO OPTIMAL + PERFECT gate/engine
// simultaneously (Promise.all) and in sequence on synthetic audio.
// PERFECT UI search is inline in index.html; its only-improving gate is
// Q.perfectCandidateJudge and candidate engine autoMasterAsync (same
// engines the button drives) -- labelled as such, no DOM claim.
import { createRequire } from "node:module";
import { readFileSync } from "node:fs";
const Q = createRequire(import.meta.url)("../qleebo-dsp.js");
const html = readFileSync(new URL("../index.html", import.meta.url), "utf8");
let pass=0,fail=0; const ok=(c,m)=>{if(c){pass++;console.log("ok  ",m)}else{fail++;console.log("FAIL",m)}};
const sr=48000;
function synth(sec,dc=0){const n=sec*sr,L=new Float64Array(n),R=new Float64Array(n);let s=7;const rnd=()=>(s=(s*1103515245+12345)&0x7fffffff)/0x7fffffff;
 for(let i=0;i<n;i++){const t=i/sr,beat=(t*124/60)%1;const v=.5*Math.sin(2*Math.PI*30*t)+.35*Math.sin(2*Math.PI*55*t)*Math.exp(-beat*8)+.2*Math.sin(2*Math.PI*440*t)+.08*Math.sin(2*Math.PI*3200*t)+.05*Math.sin(2*Math.PI*16000*t)+.04*(rnd()*2-1)+dc;L[i]=v;R[i]=v*.92+.03*Math.sin(2*Math.PI*220*t)}return[L,R]}
const finite=a=>a.every(Number.isFinite), same=(a,b)=>a.length===b.length&&a.every((v,i)=>v===b[i]);
const rms=a=>Math.sqrt(a.reduce((s,v)=>s+v*v,0)/a.length);
const [L,R]=synth(2,0.02), inL=Float64Array.from(L), inR=Float64Array.from(R);
const kick=new Float64Array(L.length); for(let i=0;i<kick.length;i++){const b=(i/sr*124/60)%1;kick[i]=Math.sin(2*Math.PI*55*i/sr)*Math.exp(-b*10)}
const t0=Date.now();
// SIMULTANEOUS: both one-button engines on same input at once
const [opt,perf]=await Promise.all([
 Q.autoOptimalAsync(L,R,sr,{budgetMs:4,sidechainL:kick,sidechainR:kick,bpm:124}),
 Q.autoMasterAsync(L,R,sr,{targetLufs:-14,ceilingDb:-1,seed:42,budgetMs:4})]);
console.log(`simultaneous ms=${Date.now()-t0} opt winner=${opt?.winner} LUFS ${opt?.before?.lufs?.toFixed(2)}->${opt?.after?.lufs?.toFixed(2)} TP ${opt?.before?.truePeakDb?.toFixed(2)}->${opt?.after?.truePeakDb?.toFixed(2)} obj ${opt?.objective?.toFixed(3)} vs baseline ${opt?.baselineObjective?.toFixed(3)}`);
console.log("stages:",opt.stages.map(s=>`[${s.order}]${s.id}=${s.status} ${s.objectiveBefore?.toFixed(2)}->${s.objectiveAfter?.toFixed(2)} viol=${s.violations.length}`).join(" "));
ok(opt&&perf,"simultaneous both returned");
ok(same(L,inL)&&same(R,inR),"input unmutated under simultaneous runs (leak)");
ok(opt.stages.map(s=>s.order).join()==="0,1,2,3,4,5,6,7","hierarchy strict [0]-[7]");
ok(opt.stages.every(s=>s.before&&s.after&&isFinite(s.objectiveBefore)&&isFinite(s.objectiveAfter)),"every stage measured before/after");
ok(opt.stages.filter(s=>s.status==="reverted").every(s=>s.violations.length>0||s.objectiveAfter>s.objectiveBefore),"reverted stages name violation/worsening (tier invariant)");
ok(Math.abs(opt.after.lufs+14)<1.5&&opt.after.truePeakDb<=-0.95,`LUFS/TP target ${opt.after.lufs.toFixed(2)}/${opt.after.truePeakDb.toFixed(2)}`);
ok(opt.objective<=opt.baselineObjective+0.02,"only-improving vs identity baseline");
ok(opt.moves.some(m=>/external sidechain/i.test(m.move||"")),"external sidechain labelled");
ok(opt.moves.some(m=>/removal compensation/i.test(m.move||"")&&/removed sub RMS/i.test(m.move||"")),"removal compensation measured in stage log");
ok(finite(opt.L)&&finite(perf.L),"finite outputs both");
// PERFECT judge on measured candidates (baseline vs AUTO candidate)
const base={id:0,label:"current",score:opt.baselineObjective,lufs:opt.before.lufs,truePeakDb:opt.before.truePeakDb,ceiling:-1,monoLossDb:opt.before.monoLossDb,corr:opt.before.correlation};
const cand={id:1,label:"candidate",score:opt.objective,lufs:opt.after.lufs,truePeakDb:opt.after.truePeakDb,ceiling:-1,monoLossDb:opt.after.monoLossDb,corr:opt.after.correlation};
const j=Q.perfectCandidateJudge(base,[base,cand]);
console.log("perfect judge:",JSON.stringify(j.checklist.map(r=>r.id+":"+r.status+" "+r.reasons.join(";"))));
ok(j.checklist.length===2&&j.checklist.every(r=>r.reasons.length>=1),"PERFECT checklist reasons per candidate");
ok(j.winner===null?!j.applied&&j.identity:j.applied,"PERFECT winner applied XOR identity nothing applied");
// SEQUENCE: optimal output -> autoMaster (two-button sequence), no blowup
const seq=await Q.autoMasterAsync(opt.L,opt.R,sr,{targetLufs:-14,ceilingDb:-1,seed:42,budgetMs:4});
ok(seq&&finite(seq.L)&&rms(seq.L)>0.01,"sequence optimal->master finite non-silent rms="+rms(seq.L).toFixed(4));
// CANCEL both simultaneously: null, no partial
const [c1,c2]=await Promise.all([Q.autoOptimalAsync(L,R,sr,{isCancelled:()=>true}),Q.autoMasterAsync(L,R,sr,{isCancelled:()=>true})]);
ok(c1===null&&c2===null,"simultaneous cancel both null no partial");
// SILENCE both: invents nothing
const sil=new Float64Array(sr);
const [s1,s2]=await Promise.all([Q.autoOptimalAsync(sil,sil,sr,{}),Q.autoMasterAsync(sil,sil,sr,{})]);
ok(s1.L.every(v=>v===0)&&s1.stages.every(x=>x.status==="skipped"),"AUTO silence exact zero, stages skipped");
ok(!s2||s2.L.every(v=>v===0),"PERFECT-engine silence exact zero/null");
// SIDECHAIN dynamic EQ efficacy + absent honesty
const prog=Float64Array.from({length:sr},(_,i)=>.5*Math.sin(2*Math.PI*60*i/sr));
const band={freq:60,Q:1,source:"external",thresholdDb:-24,ratio:4,attackMs:5,releaseMs:100,kneeDb:0,rangeDb:-12,gainDb:0,enabled:true};
const ext=Q.sidechainDynamicEqProcess(prog,prog,sr,{bands:[band],sidechainL:prog,sidechainR:prog});
const duck=20*Math.log10(rms(prog.slice(sr/2))/rms(ext.L.slice(sr/2)));
ok(duck>10&&duck<13.5&&Math.abs(ext.evidence[0].peakDuckDb-duck)<1.5,`sidechain duck measured ${duck.toFixed(2)}dB meter ${ext.evidence[0].peakDuckDb.toFixed(2)}`);
const abs=Q.sidechainDynamicEqProcess(prog,prog,sr,{bands:[band]});
ok(same(abs.L,prog)&&abs.evidence[0].peakDuckDb===0,"sidechain absent bit-identical duck 0");
// REMOVAL compensation 30Hz/16k
const off=Q.removalCompensationProcess(L,R,sr,{sub:false,air:false});
const on=Q.removalCompensationProcess(L,R,sr,{sub:true,air:true});
ok(same(off.L,L),"compensation off bit-identical");
ok(on.removedSubRmsDb>-40&&on.compSubRmsDb>-60&&on.removedAirRmsDb>-60,`comp measured sub ${on.removedSubRmsDb.toFixed(1)}/${on.compSubRmsDb.toFixed(1)} air ${on.removedAirRmsDb.toFixed(1)}/${on.compAirRmsDb.toFixed(1)}`);
const cs=Q.removalCompensationProcess(sil,sil,sr,{sub:true,air:true});
ok(cs.L.every(v=>v===0),"compensation silence invents nothing");
// VISIBLE CONTROLS presence: every *Btn id referenced again (handler/wiring), no fake markers
const ids=[...html.matchAll(/<button[^>]*id="([^"]+)"/g)].map(m=>m[1]);
const unwired=ids.filter(id=>!id.includes("'")&&(html.split(id).length-1)<2); // dynamic mute-/solo- ids wired via $("mute-"+c.id).onclick
console.log(`buttons=${ids.length} unwired=${unwired.join(",")||"none"}`);
ok(ids.length>=30&&unwired.length===0,"every visible button id wired/referenced in page");
ok(html.includes('id="perfectBtn"')&&html.includes('id="autoOptimalBtn"'),"two simple buttons present PERFECT + AUTO OPTIMAL");
ok(!/TODO|coming soon|Lorem ipsum/i.test(html),"no TODO/coming-soon/Lorem in index");
console.log(`trackb-testall: ${pass}/${pass+fail}`);
process.exit(fail?1:0);
