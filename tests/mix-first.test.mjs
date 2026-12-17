// Oracle: MIX first, MASTER only after balanced gate (Manager 2026-12-17
// 17:46). Analyse balance -> automatic mix [0]-[6] -> verify balanced ->
// master loudness/TP [7]. Unbalanceable -> MASTER BLOCKED, no output kept.
import { createRequire } from "node:module";
import { readFileSync } from "node:fs";
import vm from "node:vm";
const Q = createRequire(import.meta.url)("../qleebo-dsp.js");
const html = readFileSync(new URL("../index.html", import.meta.url), "utf8");
let pass=0,fail=0; const ok=(c,m)=>{if(c){pass++;console.log("ok  ",m)}else{fail++;console.log("FAIL",m)}};
// gate extracted from the page itself (same code the buttons run)
const m = html.match(/window\.QLEEBO_MIX_FIRST\s*=\s*(\{[\s\S]*?\n\});/);
ok(!!m, "QLEEBO_MIX_FIRST gate defined in index");
const sandbox={window:{}}; vm.createContext(sandbox);
if (m) vm.runInContext("window.QLEEBO_MIX_FIRST="+m[1]+";", sandbox);
const GATE = sandbox.window.QLEEBO_MIX_FIRST;
ok(/MIX first/.test(html) && /MASTER/.test(html) && html.includes('id="mixGateRead"'),
   "Mix->Master stage indicator + gate readout visible");
ok(html.includes("MASTER BLOCKED") && html.includes("QLEEBO_MIX_FIRST.fromStages"),
   "AUTO OPTIMAL handler gates on pre-master mix stage, named block");
ok((html.match(/QLEEBO_MIX_FIRST\.assess/g)||[]).length>=1, "PERFECT handler assesses balance before apply/loudness");
const sr=48000, n=sr*3;
// unbalanced broadband: boomy lows + loud mid vocal band + harsh highs + antiphase side
function unbalanced(){ let s=12345; const rnd=()=>(s=(s*1103515245+12345)&0x7fffffff)/0x7fffffff*2-1;
  const L=new Float64Array(n),R=new Float64Array(n); let lp1=0,lp2=0,hp=0,lpV=0;
  for(let i=0;i<n;i++){const t=i/sr,beat=(t*124/60)%1,w=rnd(),w2=rnd();
    lp1+=0.02*(w-lp1); lp2+=0.005*(w-lp2); const harsh=(w-hp)*0.9; hp=w;
    lpV+=0.15*(w2-lpV); const side=0.35*Math.sin(2*Math.PI*220*t)+0.2*rnd();
    const base=lp1*6+lp2*4+lpV*2.2+harsh*0.55+0.25*Math.sin(2*Math.PI*55*t)*Math.exp(-beat*6);
    L[i]=base+side; R[i]=base*0.97-side;} return [L,R]; }
const [L,R]=unbalanced();
const r=await Q.autoOptimalAsync(L,R,sr,{budgetMs:4});
const mix=r.stages.find(s=>s.order===6), master=r.stages.find(s=>s.order===7);
const fmt=a=>a?`LUFS ${a.lufs?.toFixed(2)} corr ${a.correlation?.toFixed(3)} mono ${a.monoLossDb?.toFixed(2)} excess ${a.excessDb?.toFixed(2)} crest ${a.crestDb?.toFixed(2)} sib ${a.sibilanceRatio?.toFixed(3)}`:"null";
console.log("before :",fmt(r.before)); console.log("mix[6] :",fmt(mix.after)); console.log("master :",fmt(r.after),"TP",r.after.truePeakDb.toFixed(2));
ok(mix.after.excessDb < r.before.excessDb-0.5, `mix balances bands: excess ${r.before.excessDb.toFixed(2)} -> ${mix.after.excessDb.toFixed(2)} dB`);
ok(mix.after.monoLossDb >= -3.5 && mix.after.correlation >= 0, "mix stereo/mono within gate thresholds");
ok(GATE && GATE.fromStages(r.stages).balanced, "balanced gate passes after MIX, before MASTER");
ok(mix.after.lufs < -15, `no loudness push in MIX stage (pre-master LUFS ${mix.after.lufs.toFixed(2)} < -15)`);
ok(master.order===7 && Math.abs(r.after.lufs+14)<0.5 && r.after.truePeakDb<=-1,
   `MASTER only after gate: LUFS ${r.after.lufs.toFixed(2)} (target -14), TP ${r.after.truePeakDb.toFixed(2)} <= -1`);
// unbalanceable: pure antiphase — mix cannot fix corr/mono, master must block
{ const aL=new Float64Array(sr*2),aR=new Float64Array(sr*2); let s=9;
  const rnd=()=>(s=(s*1103515245+12345)&0x7fffffff)/0x7fffffff*2-1; let lp=0;
  for(let i=0;i<aL.length;i++){lp+=0.05*(rnd()-lp);const v=lp*3+0.3*Math.sin(2*Math.PI*440*i/sr);aL[i]=v;aR[i]=-v;}
  const ar=await Q.autoOptimalAsync(aL,aR,sr,{budgetMs:4});
  const g=GATE?GATE.fromStages(ar.stages):{balanced:true,reasons:[]};
  console.log("antiphase mix:",fmt(ar.stages[6].after),"gate:",JSON.stringify(g));
  ok(!g.balanced && g.reasons.length>=1, "antiphase unbalanceable: gate blocks master, named reasons: "+g.reasons.join("; "));
  ok(/MASTER BLOCKED[\s\S]{0,400}setAutoResult\(null/.test(html), "blocked branch discards output (no partial master kept)"); }
// hostile/silence: no measured mix -> fail-closed
ok(GATE && !GATE.assess(null).balanced && !GATE.assess({correlation:null,monoLossDb:null}).balanced,
   "silence/hostile unmeasured mix fail-closed");
console.log(`mix-first: ${pass}/${pass+fail}`); process.exit(fail?1:0);
