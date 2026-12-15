// Upload-freeze fix oracle: chunked async analysis/TP + error log + banners.
import { createRequire } from 'node:module';
import { readFileSync } from 'node:fs';
const require = createRequire(import.meta.url);
const Q = require('../qleebo-dsp.js');
let pass=0, fail=0;
const check=(name,cond,extra='')=>{ if(cond){pass++;} else {fail++; console.log('FAIL',name,extra);} };

function synth(sec,sr=48000){
  const n=Math.floor(sec*sr),L=new Float32Array(n),R=new Float32Array(n);let s=42;
  const rnd=()=>{s=(s*1103515245+12345)%2147483648;return s/1073741824-1};
  for(let i=0;i<n;i++){const v=0.7*Math.sin(2*Math.PI*220*i/sr)+0.2*Math.sin(2*Math.PI*3300*i/sr)+0.05*rnd();L[i]=v;R[i]=v*0.95;}
  return {L,R,sr};
}
// 1. TP async bit-exact vs sync + progress monotonic + yields
{
  const {L,R}=synth(2);
  const sync=Q.truePeakLin([L,R]);
  const prog=[]; let yields=0; const orig=setTimeout;
  const t0=Date.now();
  const asyncTp=await Q.truePeakLinAsync([L,R],{budgetMs:1,onProgress:f=>prog.push(f)});
  check('tp async bit-exact', asyncTp===sync, `${asyncTp} vs ${sync}`);
  check('tp progress monotonic', prog.every((v,i)=>i===0||v>=prog[i-1]) && prog[prog.length-1]===1, prog.join(','));
  check('tp progress points>1', prog.length>1, String(prog.length));
  console.log('  2s TP sync/async exact, ms', Date.now()-t0, 'progPts', prog.length);
  const cancelled=await Q.truePeakLinAsync([L,R],{budgetMs:1,isCancelled:()=>true});
  check('tp cancel returns null', cancelled===null);
}
// 2. analyzeAsync fields + progress + cancel + large synthetic completes chunked
{
  const {L,R,sr}=synth(10);
  const prog=[];
  const a=await Q.analyzeAsync(L,R,sr,{budgetMs:5,onProgress:f=>prog.push(f)});
  check('analyzeAsync hasSignal', a&&a.hasSignal===true);
  check('analyzeAsync lufs finite', a&&Number.isFinite(a.lufs), String(a&&a.lufs));
  check('analyzeAsync tp finite', a&&Number.isFinite(a.truePeakDb));
  check('analyzeAsync bands 24', a&&a.bandDb.length===24&&a.deviation.length===24);
  check('analyze progress monotonic to 1', prog.every((v,i)=>i===0||v>=prog[i-1])&&prog[prog.length-1]===1, prog.slice(-3).join(','));
  const c=await Q.analyzeAsync(L,R,sr,{budgetMs:1,isCancelled:()=>true});
  check('analyze cancel null', c===null);
  const sil=await Q.analyzeAsync(new Float32Array(48000),new Float32Array(48000),48000,{});
  check('silence no invented lufs', sil&&sil.hasSignal===false&&sil.lufs===null);
  // tpLin override honoured (native-resample path)
  const o=await Q.analyzeAsync(L,R,sr,{tpLin:0.5});
  check('tpLin override', Math.abs(o.truePeakDb-20*Math.log10(0.5))<1e-9, String(o.truePeakDb));
}
// 3. error log capture/bound/persistence/export
{
  const store={m:{},getItem(k){return this.m[k]||null},setItem(k,v){this.m[k]=v}};
  const log=Q.createErrorLog({page:'index',storage:store,max:200});
  log.add('decode','upload',new Error('bad file'),'previous source kept');
  check('errlog capture', log.list().length===1&&log.list()[0].kind==='decode'&&log.list()[0].recovery.includes('kept'));
  for(let i=0;i<250;i++)log.add('freeze-watchdog','frame-gap',new Error('gap '+i),'chunked yields');
  check('errlog bounded 200', log.list().length===200, String(log.list().length));
  check('errlog oldest dropped', log.list()[0].message==='gap 50', log.list()[0].message);
  const log2=Q.createErrorLog({page:'daw',storage:store,max:200});
  check('errlog persisted reload', log2.list().length===200);
  const txt=log.exportText();
  check('errlog export format', txt.includes('freeze-watchdog')&&txt.includes('recovery:')&&txt.includes('gap 249'));
  check('errlog export json', JSON.parse(log.exportJson()).length===200);
  log.clear(); check('errlog clear', log.list().length===0);
  const long=log.add('x','y',new Error('z'.repeat(900)),'');
  check('errlog message trimmed', long.message.length===500);
}
// 4. banners/panels/progress markers in both pages
{
  const idx=readFileSync(new URL('../index.html',import.meta.url),'utf8');
  const daw=readFileSync(new URL('../daw.html',import.meta.url),'utf8');
  for(const [name,html] of [['index',idx],['daw',daw]]){
    check(name+' newBanner', html.includes('id="newBanner"')&&html.includes('2026-12-15'));
    check(name+' errorLogPanel', html.includes('id="errorLogPanel"')&&html.includes('id="errCopy"')&&html.includes('id="errDownload"'));
    check(name+' watchdog', html.includes('freeze-watchdog')&&html.includes('unhandledrejection'));
  }
  check('index progress+cancel', idx.includes('id="upProgWrap"')&&idx.includes('id="upCancel"'));
  check('index chunked analysis wired', idx.includes('analyzeChunked')&&idx.includes('nativeTruePeakLin'));
  check('index guards', idx.includes('250*1048576')&&idx.includes('duration-guard'));
  check('daw autoPanel anchor', daw.includes('id="autoPanel"'));
}
// 5. fast polyphase TP accuracy vs radius-192 exact (declared margin 1.0 dB)
{
  const sr=48000;
  const kinds={sine:i=>0.95*Math.sin(2*Math.PI*997*i/sr+0.7),
    square:i=>(Math.sin(2*Math.PI*440*i/sr)>0?0.9:-0.9),
    hf:i=>0.9*Math.sin(2*Math.PI*15000*i/sr)};
  let s=9; const rnd=()=>{s=(s*1103515245+12345)%2147483648;return s/1073741824-1};
  kinds.noise=()=>rnd()*0.99;
  for(const [k,fn] of Object.entries(kinds)){
    const n=sr*1,L=new Float32Array(n),R=new Float32Array(n);
    for(let i=0;i<n;i++){const v=fn(i);L[i]=v;R[i]=v*0.98;}
    const ex=Q.truePeakLin([L,R]), fa=Q.truePeakFastLin([L,R]);
    const diffDb=20*Math.log10(fa/ex);
    console.log(`  fastTP ${k} exact ${ex.toFixed(4)} fast ${fa.toFixed(4)} diff ${diffDb.toFixed(3)} dB`);
    check(`fastTP ${k} within margin`, diffDb>=-Q.FAST_TP_MARGIN_DB && diffDb<=0.2, String(diffDb));
  }
}
console.log(`upload-chunk final: ${pass} passed, ${fail} failed`);
process.exit(fail?1:0);
