import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const Q = require("../qleebo-dsp.js");
let pass=0, fail=0;
const ok=(c,m)=>{ if(c){pass++;} else {fail++; console.log("FAIL",m);} };
const sr=22050, N=sr; // 1 s
function tone(f,a,ph=0){const x=new Float64Array(N);for(let i=0;i<N;i++)x[i]=a*Math.sin(2*Math.PI*f*i/sr+ph);return x;}
function mix(...xs){const y=new Float64Array(N);xs.forEach(x=>{for(let i=0;i<N;i++)y[i]+=x[i];});return y;}
function rmsDb(x){let s=0;for(const v of x)s+=v*v;return 10*Math.log10(s/x.length+1e-20);}

// analysis ground truth
const L=mix(tone(100,0.3),tone(1000,0.2),tone(7000,0.05));
const R=mix(tone(100,0.3),tone(1000,0.18),tone(7000,0.04));
const a=Q.autoAnalyse(L,R,sr);
ok(a && isFinite(a.lufs),"lufs finite "+a?.lufs);
ok(Math.abs(a.truePeakDb-Q.truePeakDb([L,R]))<0.01,"tp matches estimator");
ok(a.correlation>0.9,"corr high "+a.correlation);
ok(isFinite(a.crestDb)&&isFinite(a.tiltDbPerOct),"crest/tilt");
ok(Array.isArray(a.bands)&&a.bands.length>=5,"bands");
ok(a.sibilanceRatio>=0&&a.sibilanceRatio<=1,"sib ratio");
ok(Q.autoAnalyse(new Float64Array(1000),new Float64Array(1000),sr).lufs===null,"silence lufs null, not invented");

// identity / bypass
const id=Q.autoMaster(L,R,sr,{strength:0});
ok(id.L.every((v,i)=>v===L[i])&&id.R.every((v,i)=>v===R[i]),"strength0 bit-identical");
const bp=Q.autoMaster(L,R,sr,{bypass:true});
ok(bp.L.every((v,i)=>v===L[i]),"bypass bit-identical");

// auto master: quiet dull-ish signal -> target -14, ceiling -1
const qL=mix(tone(80,0.08),tone(500,0.05),tone(3000,0.01));
const qR=mix(tone(80,0.08),tone(500,0.045),tone(3000,0.009));
const m=Q.autoMaster(qL,qR,sr,{targetLufs:-14,ceilingDb:-1,seed:42,strength:1,macros:{warmth:0.4,air:0.3,punch:0.3,space:0.2}});
console.log("master lufs",m.before.lufs,"->",m.after.lufs,"tp",m.after.truePeakDb,"obj",m.objective,"base",m.baselineObjective);
ok(Math.abs(m.after.lufs-(-14))<1.5,"lufs near target "+m.after.lufs);
ok(m.after.truePeakDb<=-0.95,"ceiling held "+m.after.truePeakDb);
ok(m.objective<=m.baselineObjective+1e-9,"never worse than baseline (full signal)");
ok(m.moves.length>=5&&m.moves.every(x=>x.reason&&isFinite(x.delta)),"moves logged w/ reason+delta");
ok(isFinite(m.trimDb),"trim match reported");
// determinism
const m2=Q.autoMaster(qL,qR,sr,{targetLufs:-14,ceilingDb:-1,seed:42,strength:1,macros:{warmth:0.4,air:0.3,punch:0.3,space:0.2}});
ok(m.L.every((v,i)=>v===m2.L[i]),"seeded repeat bit-identical");
// hot clipped input: ceiling still held, finite
const hot=tone(440,1.4), hotR=tone(440,1.4);
const hm=Q.autoMaster(hot,hotR,sr,{targetLufs:-9,ceilingDb:-1,seed:7});
ok(hm.after.truePeakDb<=-0.95,"hot ceiling "+hm.after.truePeakDb);
ok(hm.L.every(isFinite),"hot finite");
// hostile NaN
const bad=Float64Array.from(L); bad[10]=NaN; bad[20]=Infinity;
const bm=Q.autoMaster(bad,R,sr,{seed:1});
ok(bm.L.every(isFinite),"NaN sanitised active path");
// silence stays silence
const sm=Q.autoMaster(new Float64Array(N),new Float64Array(N),sr,{});
ok(sm.L.every(v=>v===0),"silence in silence out");
// anticorr sub -> mono fold improves mono loss
const aL=mix(tone(60,0.4),tone(1000,0.2)), aR=mix(tone(60,-0.4),tone(1000,0.2));
const am=Q.autoMaster(aL,aR,sr,{targetLufs:-14,ceilingDb:-1,seed:3});
console.log("mono loss",Q.monoLossDb(aL,aR),"->",Q.monoLossDb(am.L,am.R));
ok(Q.monoLossDb(am.L,am.R)>Q.monoLossDb(aL,aR)+1,"mono-bass guard improves fold");
// preference bias bounded
const pm=Q.autoMaster(qL,qR,sr,{seed:42,preference:{warmth:5}});
ok(pm.params.warmth<=1,"preference clamped");

// auto mix stems: vocal priority vs synth same band
const voc={name:"vocal",L:tone(1000,0.25),R:tone(1000,0.25),priority:10};
const syn={name:"synth",L:mix(tone(1000,0.35),tone(250,0.2)),R:mix(tone(1000,0.35),tone(250,0.2)),priority:1};
const drums={name:"drums",L:tone(120,0.3),R:tone(120,0.3),priority:5};
const mx=Q.autoMixStems([voc,syn,drums],sr,{targetLufs:-14,ceilingDb:-1,seed:5});
console.log("mix lufs",mx.after.lufs,"tp",mx.after.truePeakDb,"maskRed",mx.maskingReductionDb,mx.stemGainsDb);
ok(mx.after.truePeakDb<=-0.95,"mix ceiling");
ok(Math.abs(mx.after.lufs+14)<2,"mix lufs near target "+mx.after.lufs);
ok(mx.maskingReductionDb>0.5,"collision masking reduced "+mx.maskingReductionDb);
ok(mx.moves.length>=3,"mix moves logged");
const mx2=Q.autoMixStems([voc,syn,drums],sr,{targetLufs:-14,ceilingDb:-1,seed:5});
ok(mx.L.every((v,i)=>v===mx2.L[i]),"mix deterministic");

// dynamic controller: continuous blocks, gain adapts, no pumping explosion, bypass identity
const ctl=Q.createAutoController({sr,targetLufs:-14,ceilingDb:-1,macros:{warmth:0.3,air:0.2,punch:0.2,space:0.1}});
let last=null;
for(let b=0;b<20;b++){ const blk=tone(440,0.05).slice(0,1024); last=ctl.pushBlock(blk,blk); }
ok(last&&last.L.every(isFinite),"controller finite");
ok(last.state.gainDb>1,"controller raised quiet signal gainDb="+last.state.gainDb);
ok(Math.abs(last.state.gainDb)<24,"gain bounded");
const ctl2=Q.createAutoController({sr,bypass:true});
const blk=tone(440,0.2).slice(0,512); const out=ctl2.pushBlock(blk,blk);
ok(out.L.every((v,i)=>v===blk[i]),"controller bypass identity");
// targets presets honest
ok(Q.AUTO_TARGETS && Q.AUTO_TARGETS.streaming.lufs===-14 && Q.AUTO_TARGETS.club.lufs>-14,"presets");

// --- verifier round-1 regression probes ---
const long=new Float64Array(sr*7); for(let i=0;i<long.length;i++)long[i]=0.1*Math.sin(2*Math.PI*440*i/sr);
const lm=Q.autoMaster(long,long,sr,{seed:2}); ok(lm.L.every(isFinite),"7s signal no crash");
const quiet=tone(1000,0.001); const qm=Q.autoMaster(quiet,quiet,sr,{targetLufs:-14,seed:2});
ok(isFinite(qm.after.lufs)&&qm.after.lufs>-20,"very quiet mastered, no crash "+qm.after.lufs);
const mx0=Q.autoMixStems([voc,syn],sr,{strength:0});
ok(Math.abs(mx0.L[100]-(voc.L[100]+syn.L[100]))<1e-12,"mix strength0 raw sum");
const mxb=Q.autoMixStems([voc,syn],sr,{bypass:true});
ok(Math.abs(mxb.L[100]-(voc.L[100]+syn.L[100]))<1e-12,"mix bypass raw sum");
ok(Q.autoMixStems([],sr,{}).L.length===0,"empty stems no crash");
const ctlH=Q.createAutoController({sr:48000,ceilingDb:-1});
let hout; for(let b=0;b<10;b++){const hb=new Float64Array(128);for(let i=0;i<128;i++)hb[i]=0.99*Math.sin(2*Math.PI*12000*i/48000);hout=ctlH.pushBlock(hb,hb);}
ok(Q.truePeakDb([hout.L,hout.R])<=-0.9,"controller TP ceiling "+Q.truePeakDb([hout.L,hout.R]));
const ctlA=Q.createAutoController({sr,macros:{air:1,punch:1,space:1}});
const ctlB=Q.createAutoController({sr,macros:{}});
const bb=tone(440,0.2).slice(0,1024);
ok(ctlA.pushBlock(bb,bb).L.some((v,i)=>v!==ctlB.pushBlock(bb,bb).L[i]),"controller macros wired");
// translation guard + evidence + state weights
const tg=Q.translationGuard(aL,aR,sr,1);
ok(Q.monoLossDb(tg[0],tg[1])>-3,"translation guard mono "+Q.monoLossDb(tg[0],tg[1]));
ok(m.moves.every(x=>x.evidence&&x.evidence.seed!==undefined&&x.evidence.taxonomy),"evidence per move");
ok(Math.abs(a.stateWeights.tonal+a.stateWeights.noisy+a.stateWeights.transient-1)<1e-9,"state weights normalised");
const ctlP=Q.createAutoController({sr:48000,ceilingDb:-1}); let po;
for(let b=0;b<10;b++){const hb=new Float64Array(128);for(let i=0;i<128;i++)hb[i]=0.99*Math.sin(2*Math.PI*12000*i/48000+Math.PI/4);po=ctlP.pushBlock(hb,hb);}
ok(Q.truePeakDb([po.L,po.R])<=-0.9,"controller TP phase pi/4 "+Q.truePeakDb([po.L,po.R]));
const eps=tone(1000,1e-5); const em=Q.autoMaster(eps,eps,sr,{seed:1});
ok(em.L.every((v,i)=>v===eps[i]),"near-silence exact no-op");
const anti=tone(60,0.4), antiR=tone(60,-0.4); const anm=Q.autoMaster(anti,antiR,sr,{targetLufs:-14,seed:1});
ok(anm.after.lufs>-20,"anticorr-only polarity corrected lufs "+anm.after.lufs);
const ctlN=Q.createAutoController({sr:48000,ceilingDb:-1}); let rng=Q.mulberry32(5); const chunks=[];
for(let b=0;b<50;b++){const hb=new Float64Array(128);for(let i=0;i<128;i++)hb[i]=(rng()*2-1)*0.99;const o=ctlN.pushBlock(hb,hb);chunks.push(o.L);}
const cat=new Float64Array(50*128); chunks.forEach((c,i)=>cat.set(c,i*128));
ok(Q.truePeakDb([cat,cat])<=-0.9,"controller broadband TP "+Q.truePeakDb([cat,cat]));
const epsStems=[{name:'a',L:tone(1000,1e-5),R:tone(1000,1e-5),priority:5}];
const eq=Q.autoMixStems(epsStems,sr,{}); ok(Math.abs(eq.L[100]-epsStems[0].L[100])<1e-15,"mix near-silence raw");
ok(mx.moves.every(x=>x.evidence),"mix evidence per move");
for(const bs of [64,128]){const ctl2=Q.createAutoController({sr:48000,ceilingDb:-1,macros:{warmth:1,air:1,punch:1,space:1}});
let r2=Q.mulberry32(2);const ch=[];
for(let b=0;b<100;b++){const L=new Float64Array(bs),R=new Float64Array(bs);
for(let i=0;i<bs;i++){L[i]=(r2()*2-1)*0.99;R[i]=(r2()*2-1)*0.99;}const o=ctl2.pushBlock(L,R);ch.push([o.L,o.R]);}
const cL=new Float64Array(bs*100),cR=new Float64Array(bs*100);
ch.forEach((c,i)=>{cL.set(c[0],i*bs);cR.set(c[1],i*bs)});
ok(Q.truePeakDb([cL,cR])<=-0.95,"controller broadband bs"+bs+" TP "+Q.truePeakDb([cL,cR]));}
ok(isFinite(Q.autoMaster(qL,qR,sr,{strength:NaN,targetLufs:NaN}).after.lufs),"NaN opts sanitised");
console.log(`auto-engine final4: ${pass} passed, ${fail} failed`);
process.exit(fail?1:0);
