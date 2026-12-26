'use strict';
const M=require('./model'),assert=require('node:assert/strict');let n=0;
function check(x,m){n++;assert.ok(x,m)}
function close(x,y,t=1e-9,m=''){check(Math.abs(x-y)<=t,m+' '+x+' vs '+y)}
const p=M.defaults;
for(let h=-8;h<=8;h++)for(let k=-8;k<=8;k++)for(let l=-8;l<=8;l++){
 if(!h&&!k&&!l)continue;const even=v=>v%2===0,all=even(h)===even(k)&&even(k)===even(l),sum=h+k+l;
 close(M.factor(h,k,l,'SC'),1,1e-8);
 close(M.factor(h,k,l,'BCC'),even(sum)?4:0,1e-8);
 close(M.factor(h,k,l,'FCC'),all?16:0,1e-8);
 close(M.factor(h,k,l,'Diamond'),all?(even(h)?(sum%4===0?64:0):32):0,1e-8);
 close(M.factor(h,k,l,'HCP'),2+2*Math.cos(2*Math.PI*((2*h+k)/3+l/2)),1e-8);
 check((M.factor(h,k,l,'HCP')<1e-8)===(l%2!==0&&(2*h+k)%3===0));
}
const fs=M.reflections(p);[3,4,8,11,12].forEach((N,i)=>{close(fs[i].q*p.a*p.a,N);close(fs[i].t,[43.317,50.449,74.125,89.941,95.142][i],.025)});
[8,6,12,24,8].forEach((v,i)=>close(fs[i].multiplicity,v));
const b=M.reflections({...p,...M.presets.Fe});[2,4,6,8].forEach((v,i)=>close(b[i].q*M.presets.Fe.a**2,v));[12,6,24,12].forEach((v,i)=>close(b[i].multiplicity,v));
const hc={...p,...M.presets.Mg};close(M.spacing(1,0,0,hc),Math.sqrt(3)*hc.a/2);close(M.spacing(0,0,2,hc),hc.c/2);close(M.factor(0,0,1,'HCP'),0);close(M.factor(0,0,2,'HCP'),4);
for(const preset of Object.values(M.presets))for(const lambda of [.7093,1.5406,1.78897]){const q={...p,...preset,lambda};let prev=0;for(const g of M.reflections(q)){check(g.t>prev);prev=g.t;close(2*g.d*Math.sin(g.t*M.RAD/2),lambda,1e-10);check(g.area>0&&g.rel>0&&g.rel<=100&&g.beta>0);check(g.multiplicity>=2);const sz=M.estimateSize(g.t,g.beta,{...q,zero:0});close(sz,q.D,1e-8)}}
check(M.angle(.5,1.54)===null);check(M.estimateSize(40,.01,p)===null);check(M.width(40,{...p,D:10})>M.width(40,{...p,D:100}));check(M.width(40,{...p,strain:.004})>M.width(40,{...p,strain:0}));check(M.angle(M.spacing(1,1,1,{...p,a:4}),p.lambda)<M.angle(M.spacing(1,1,1,p),p.lambda));
const run=M.simulate(p),run2=M.simulate(p);check(JSON.stringify(run.counts)===JSON.stringify(run2.counts));check(JSON.stringify(run.counts)!==JSON.stringify(M.simulate({...p,seed:38}).counts));check(run.counts.every(x=>Number.isInteger(x)&&x>=0));check(run.xs.length===2126);
let rng=M.seeded(42);for(const mu of [1,15,50,1200]){let sum=0,sq=0,N=20000;for(let i=0;i<N;i++){const v=M.poisson(mu,rng);check(Number.isInteger(v)&&v>=0);sum+=v;sq+=v*v}const avg=sum/N,variance=(sq-N*avg*avg)/(N-1);close(avg,mu,5*Math.sqrt(mu/N));close(variance,mu,.07*mu)}
const obs=M.detect(run),matches=M.match(obs,run.peaks),fit=M.cubicFit(matches,p.lambda);
check(obs.length===5);close(fit.a,p.a,.003);check(fit.se>0);check(M.candidates(run,obs)[0].key==='Cu');
const hex=M.simulate(hc),ho=M.detect(hex),hm=M.match(ho,hex.peaks),hfit=M.hexFit(hm,hc.lambda);close(hfit.a,hc.a,.01);close(hfit.c,hc.c,.01);check(M.candidates(hex,ho)[0].key==='Mg');
const exact=M.reflections(p).map(g=>({t:g.t,ref:g}));close(M.cubicFit(exact,p.lambda).a,p.a,1e-12);const exactHex=M.reflections(hc).map(g=>({t:g.t,ref:g}));close(M.hexFit(exactHex,hc.lambda).a,hc.a,1e-12);close(M.hexFit(exactHex,hc.lambda).c,hc.c,1e-12);
const summary={assertions:n,cu_peaks:fs.map(g=>({hkl:g.hkl,tt:g.t,m:g.multiplicity})),cu_scan:{points:run.xs.length,detected:obs.length,fitted_a:fit.a,conditional_se:fit.se},mg_scan:{detected:ho.length,a:hfit.a,c:hfit.c},rankedCu:M.candidates(run,obs)[0],rankedMg:M.candidates(hex,ho)[0]};console.log(JSON.stringify(summary,null,2));
