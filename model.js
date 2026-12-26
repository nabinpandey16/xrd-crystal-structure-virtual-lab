/* Kinematic powder XRD teaching model. Angles in degrees 2θ; distances Å except D in nm. */
(function(root,factory){const m=factory();if(typeof module==='object'&&module.exports)module.exports=m;else root.XRD=m})(typeof globalThis!=='undefined'?globalThis:this,()=>{
'use strict';
const RAD=Math.PI/180, DEG=1/RAD, K=.9, bases={
  SC:[[0,0,0]], BCC:[[0,0,0],[.5,.5,.5]], FCC:[[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]],
  HCP:[[0,0,0],[2/3,1/3,.5]],
  Diamond:[[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0],[.25,.25,.25],[.25,.75,.75],[.75,.25,.75],[.75,.75,.25]]
};
const presets={
  Cu:{name:'Copper',structure:'FCC',a:3.615,c:3.615},
  Fe:{name:'α-Iron',structure:'BCC',a:2.866,c:2.866},
  Al:{name:'Aluminium',structure:'FCC',a:4.049,c:4.049},
  Mg:{name:'Magnesium',structure:'HCP',a:3.209,c:5.211},
  Si:{name:'Silicon',structure:'Diamond',a:5.431,c:5.431},
  SC:{name:'Simple cubic model',structure:'SC',a:3.35,c:3.35}
};
const defaults={...presets.Cu,lambda:1.5406,D:60,strain:.0004,instrument:.12,zero:0,min:15,max:100,step:.04,exposure:1,background:20,seed:37};
function reciprocal2(h,k,l,p){return p.structure==='HCP'?4*(h*h+h*k+k*k)/(3*p.a*p.a)+l*l/(p.c*p.c):(h*h+k*k+l*l)/(p.a*p.a)}
function spacing(h,k,l,p){return 1/Math.sqrt(reciprocal2(h,k,l,p))}
function factor(h,k,l,type){let re=0,im=0;for(const [x,y,z] of bases[type]){const t=2*Math.PI*(h*x+k*y+l*z);re+=Math.cos(t);im+=Math.sin(t)}return re*re+im*im}
function angle(d,lambda){const x=lambda/(2*d);return x>1||x<=0?null:2*Math.asin(x)*DEG}
function width(t,p){const theta=t*RAD/2,bSize=K*p.lambda/(10*p.D*Math.cos(theta))*DEG,bStrain=4*p.strain*Math.tan(theta)*DEG;return Math.hypot(p.instrument,bSize,bStrain)}
function label(h,k,l,type){if(type!=='HCP')return [Math.abs(h),Math.abs(k),Math.abs(l)].sort((a,b)=>b-a).join(' ');if(h<0||(h===0&&k<0)){h=-h;k=-k}return [h,k,Math.abs(l)].join(' ')}
function valid(p){if(!bases[p.structure]||!(p.a>0&&p.c>0&&p.lambda>0&&p.D>0&&p.instrument>0&&p.min>=4&&p.max<=160&&p.max>p.min&&p.step>0&&p.exposure>0&&p.background>=0&&p.strain>=0))throw Error('Invalid crystal or scan parameters')}
function reflections(p,opts={}){valid(p);const H=Math.ceil(2*p.a/p.lambda),L=p.structure==='HCP'?Math.ceil(2*p.c/p.lambda):H, groups=new Map();
  if(H>60||L>60)throw Error('Reflection enumeration exceeds teaching model range');
  for(let h=-H;h<=H;h++)for(let k=-H;k<=H;k++)for(let l=-L;l<=L;l++){
    if(!h&&!k&&!l)continue;
    const q=reciprocal2(h,k,l,p), d=1/Math.sqrt(q), t=angle(d,p.lambda);
    if(t===null||t+p.zero<p.min-1||t+p.zero>p.max+1)continue;
    const f=factor(h,k,l,p.structure);if(f<1e-9&&!opts.absent)continue;
    const key=Math.round(q*1e9), id=label(h,k,l,p.structure);
    if(!groups.has(key))groups.set(key,{d,q,t,tObserved:t+p.zero,labels:new Set(),multiplicity:0,F2:0,sumF:0,rep:[h,k,l]});
    const g=groups.get(key);g.labels.add(id);g.multiplicity++;g.sumF+=f;g.F2=g.sumF/g.multiplicity;
  }
  const rows=[...groups.values()].sort((a,b)=>a.t-b.t).map(g=>{const theta=g.t*RAD/2,lp=(1+Math.cos(g.t*RAD)**2)/(Math.sin(theta)**2*Math.cos(theta));return {...g,hkl:[...g.labels].sort().join(' / '),labels:[...g.labels],area:g.sumF*lp,beta:width(g.t,p)}});const max=Math.max(1,...rows.map(g=>g.area));return rows.map(g=>({...g,rel:100*(g.area/max)}));
}
function seeded(seed){let a=seed>>>0;return()=>{a=(a+0x6D2B79F5)>>>0;let x=a;x=Math.imul(x^(x>>>15),x|1);x^=x+Math.imul(x^(x>>>7),x|61);return((x^(x>>>14))>>>0)/4294967296}}
function poisson(mu,rng){if(mu<=0)return 0;if(mu<30){let k=0,p=1,L=Math.exp(-mu);do{k++;p*=rng()}while(p>L);return k-1} // PTRS transformed rejection
 const b=.931+2.53*Math.sqrt(mu),a=-.059+.02483*b,inv=1.1239+1.1328/(b-3.4),vr=.9277-3.6224/(b-2);
 while(true){const u=rng()-.5,v=rng(),us=.5-Math.abs(u);if(us===0)continue;const k=Math.floor((2*a/us+b)*u+mu+.43);if(us>=.07&&v<=vr&&k>=0)return k;if(k<0||(us<.013&&v>us))continue;if(Math.log(v*inv/(a/(us*us)+b))<=-mu+k*Math.log(mu)-logFact(k))return k}
}
const fact=[0];function logFact(n){if(n<256){while(fact.length<=n)fact.push(fact.at(-1)+Math.log(fact.length));return fact[n]}return (n+.5)*Math.log(n)-n+.5*Math.log(2*Math.PI)+1/(12*n)-1/(360*n**3)}
function simulate(p){const peaks=reflections(p),rng=seeded(p.seed),xs=[],theory=[],counts=[];const heightScale=1200/Math.max(1,...peaks.map(g=>g.area/g.beta));for(let i=0;i<=Math.floor((p.max-p.min)/p.step+1e-8);i++){const t=p.min+i*p.step;let mean=p.background;for(const g of peaks){const z=(t-g.tObserved)/g.beta;if(Math.abs(z)<4)mean+=heightScale*g.area/g.beta*Math.exp(-4*Math.log(2)*z*z)}mean*=p.exposure;xs.push(t);theory.push(mean);counts.push(poisson(mean,rng))}return {p:{...p},peaks,xs,theory,counts}}
function smooth(y){return y.map((v,i)=>{let sum=0,w=0;for(let k=-2;k<=2;k++)if(i+k>=0&&i+k<y.length){let a=3-Math.abs(k);sum+=y[i+k]*a;w+=a}return sum/w})}
function detect(run,{threshold=.055}={}){const y=smooth(run.counts),x=run.xs,n=y.length,base=run.p.background*run.p.exposure,max=Math.max(...y),out=[];
 for(let i=2;i<n-2;i++)if(y[i]>y[i-1]&&y[i]>=y[i+1]&&y[i]-base>Math.max(5*Math.sqrt(Math.max(base,1)),threshold*(max-base))){
    const half=base+(y[i]-base)/2;let lo=i,hi=i;while(lo>0&&y[lo]>half)lo--;while(hi<n-1&&y[hi]>half)hi++;
    if(lo===0||hi===n-1||hi-lo<2)continue;
    const off=.5*(y[i-1]-y[i+1])/(y[i-1]-2*y[i]+y[i+1]||-1), t=x[i]+Math.max(-.5,Math.min(.5,off))*run.p.step, left=x[lo]+(half-y[lo])/(y[lo+1]-y[lo]||1)*run.p.step,right=x[hi-1]+(half-y[hi-1])/(y[hi]-y[hi-1]||-1)*run.p.step;
    out.push({t,intensity:y[i],beta:right-left,i,lo,hi});
 } // Merge maxima in the same broad half-height interval.
 const strongest=out.sort((a,b)=>b.intensity-a.intensity),clean=[];for(const a of strongest)if(!clean.some(b=>a.i>=b.lo&&a.i<=b.hi||b.i>=a.lo&&b.i<=a.hi))clean.push(a);
 return clean.sort((a,b)=>a.t-b.t);
}
function match(obs,peaks,tolerance=.35){let used=new Set(),out=[];for(const o of obs){const ranked=peaks.map((p,i)=>({p,i,err:o.t-p.tObserved})).filter(g=>!used.has(g.i)).sort((a,b)=>Math.abs(a.err)-Math.abs(b.err));if(ranked.length&&Math.abs(ranked[0].err)<=tolerance){const g=ranked[0];used.add(g.i);out.push({...o,ref:g.p,residual:g.err})}else out.push({...o,ref:null,residual:null})}return out}
function cubicFit(matches,lambda,zero=0){const vals=matches.filter(o=>o.ref).map(o=>{const N=o.ref.rep.reduce((s,v)=>s+v*v,0),y=Math.sin((o.t-zero)*RAD/2)**2;return {N,y,t:o.t,ai:lambda*Math.sqrt(N)/(2*Math.sqrt(y))}}).filter(v=>v.N>0&&v.y>0);if(vals.length<2)return null;const ss=vals.reduce((s,v)=>s+v.N*v.N,0),slope=vals.reduce((s,v)=>s+v.N*v.y,0)/ss;const rss=vals.reduce((s,v)=>s+(v.y-slope*v.N)**2,0),a=lambda/(2*Math.sqrt(slope)),seSlope=Math.sqrt(rss/(vals.length-1)/ss);return {n:vals.length,a,se:a*seSlope/(2*slope),slope,rss,vals}}
function hexFit(matches,lambda,zero=0){const rows=matches.filter(o=>o.ref).map(o=>{const [h,k,l]=o.ref.rep;return {A:4*(h*h+h*k+k*k)/3,B:l*l,y:(2*Math.sin((o.t-zero)*RAD/2)/lambda)**2}});if(rows.length<3)return null;let xx=0,xy=0,yy=0,xq=0,yq=0;for(const r of rows){xx+=r.A*r.A;xy+=r.A*r.B;yy+=r.B*r.B;xq+=r.A*r.y;yq+=r.B*r.y}const det=xx*yy-xy*xy;if(det<=1e-12)return null;const u=(yy*xq-xy*yq)/det,v=(xx*yq-xy*xq)/det;if(u<=0||v<=0)return null;const a=1/Math.sqrt(u),c=1/Math.sqrt(v),rss=rows.reduce((s,r)=>s+(r.y-u*r.A-v*r.B)**2,0),variance=rss/(rows.length-2);return {a,c,n:rows.length,rss,seA:.5*Math.sqrt(variance*yy/det)/u**1.5,seC:.5*Math.sqrt(variance*xx/det)/v**1.5}}
function estimateSize(t,beta,p){const theta=(t-p.zero)*RAD/2,bs2=beta*beta-p.instrument*p.instrument-(4*p.strain*Math.tan(theta)*DEG)**2;return bs2>0&&theta>0&&theta<Math.PI/2?K*p.lambda/(10*Math.sqrt(bs2)*RAD*Math.cos(theta)):null}
function candidates(run,obs){const p=run.p,tol=.4;return Object.entries(presets).map(([key,preset])=>{const reference=reflections({...p,...preset,zero:0});const matches=match(obs,reference,tol),n=matches.filter(x=>x.ref).length,expected=reference.filter(x=>x.rel>5&&x.tObserved>=p.min&&x.tObserved<=p.max).length;const rmse=n?Math.sqrt(matches.filter(x=>x.ref).reduce((s,x)=>s+x.residual*x.residual,0)/n):null;return {key,name:preset.name,structure:preset.structure,n,expected,rmse,score:n?2*n/(obs.length+Math.max(expected,n))*Math.max(0,1-rmse/tol):0}}).sort((a,b)=>b.score-a.score)}
return {RAD,DEG,K,bases,presets,defaults,reciprocal2,spacing,factor,angle,width,reflections,seeded,poisson,simulate,smooth,detect,match,cubicFit,hexFit,estimateSize,candidates}
});
