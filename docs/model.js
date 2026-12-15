/* Chapter 21 cost-benefit model. Areas: 10 m zone raster. Stocks and removal behavior: US Forest Service FIA
   (EVALID 232401; remeasured subplots; plot-cluster bootstrap 95% intervals). Prices, carbon and service values are scenario inputs. */
const HV = (typeof HARV!=='undefined') ? HARV : require('./harvest_data.js');
const PB = (typeof stumpageBlend!=='undefined') ? stumpageBlend : require('./price_data.js').stumpageBlend;
const PR_ = (typeof PRICES!=='undefined') ? PRICES : require('./price_data.js').PRICES;
const DATA = {
  classes: [
    {id:'z250', name:'250 ft zone', area:457300, vol:[33.32,40.70,48.59], on:true},
    {id:'s75std', name:'75 ft zone, standard', area:73400, vol:[4.93,8.76,13.22], on:true},
    {id:'s75shade', name:'75 ft zone, shade only', area:83300, vol:[3.12,5.65,8.61], on:false},
    {id:'gap12', name:'GAP 1 and 2', area:415200, vol:[42.65,51.78,61.65], on:false},
    {id:'pfo', name:'Forested wetland (exempt)', area:405600, vol:[30.64,37.61,45.39], on:false, exempt:true}
  ],
  hz:{z250:'z250', s75std:'s75std', s75shade:'s75shade', gap12:'gap12', pfo:'pfo_exempt'}
};
const DEFAULTS = {
  scale:1, opt3Cap:50, tighten:0,
  sawMult:1, pulpMult:1, priceOverride:0, year:2024, baseline:'observed', disc:4, horizon:50, defer:0,
  co2perM3:1.38, scc:210, netShare:50, vRiparian:0, vGap:0, payShare:0
};
function interp(xs, ys, x){
  if(x<=xs[0]) return ys[0]; if(x>=xs[xs.length-1]) return ys[ys.length-1];
  for(let i=1;i<xs.length;i++) if(x<=xs[i]){ const t=(x-xs[i-1])/(xs[i]-xs[i-1]); return ys[i-1]+t*(ys[i]-ys[i-1]); }
}
// share of standing volume that the rule keeps standing per decade, by zone, option, estimate index (0 low, 1 mid, 2 high)
function rawShare(h, option, p, idx){
  if(option===2){ const ys=h.F2.map(v=>v[idx]); return interp(HV.tighten, ys, p.tighten); }
  const cap=(option===1?0.40:p.opt3Cap/100)-p.tighten/100;
  const ys=h.F1.map(v=>v[idx]); return interp(HV.caps, ys, Math.max(cap,0.10));
}
let REPB=0, REP=null;   // REP: bootstrap replicates (plot-cluster, joint stock and foregone share)
const ZI={gap12:0,z250:1,s75std:2,s75shade:3,pfo:4};
function repShare(zoneId, option, p){
  if(zoneId==='gap12') return 0;      // bootstrap collapses where no cutting was observed; the rule-of-three bound is added to the upper limit
  const z=(p.baseline==='free')?'free':DATA.hz[zoneId], h=REP.zones[z]; if(!h) return 0;
  if(option===2) return interp(REP.tighten, h.F2[REPB], p.tighten);
  const cap=(option===1?0.40:p.opt3Cap/100)-p.tighten/100; return interp(REP.caps, h.F1[REPB], Math.max(cap,0.10));
}
function repVol(c){ return REP.src==='ras' ? c.vol[1]*REP.rf[REPB] : REP.stock[REPB][ZI[c.id]]*(c.af==null?1:c.af); }
function pct(a,q){ const s=a.filter(Number.isFinite).sort((x,y)=>x-y); if(!s.length) return null; const i=q*(s.length-1),lo=Math.floor(i),hi=Math.ceil(i); return s[lo]+(s[hi]-s[lo])*(i-lo); }
function bootAll(option, p, on, cls){
  if(!REP) return null;
  const K=['cost','pvCost','benefit','pvBenefit','retained','breakEven','bcr'], A={}; K.forEach(k=>A[k]=[]);
  for(let b=0;b<REP.B;b++){ REPB=b; const q=run(option,p,-1,on,cls);
    A.cost.push(q.cost);A.pvCost.push(q.pvCost);A.benefit.push(q.benefit);A.pvBenefit.push(q.pvBenefit);A.retained.push(q.retained);
    A.breakEven.push(q.breakEven===null?NaN:q.breakEven);A.bcr.push(q.cost>0?q.benefit/q.cost:NaN); }
  const lo={},hi={}; K.forEach(k=>{lo[k]=pct(A[k],0.025);hi[k]=pct(A[k],0.975);});
  let gap=false; const g=cls.filter(c=>c.id==='gap12');
  if(on.gap12 && g.length){ const a=run(option,p,2,{gap12:true},g), z=run(option,p,1,{gap12:true},g);
    ['cost','pvCost','benefit','pvBenefit','retained'].forEach(k=>{hi[k]+=a[k]-z[k];}); gap=(a.cost-z.cost)>0; }
  return {lo,hi,gap};
}
function foregoneShare(zoneId, option, p, idx0){
  if(idx0===-1) return repShare(zoneId, option, p);
  const idx=[1,0,2][idx0];   // harvest arrays are [point, lower, upper]
  const h = (p.baseline==='free' && zoneId!=='gap12') ? HV.free : HV[DATA.hz[zoneId]];
  // Zones with no observed cutting: the bootstrap interval collapses to zero, which is not an upper bound.
  // High estimate = outside-zone foregone share per unit of harvested area x rule-of-three upper limit on the share of plots harvested.
  if(h.h10[0]===0 && idx0===2){
    const f=HV.free; return rawShare(f,option,p,0)/f.h10[0] * (3/h.n_plots);
  }
  return rawShare(h,option,p,idx);
}
function priceOf(p){ return p.priceOverride>0 ? p.priceOverride : PB(p.sawMult,p.pulpMult,p.year).total; }
function capLabel(option,p){
  if(option===2) return 'max(40%, 1 − 13.8 / basal area)';
  return (((option===1?40:p.opt3Cap)-p.tighten)).toFixed(0)+'%';
}
function annuity(r, T){ r=r/100; return r===0 ? T : (1-Math.pow(1+r,-T))/r; }
let SPW=null;
function run(option, p, idx, on, cls){
  const out = {rows:[], cost:0, pvCost:0, retained:0, benefit:0, pvBenefit:0, areaHa:0, svc:0};
  const A = annuity(p.disc, p.horizon);
  const price = priceOf(p);
  const kEff = 1 - (p.defer/100) * Math.pow(1+p.disc/100, -10);   // share of cost and carbon that is not recovered by harvesting the deferred volume a decade later
  let carbonUnit = 0;
  for(const c of (cls||DATA.classes)){
    if(!on[c.id] || c.exempt) continue;
    const f = foregoneShare(c.id, option, p, idx) * p.scale;
    const foregone = (idx===-1 ? repVol(c) : c.vol[idx])*1e6 * f;                 // m3 per decade
    const zi = SPW && SPW[c.id] ? SPW[c.id] : null, pmz = zi ? zi.pm : 1, cmz = zi ? zi.cm : 1;
    const costYr = foregone/10 * price * pmz * kEff;
    const kept = foregone/10;
    const cu = kept * p.co2perM3 * cmz * (p.netShare/100) * kEff;      // Mg CO2 per yr counted
    const carbonYr = cu * p.scc; carbonUnit += cu;
    const svc = (c.id==='gap12' ? p.vGap : p.vRiparian) * c.area;
    out.rows.push({id:c.id, name:c.name, share:f, foregone, costYr, carbonYr, svcYr:svc, area:c.area});
    out.cost += costYr; out.retained += kept; out.benefit += carbonYr + svc; out.svc += svc; out.areaHa += c.area;
  }
  out.pvCost = out.cost*A; out.pvBenefit = out.benefit*A; out.A = A; out.price = price; out.carbonUnit = carbonUnit;
  out.breakEven = carbonUnit>0 ? Math.max(0, out.cost - out.svc)/carbonUnit : null;   // $ per Mg CO2 at which carbon and services equal cost
  return out;
}
if (typeof module !== 'undefined') module.exports = {setSPW:function(v){SPW=v;},bootAll,DATA, DEFAULTS, run, foregoneShare, annuity, HV, priceOf, PR_};
