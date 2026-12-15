# Empirical harvest behavior and Chapter 21 foregone removal from FIA remeasured subplots, by zone class.
# Server side on firebreather. True coordinates are read in memory only; output is aggregates (no ids, no coordinates).
import glob, json, numpy as np, pandas as pd, rasterio
from osgeo import osr
D='/home/aaron/fia_data/'; J='/home/aaron/jobs/fia_ch21_20261214/'
FT2AC_TO_M2HA=0.229568; FLOOR=13.8
asg=pd.read_csv(D+'ME_POP_PLOT_STRATUM_ASSGN.csv',usecols=['PLT_CN','EVALID']); ok=set(asg[asg.EVALID==232401].PLT_CN)
CH=glob.glob('/home/aaron/restricted/cardinal/fs/scratch/PUOM0008/crsfaaron/fia_locator/case_study/ME/chunks/*.csv')
c=pd.concat([pd.read_csv(f,usecols=['PLT_CN','SUBP','TRUE.LAT','TRUE.LON']) for f in CH],ignore_index=True).dropna(); c['PLT_CN']=c.PLT_CN.astype('int64')
pl=pd.read_csv(D+'ME_PLOT.csv',usecols=['CN','PREV_PLT_CN','INVYR','PLOT_STATUS_CD','REMPER'],low_memory=False).dropna(subset=['CN']); pl['CN']=pl.CN.astype('int64')
nxt={int(p):int(cn) for cn,p in zip(pl.CN,pl.PREV_PLT_CN) if pd.notna(p)}; stat=dict(zip(pl.CN,pl.PLOT_STATUS_CD))
prev={int(cn):int(p) for cn,p in zip(pl.CN,pl.PREV_PLT_CN) if pd.notna(p)}; rem=dict(zip(pl.CN,pl.REMPER))
def last(p):
    k=0
    while p in nxt and k<10: p=nxt[p]; k+=1
    return p
fin={int(o):last(int(o)) for o in c.PLT_CN.unique()}; c['fin']=c.PLT_CN.map(fin)
src=osr.SpatialReference(); src.ImportFromEPSG(4326); src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
dst=osr.SpatialReference(); dst.ImportFromEPSG(32619); dst.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
ct=osr.CoordinateTransformation(src,dst)
xy=[tuple(ct.TransformPoint(lo,la)[:2]) for la,lo in zip(c['TRUE.LAT'],c['TRUE.LON'])]
z=rasterio.open(J+'zone.vrt'); c['cls']=np.array([v[0] for v in z.sample(xy)],dtype=int); del xy
c=c[c.fin.isin(ok)&c.fin.map(stat).eq(1)&(c.cls>0)].copy()
c['p1']=c.fin.map(prev); c['remper']=c.fin.map(rem)
c=c[c.p1.notna()&c.remper.notna()&(c.remper>=2)&(c.remper<=12)].copy(); c['p1']=c.p1.astype('int64')
tr=pd.read_csv(D+'ME_TREE.csv',usecols=['PLT_CN','SUBP','STATUSCD','DIA','TPA_UNADJ'],low_memory=False)
tr=tr[tr.DIA>=5.0].copy(); tr['ba']=0.005454*tr.DIA**2*tr.TPA_UNADJ*FT2AC_TO_M2HA*4
b1=tr[(tr.STATUSCD==1)&tr.PLT_CN.isin(set(c.p1))].groupby(['PLT_CN','SUBP']).ba.sum().reset_index().rename(columns={'PLT_CN':'p1','ba':'ba1'})
g=pd.read_csv(D+'ME_TREE_GRM_COMPONENT.csv',usecols=['TRE_CN','PLT_CN','DIA_BEGIN','SUBP_COMPONENT_AL_FOREST','SUBP_SUBPTYP_GRM_AL_FOREST'],low_memory=False)
g=g[g.SUBP_COMPONENT_AL_FOREST.isin(['CUT1','CUT2'])&(g.SUBP_SUBPTYP_GRM_AL_FOREST==1)&(g.DIA_BEGIN>=5.0)&g.PLT_CN.isin(set(c.fin))].copy()
tt=pd.read_csv(D+'ME_TREE.csv',usecols=['CN','SUBP'],low_memory=False); g=g.merge(tt,left_on='TRE_CN',right_on='CN',how='inner')
g['ba']=0.005454*g.DIA_BEGIN**2*6.018046*FT2AC_TO_M2HA*4   # design TPA 6.018046 per subplot tree, x4 as for live trees
rm=g.groupby(['PLT_CN','SUBP']).ba.sum().reset_index().rename(columns={'PLT_CN':'fin','ba':'barem'})
c=c.merge(b1,on=['p1','SUBP'],how='left').merge(rm,on=['fin','SUBP'],how='left'); c['barem']=c.barem.fillna(0.0)
c=c[c.ba1.notna()&(c.ba1>0)].copy(); c['r']=np.minimum(c.barem/c.ba1,1.0); c['scale']=1.0; RP=[float(x) for x in np.percentile(c.remper,[0,10,25,50,75,90,100])]
plots=c.fin.unique(); n=len(plots); c['pi']=c.fin.map({p:i for i,p in enumerate(plots)})
CAPS=[round(x,2) for x in np.arange(0.10,0.951,0.05)]; TIGHT=list(range(0,31,5))
ZN={1:'gap12',2:'z250',3:'s75std',4:'s75shade',5:'pfo_exempt',6:'free'}
rng=np.random.default_rng(20261214); B=2000; draws=rng.integers(0,n,(B,n))
def stats(m):
    d=c[m]; ba1=d.ba1.values; r=d.r.values; s=d.scale.values; pi=d.pi.values; bar=d.barem.values
    cols={}
    cols['stock']=ba1; cols['harv']=(bar>0)*s; cols['n']=np.ones(len(d)); cols['remba']=bar*s; cols['harvba']=(bar>0)*ba1*s
    for cp in CAPS: cols['f1_%.2f'%cp]=np.maximum(0,r-cp)*ba1*s
    for t in TIGHT: cols['f2_%d'%t]=np.maximum(0,r-np.clip(np.maximum(0.4,1-FLOOR/ba1)-t/100,0,1))*ba1*s
    names=list(cols); S=np.zeros((n,len(names)))
    for j,k in enumerate(names): np.add.at(S[:,j],pi,cols[k])
    def st(ix):
        t=S[ix].sum(axis=0); st_=t[names.index('stock')]
        o={k:t[j]/st_ for j,k in enumerate(names) if k.startswith('f') or k=='remba'}
        o['h10']=t[names.index('harv')]/t[names.index('n')]; o['int_harv']=t[names.index('remba')]/t[names.index('harvba')] if t[names.index('harvba')]>0 else np.nan
        return o
    pt=st(np.arange(n)); keys=list(pt); bs=np.array([[st(dr)[k] for k in keys] for dr in draws[:500]])
    out={'n_subplots':int(len(d)),'n_plots':int((S[:,names.index('n')]>0).sum()),'mean_ba1_m2ha':float(ba1.mean()),'ba1_p10_p50_p90':[float(x) for x in np.percentile(ba1,[10,50,90])],'opt2_cap_mean':float(np.mean(np.maximum(0.4,1-FLOOR/ba1)))}
    out['harvested_subplot_removal_fraction_p25_p50_p75']=[float(x) for x in np.percentile(r[bar>0],[25,50,75])] if (bar>0).sum()>=20 else None
    out['stats']={k:[float(pt[k]),float(np.nanpercentile(bs[:,i],2.5)),float(np.nanpercentile(bs[:,i],97.5))] for i,k in enumerate(keys)}
    return out
res={'unit':'per decade, subplot fixed area, live trees >= 5 in, basal area basis (m2 ha-1); removal = STATUSCD 3 trees on the latest measurement; stock = live BA at previous measurement; NOT scaled (scale=1, each entry treated as one decade; lower bound on foregone share when REMPER<10); 95% interval from plot-cluster bootstrap (500 of the 4000 seeded draws); caps are removal shares of previous BA','n_plots':int(n),'n_subplots':int(len(c)),'caps':CAPS,'tighten':TIGHT}
for k,nm in ZN.items():
    m=(c.cls==k).values
    res[nm]=stats(m) if m.sum()>=20 else {'n_subplots':int(m.sum()),'note':'below release floor'}
res['remper_pctiles_0_10_25_50_75_90_100']=RP
res['all']=stats(np.ones(len(c),bool))
json.dump(res,open(J+'fia_ch21_harvest_noscale_AGG.json','w'),indent=1); print('HARVDONE',n,len(c))
