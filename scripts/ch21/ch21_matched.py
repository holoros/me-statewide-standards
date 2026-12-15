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
c=c[c.ba1.notna()&(c.ba1>0)].copy(); c['r']=np.minimum(c.barem/c.ba1,1.0); c['scale']=10.0/c.remper

cd=pd.read_csv(D+'ME_COND.csv',usecols=['PLT_CN','CONDID','OWNGRPCD','FORTYPCD','SLOPE','PHYSCLCD','COUNTYCD'],low_memory=False)
cd=cd[cd.CONDID==1].drop_duplicates('PLT_CN').rename(columns={'PLT_CN':'p1'}); cd['p1']=cd.p1.astype('int64')
c=c.merge(cd,on='p1',how='left')
c['own']=np.where(c.OWNGRPCD.isin([10,20]),0,np.where(c.OWNGRPCD==30,1,2))
ft=c.FORTYPCD.fillna(0)
c['ftg']=np.where(ft.between(100,199),0,np.where(ft.between(400,999),1,2)); c.loc[ft==0,'ftg']=2
c['slp']=np.where(c.SLOPE.fillna(0)>=15,1,0); c['wet']=np.where(c.PHYSCLCD.fillna(20)>=30,1,0)
c['cty']=c.COUNTYCD.fillna(0).astype(int)
q=np.quantile(c.ba1,[1/3,2/3]); c['bac']=np.digitize(c.ba1,q)
c['y_rem']=c.barem*c.scale; c['y_harv']=(c.barem>0)*c.scale/c.scale  # occurrence in window
c['y_ex']=np.maximum(0,c.r-0.40)*c.ba1*c.scale; c['y_ba']=c.ba1
plots=c.fin.unique(); n=len(plots); pi=c.fin.map({p:i for i,p in enumerate(plots)}).values
rng=np.random.default_rng(20261215); B=1000; W=rng.multinomial(n,np.ones(n)/n,size=B)  # plot counts per draw
SPECS={'coarse':['own','ftg','bac'],'fine':['own','ftg','bac','slp','wet','cty']}
ZC={'z250':[2],'s75std':[3],'s75shade':[4],'rule_zones':[2,3,4],'pfo_exempt_placebo':[5]}
YS=['y_rem','y_harv','y_ex']
def est(w, zmask, fmask, keyid, ny):
    # w: subplot weights (plot count); returns ATT matched difference per y and matched share
    wz=w*zmask; wf=w*fmask; K=keyid.max()+1
    sz=np.bincount(keyid,wz,K); sf=np.bincount(keyid,wf,K); ok=(sz>0)&(sf>0)
    out=[]
    for y in ny:
        mz=np.bincount(keyid,wz*y,K)/np.maximum(sz,1e-9); mf=np.bincount(keyid,wf*y,K)/np.maximum(sf,1e-9)
        tot=sz[ok].sum()
        out+= [ (sz[ok]*mz[ok]).sum()/tot, (sz[ok]*mf[ok]).sum()/tot ] if tot>0 else [np.nan,np.nan]
    out.append(sz[ok].sum()/max(sz.sum(),1e-9)); return out
res={'unit':'per decade (scaled 10/REMPER), subplot fixed area; y_rem = basal area removed as share of nothing: m2 ha-1 removed; y_harv = share of subplots with any cut; y_ex = m2 ha-1 removed above 40% cap. Difference = zone minus matched forest outside zones (ATT, coarsened exact matching). 95% interval: plot-cluster bootstrap, 1000 draws.','specs':SPECS}
Y=[c[y].values for y in YS]
for sp,cols in SPECS.items():
    key=c[cols].astype(int).astype(str).agg('_'.join,axis=1); keyid=pd.factorize(key)[0]
    for zn,cl in ZC.items():
        zmask=c.cls.isin(cl).values.astype(float); fmask=(c.cls==6).values.astype(float)
        if zmask.sum()<20: continue
        w0=np.bincount(pi,minlength=n)[pi].astype(float)*0+1.0
        pt=est(w0,zmask,fmask,keyid,Y)
        bs=np.array([est(W[b][pi].astype(float),zmask,fmask,keyid,Y) for b in range(B)])
        r={'n_zone_subplots':int(zmask.sum()),'n_zone_plots':int(len(set(pi[zmask>0]))),'share_zone_subplots_matched':float(pt[-1])}
        for j,y in enumerate(YS):
            d=bs[:,2*j]-bs[:,2*j+1]
            r[y]={'zone':float(pt[2*j]),'matched_outside':float(pt[2*j+1]),'diff':float(pt[2*j]-pt[2*j+1]),'diff_ci95':[float(np.nanpercentile(d,2.5)),float(np.nanpercentile(d,97.5))],'ratio':float(pt[2*j]/pt[2*j+1]) if pt[2*j+1]>0 else None,'ratio_ci95':[float(np.nanpercentile(bs[:,2*j]/np.where(bs[:,2*j+1]>0,bs[:,2*j+1],np.nan),2.5)),float(np.nanpercentile(bs[:,2*j]/np.where(bs[:,2*j+1]>0,bs[:,2*j+1],np.nan),97.5))]}
        res.setdefault(sp,{})[zn]=r
json.dump(res,open(J.replace('fia_ch21_20261214','ch21_match_20261215')+'ch21_matched_AGG.json','w'),indent=1); print('MATCHDONE',n,len(c))
