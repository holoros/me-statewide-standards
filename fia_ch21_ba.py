# Chapter 21 retention floor check: live basal area of FIA subplots inside mapped LSOG cells, by definition.
# Server side on firebreather. True coordinates are read and used in memory only; the output is aggregates (no ids, no coordinates).
import glob, json, subprocess, numpy as np, pandas as pd, rasterio
from osgeo import osr
D='/home/aaron/fia_data/'; J='/home/aaron/jobs/fia_ch21_20261214/'
FT2AC_TO_M2HA=0.229568; FLOOR=13.8; CAPFLOOR=FLOOR/0.6   # 13.8 m2/ha; BA at which a 40% BA removal reaches the floor (23.0)
# LSOG flags VRT, band 1 = flags_calibrated (bit 0 fixed deadwood ... bit 5 CORE4 cut 3), nodata 65535; band 6 = extrapolation flag
# north-up gdalwarp copies (bands 1 and 6) of the original tiles; see warp_defs.sh
# ---- located subplots -> latest measurement (same route as fia_ch21_latest_total.py) ----
asg=pd.read_csv(D+'ME_POP_PLOT_STRATUM_ASSGN.csv',usecols=['PLT_CN','EVALID']); ok=set(asg[asg.EVALID==232401].PLT_CN)
CH=glob.glob('/home/aaron/restricted/cardinal/fs/scratch/PUOM0008/crsfaaron/fia_locator/case_study/ME/chunks/*.csv')
c=pd.concat([pd.read_csv(f,usecols=['PLT_CN','SUBP','TRUE.LAT','TRUE.LON']) for f in CH],ignore_index=True).dropna(); c['PLT_CN']=c.PLT_CN.astype('int64')
pl=pd.read_csv(D+'ME_PLOT.csv',usecols=['CN','PREV_PLT_CN','INVYR','PLOT_STATUS_CD'],low_memory=False).dropna(subset=['CN']); pl['CN']=pl.CN.astype('int64')
nxt={int(p):int(cn) for cn,p in zip(pl.CN,pl.PREV_PLT_CN) if pd.notna(p)}; stat=dict(zip(pl.CN,pl.PLOT_STATUS_CD))
def last(p):
    k=0
    while p in nxt and k<10: p=nxt[p]; k+=1
    return p
fin={int(o):last(int(o)) for o in c.PLT_CN.unique()}; c['fin']=c.PLT_CN.map(fin)
src=osr.SpatialReference(); src.ImportFromEPSG(4326); src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
dst=osr.SpatialReference(); dst.ImportFromEPSG(32619); dst.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
ct=osr.CoordinateTransformation(src,dst)
xy=[tuple(ct.TransformPoint(lo,la)[:2]) for la,lo in zip(c['TRUE.LAT'],c['TRUE.LON'])]
z=rasterio.open(J+'zone.vrt'); c['cls']=np.array([v[0] for v in z.sample(xy)],dtype=int)
f=rasterio.open(J+'defs_nu/flags.vrt'); fl=np.array([v for v in f.sample(xy,indexes=[1,2])],dtype=np.int64); del xy
c['flag']=fl[:,0]; c['extrap']=fl[:,1]; del fl
c=c[c.fin.isin(ok)&c.fin.map(stat).eq(1)&(c.cls>0)].copy()
# ---- subplot basal area, live trees 5.0 in and larger, m2 per ha ----
tr=pd.read_csv(D+'ME_TREE.csv',usecols=['PLT_CN','SUBP','STATUSCD','DIA','TPA_UNADJ'])
tr=tr[(tr.STATUSCD==1)&(tr.DIA>=5.0)&tr.PLT_CN.isin(set(c.fin))].copy()
tr['ba']=0.005454*tr.DIA**2*tr.TPA_UNADJ*FT2AC_TO_M2HA*4   # TPA_UNADJ is per plot (4 subplots); x4 gives the subplot fixed-area value
sb=tr.groupby(['PLT_CN','SUBP']).ba.sum().reset_index().rename(columns={'PLT_CN':'fin'})
c=c.merge(sb,on=['fin','SUBP'],how='left'); c['ba']=c.ba.fillna(0.0)
plots=c.fin.unique(); n=len(plots); c['pi']=c.fin.map({p:i for i,p in enumerate(plots)})
mapped=(c.flag!=65535)
defs=['fixed_deadwood','DACF_crosswalk','base_card','height_dropped','max_diameter','CORE4_cut3']
sets={'all_mapped_forest':mapped}
for b,nm in enumerate(defs): sets[nm]=mapped&(((c.flag.values>>b)&1)==1)
sets_lim={k:v&c.cls.isin([2,3]) for k,v in sets.items()}      # inside harvest-limited zones (250 ft, 75 ft standard)
rng=np.random.default_rng(20261214); B=4000; draws=rng.integers(0,n,(B,n))
def summ(mask,label,nozero=False):
    m=mask.values&((c.ba.values>0) if nozero else True)
    if m.sum()<20: return {'n_subplots':int(m.sum()),'n_plots':int(len(set(c.pi.values[m]))),'note':'below release floor of 20 subplots'}
    ba=c.ba.values[m]; pi=c.pi.values[m]
    # per-plot sufficient stats for bootstrap
    S=np.zeros((n,6)); np.add.at(S[:,0],pi,1); np.add.at(S[:,1],pi,ba); np.add.at(S[:,2],pi,ba<FLOOR); np.add.at(S[:,3],pi,ba<CAPFLOOR)
    # plot-mean BA (stand-scale proxy): share of plots whose mean over their LSOG subplots is below the floor
    pm=S[:,1]/np.maximum(S[:,0],1); has=S[:,0]>0
    def st(ix):
        s=S[ix].sum(axis=0); pmm=pm[ix][has[ix]]
        return [s[1]/s[0], 100*s[2]/s[0], 100*s[3]/s[0], 100*np.mean(pmm<FLOOR) if len(pmm) else np.nan]
    pt=st(np.arange(n)); bs=np.array([st(d) for d in draws])
    keys=['mean_ba_m2ha','pct_subplots_below_13.8','pct_subplots_below_23.0','pct_plotmeans_below_13.8']
    out={'n_subplots':int(m.sum()),'n_plots':int(has.sum()),'ba_quantiles_m2ha_p10_p50_p90':[float(x) for x in np.percentile(ba,[10,50,90])]}
    for k,p,i in zip(keys,pt,range(4)): out[k]=[float(p),float(np.nanpercentile(bs[:,i],2.5)),float(np.nanpercentile(bs[:,i],97.5))]
    return out
res={'unit':'live basal area, trees >= 5.0 in, FIA subplot fixed area (m2 ha-1); plot-cluster bootstrap 4000 draws seed 20261214; floor 13.8 m2 ha-1 (60 ft2 ac-1); 23.0 = BA where a 40% basal area removal reaches the floor','n_plots_latest':int(n),'n_subplots_latest':int(len(c)),'n_subplots_flag_nodata':int((~mapped).sum())}
for scope,S_ in [('all_zones',sets),('harvest_limited_zones',sets_lim)]:
    res[scope]={k:summ(v,k) for k,v in S_.items()}
res['all_zones_nozero']={k:summ(v,k,True) for k,v in sets.items()}
res['extrapolated_cells_share_of_mapped_subplots_pct']=float(100*c.extrap[mapped].eq(1).mean())
json.dump(res,open(J+'fia_ch21_ba_AGG.json','w'),indent=1)
print(json.dumps(res,indent=1))
