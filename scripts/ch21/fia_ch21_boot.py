# Joint plot-cluster bootstrap for the Chapter 21 explorer: zone stock (volume share x design total) and foregone share together.
# Server side on firebreather. True coordinates are read in memory only; output is aggregates (no ids, no coordinates).
import glob, json, numpy as np, pandas as pd, rasterio
from osgeo import osr
D='/home/aaron/fia_data/'; J='/home/aaron/jobs/fia_ch21_20261214/'
F2M3=0.0283168; AC2HA=2.47105; FT2AC_TO_M2HA=0.229568; FLOOR=13.8; B=1000; SEED=20261214
tot=json.load(open(J+'fia_ch21_latest_total_AGG.json')); T=tot['total_Mm3']; SE=tot['total_se_Mm3']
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
tr=pd.read_csv(D+'ME_TREE.csv',usecols=['PLT_CN','SUBP','STATUSCD','DIA','TPA_UNADJ','VOLCFNET'],low_memory=False)
# stock universe: latest measurement, live net cubic volume, subplot scale x4 (as in fia_ch21_latest_total.py)
t2=tr[(tr.STATUSCD==1)&tr.VOLCFNET.notna()].copy(); t2['v']=t2.VOLCFNET*t2.TPA_UNADJ*F2M3*AC2HA*4
sv=t2.groupby(['PLT_CN','SUBP']).v.sum().reset_index().rename(columns={'PLT_CN':'fin'})
cs=c.merge(sv,on=['fin','SUBP'],how='left'); cs['v']=cs.v.fillna(0.0)
# harvest universe (as in fia_ch21_harvest.py)
c['p1']=c.fin.map(prev); c['remper']=c.fin.map(rem)
h=c[c.p1.notna()&c.remper.notna()&(c.remper>=2)&(c.remper<=12)].copy(); h['p1']=h.p1.astype('int64')
tr=tr[tr.DIA>=5.0].copy(); tr['ba']=0.005454*tr.DIA**2*tr.TPA_UNADJ*FT2AC_TO_M2HA*4
b1=tr[(tr.STATUSCD==1)&tr.PLT_CN.isin(set(h.p1))].groupby(['PLT_CN','SUBP']).ba.sum().reset_index().rename(columns={'PLT_CN':'p1','ba':'ba1'})
g=pd.read_csv(D+'ME_TREE_GRM_COMPONENT.csv',usecols=['TRE_CN','PLT_CN','DIA_BEGIN','SUBP_COMPONENT_AL_FOREST','SUBP_SUBPTYP_GRM_AL_FOREST'],low_memory=False)
g=g[g.SUBP_COMPONENT_AL_FOREST.isin(['CUT1','CUT2'])&(g.SUBP_SUBPTYP_GRM_AL_FOREST==1)&(g.DIA_BEGIN>=5.0)&g.PLT_CN.isin(set(h.fin))].copy()
tt=pd.read_csv(D+'ME_TREE.csv',usecols=['CN','SUBP'],low_memory=False); g=g.merge(tt,left_on='TRE_CN',right_on='CN',how='inner')
g['ba']=0.005454*g.DIA_BEGIN**2*6.018046*FT2AC_TO_M2HA*4
rm=g.groupby(['PLT_CN','SUBP']).ba.sum().reset_index().rename(columns={'PLT_CN':'fin','ba':'barem'})
h=h.merge(b1,on=['p1','SUBP'],how='left').merge(rm,on=['fin','SUBP'],how='left'); h['barem']=h.barem.fillna(0.0)
h=h[h.ba1.notna()&(h.ba1>0)].copy(); h['r']=np.minimum(h.barem/h.ba1,1.0); h['scale']=10.0/h.remper
# union of plots
plots=pd.Index(sorted(set(cs.fin)|set(h.fin))); n=len(plots); cs['pi']=plots.get_indexer(cs.fin); h['pi']=plots.get_indexer(h.fin)
CAPS=[round(x,2) for x in np.arange(0.10,0.951,0.05)]; TIGHT=list(range(0,31,5))
ZN={1:'gap12',2:'z250',3:'s75std',4:'s75shade',5:'pfo_exempt',6:'free'}
V=np.zeros((n,7)); gg=cs.groupby(['pi','cls']).v.sum().reset_index(); V[gg.pi.values,gg.cls.values]=gg.v.values
# per class harvest tables: columns = stock, harv, n, f1 caps..., f2 tighten...
Hn=['stock','harv','n']+['f1_%.2f'%x for x in CAPS]+['f2_%d'%x for x in TIGHT]
H={}
for k in (2,3,4,6):
    d=h[h.cls==k]; ba1=d.ba1.values; r=d.r.values; s=d.scale.values; bar=d.barem.values
    cols=[ba1,(bar>0)*s,np.ones(len(d))]+[np.maximum(0,r-cp)*ba1*s for cp in CAPS]+[np.maximum(0,r-np.clip(np.maximum(0.4,1-FLOOR/ba1)-t/100,0,1))*ba1*s for t in TIGHT]
    S=np.zeros((n,len(cols)))
    for j,col in enumerate(cols): np.add.at(S[:,j],d.pi.values,col)
    H[k]=S
rng=np.random.default_rng(SEED); out={'B':B,'seed':SEED,'n_union_plots':int(n),'caps':CAPS,'tighten':TIGHT,'unit':'plot-cluster bootstrap over union of located plots; stock = volume share x design total (total ~ Normal(T,SE)); foregone shares per decade, basal area basis'}
stock=np.zeros((B,6)); F1={k:np.zeros((B,len(CAPS))) for k in H}; F2={k:np.zeros((B,len(TIGHT))) for k in H}; H10=np.zeros((B,4))
tb=rng.normal(T,SE,B)
for b in range(B):
    cnt=np.bincount(rng.integers(0,n,n),minlength=n).astype(float)
    sv_=cnt@V; stock[b]=sv_[1:]/sv_[1:].sum()*tb[b]
    for i,k in enumerate(H):
        t=cnt@H[k]; den=t[0]
        F1[k][b]=t[3:3+len(CAPS)]/den; F2[k][b]=t[3+len(CAPS):]/den; H10[b,i]=t[1]/t[2]
cnt0=np.ones(n); sv0=cnt0@V; pt=sv0[1:]/sv0[1:].sum()*T
r6=lambda a: np.round(a,6).tolist()
out['stock_Mm3']={'point':[float(x) for x in pt],'order':[ZN[i] for i in range(1,7)],'reps':r6(stock)}
out['zones']={}
for i,k in enumerate(H):
    t=cnt0@H[k]
    out['zones'][ZN[k]]={'F1_pt':r6(t[3:3+len(CAPS)]/t[0]),'F2_pt':r6(t[3+len(CAPS):]/t[0]),'h10_pt':float(t[1]/t[2]),'F1':r6(F1[k]),'F2':r6(F2[k]),'h10':r6(H10[:,i])}
json.dump(out,open('/home/aaron/jobs/ch21_boot_20261215/fia_ch21_boot_AGG.json','w'))
ci=lambda a:[float(np.percentile(a,2.5)),float(np.percentile(a,97.5))]
print('BOOTDONE n_union',n,'stock pt',[round(float(x),2) for x in pt])
for j,nm in ZN.items(): print(nm,'stock 95%',[round(x,2) for x in ci(stock[:,j-1])])
print('z250 F1@0.40',out['zones']['z250']['F1_pt'][6],[round(x,4) for x in ci(F1[2][:,6])])
