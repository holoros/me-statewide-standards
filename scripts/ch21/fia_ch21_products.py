# Statewide product mix and carbon per m3 from FIA (EVALID 232401). No coordinates used; aggregates only.
import json, numpy as np, pandas as pd
D='/home/aaron/fia_data/'; J='/home/aaron/jobs/fia_ch21_20261214/'
FT3=0.0283168; LB=1/2204.62; C2CO2=44.0/12.0
asg=pd.read_csv(D+'ME_POP_PLOT_STRATUM_ASSGN.csv',usecols=['PLT_CN','EVALID']); ok=set(asg[asg.EVALID==232401].PLT_CN)
cols=['CN','PREV_TRE_CN','PLT_CN','SPCD','STATUSCD','DIA','TPA_UNADJ','VOLCFNET','VOLCSNET','VOLBFNET','CARBON_AG']
t=pd.read_csv(D+'ME_TREE.csv',usecols=cols,low_memory=False)
def grp(s):
    if s in (12,91,94,95,97,98): return 'spruce_fir'
    if s==129: return 'white_pine'
    if s==125: return 'red_pine'
    if s==261: return 'hemlock'
    if s in (241,71): return 'cedar_larch'
    if s in (741,742,743,746): return 'aspen_poplar'
    if s in (316,315,317,319): return 'maple_red'
    if s==318: return 'maple_sugar'
    if s==371: return 'birch_yellow'
    if s in (375,372,379): return 'birch_white'
    if s in (833,837,806,809): return 'oak_red'
    if s in (802,832): return 'oak_white'
    if s in (541,543,544): return 'ash'
    if s==531: return 'beech'
    return 'other_hw' if s>=300 else 'other_sw'
t['g']=t.SPCD.map(grp)
def agg(df,w):
    out={}
    for k,d in df.groupby('g'):
        ww=d[w].values
        out[k]=dict(n=int(len(d)),vol_m3=float((ww*d.VOLCFNET.fillna(0)*FT3).sum()),saw_m3=float((ww*d.VOLCSNET.fillna(0)*FT3).sum()),
                    mbf=float((ww*d.VOLBFNET.fillna(0)).sum()/1000.0),co2=float((ww*d.CARBON_AG.fillna(0)*LB*C2CO2).sum()))
    tot={m:sum(v[m] for v in out.values()) for m in ('vol_m3','saw_m3','mbf','co2')}; tot['n']=sum(v['n'] for v in out.values())
    return out,tot
lv=t[(t.PLT_CN.isin(ok))&(t.STATUSCD==1)&(t.DIA>=5)].copy()
live,live_t=agg(lv,'TPA_UNADJ')
g=pd.read_csv(D+'ME_TREE_GRM_COMPONENT.csv',usecols=['TRE_CN','PLT_CN','DIA_BEGIN','SUBP_TPAREMV_UNADJ_AL_FOREST','SUBP_COMPONENT_AL_FOREST','SUBP_SUBPTYP_GRM_AL_FOREST'],low_memory=False)
g=g[g.PLT_CN.isin(ok)&g.SUBP_COMPONENT_AL_FOREST.isin(['CUT1','CUT2'])&(g.SUBP_SUBPTYP_GRM_AL_FOREST==1)&(g.DIA_BEGIN>=5)]
cur=t[['CN','PREV_TRE_CN']].dropna().astype('int64'); pv=t[['CN','g','VOLCFNET','VOLCSNET','VOLBFNET','CARBON_AG']].rename(columns={'CN':'PCN'})
c=g.merge(cur,left_on='TRE_CN',right_on='CN',how='inner').merge(pv,left_on='PREV_TRE_CN',right_on='PCN',how='inner')
vol_na=float(c.VOLCFNET.isna().mean())
cut,cut_t=agg(c,'SUBP_TPAREMV_UNADJ_AL_FOREST')
res=dict(evalid=232401,live=live,live_total=live_t,cut=cut,cut_total=cut_t,cut_rows=int(len(c)),cut_volcfnet_missing_share=vol_na,
 note='live: STATUSCD 1, DIA>=5, latest plot in EVALID; cut: GRM CUT1/CUT2, SUBPTYP 1, DIA_BEGIN>=5, attributes from tree record; weights TPA_UNADJ (live) and TPAREMV_UNADJ (cut). Aggregates only, statewide.')
json.dump(res,open(J+'fia_ch21_products_AGG.json','w'),indent=1); print('PRODDONE',len(lv),len(c),vol_na)
