# Grid the CONUS standing value v7 (public Zenodo 10.5281/zenodo.23110262) onto the Chapter 21 0.002 deg map grid.
# Output: value density (USD ha-1, 2020 USD, forest pixels only) and CV, packed into one RGBA PNG; plus zone totals. No FIA data used.
import json, numpy as np, rasterio
from rasterio.warp import reproject, Resampling
from rasterio.transform import Affine
from PIL import Image
W='/home/aaron/jobs/ch21_stockraster_20261215/'; A='/home/aaron/jobs/ch21_aoi_20261215/'
m=json.load(open(A+'aoi_meta.json')); lon0,lat1,st,nc,nr=m['lon0'],m['lat1'],m['step'],m['ncol'],m['nrow']
dst_t=Affine(st,0,lon0,0,-st,lat1)
def grid(fn):
    s=rasterio.open(W+fn); out=np.full((nr,nc),np.nan,dtype='float32')
    reproject(rasterio.band(s,1),out,src_transform=s.transform,src_crs=s.crs,src_nodata=np.nan,dst_transform=dst_t,dst_crs='EPSG:4326',dst_nodata=np.nan,resampling=Resampling.nearest)
    return out
v=grid('2026-10-02_conus-value-v7-2022-240m_DATA.tif')*2.47105   # USD ha-1
cv=grid('2026-10-02_conus-value-cv-v7-2022-240m_DATA.tif')
ok=np.isfinite(v)&(v>0)
print('cells with value',int(ok.sum()),'of',nr*nc,'mean USD/ha',float(np.nanmean(v[ok])),'max',float(np.nanmax(v[ok])),'p99',float(np.nanpercentile(v[ok],99)))
print('CV in Maine cells: unique',np.unique(np.round(cv[ok],3))[:10],'mean',float(np.nanmean(cv[ok])))
STEP=0.5; q=np.where(ok,np.clip(np.round(v/STEP),1,65535),0).astype(np.uint32)
cvq=np.where(ok,np.clip(np.round(np.nan_to_num(cv)*400),0,255),0).astype(np.uint8)
rgba=np.zeros((nr,nc,4),dtype=np.uint8); rgba[...,0]=(q>>8)&255; rgba[...,1]=q&255; rgba[...,2]=cvq; rgba[...,3]=255
Image.fromarray(rgba,'RGBA').save(W+'aoi_c_value_cv.png',optimize=False)
# zone totals on the grid (same calibration as the page): fractions from the two zone PNGs
a=np.asarray(Image.open(A+'aoi_a_z250_s75std_s75shade.png').convert('RGB')).astype(float)/255
b=np.asarray(Image.open(A+'aoi_b_gap_pfo_forest.png').convert('RGB')).astype(float)/255
lat=lat1-(np.arange(nr)+0.5)*st; cell_ha=(st*111320.0)*(st*111320.0*np.cos(np.radians(lat)))/1e4; cell_ha=cell_ha[:,None]*np.ones((1,nc))
cal=m['exact_ha']; gh=m['grid_ha']
res={'step_usd_ha':STEP,'cv_scale':400,'note':'RGBA: R,G = value density (uint16 x 0.5 USD ha-1), B = CV x 400, A = 255; value 0 = no data'}
names=['z250','s75std','s75shade','gap12','pfo','forest']; fr={'z250':a[...,0],'s75std':a[...,1],'s75shade':a[...,2],'gap12':b[...,0],'pfo':b[...,1],'forest':b[...,2]}
vz=np.nan_to_num(v)
res['zone_value_USD']={}; res['zone_area_ha']={}; res['zone_value_density_USD_ha']={}
for k in names:
    ha=fr[k]*cell_ha*(cal[k]/gh[k]); val=(ha*vz).sum(); hav=(ha*ok).sum()
    res['zone_value_USD'][k]=float(val); res['zone_area_ha'][k]=float(ha.sum()); res['zone_value_density_USD_ha'][k]=float(val/hav) if hav>0 else None
    print(k,'value $M',round(val/1e6,1),'area ha',round(ha.sum()),'density $/ha',round(val/hav,1) if hav>0 else None)
res['mean_cv']=float(np.nanmean(cv[ok]))
json.dump(res,open(W+'ch21_valuegrid_AGG.json','w'),indent=1); print('GRIDDONE')
