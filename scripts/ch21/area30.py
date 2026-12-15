import rasterio, numpy as np
f='/old/tingru/home_offload_20261119/cardinal_archive_20261009/conus_hcs_products/standing_value_v6/value_cog/value_ME_30m_2022_v6.tif'
s=rasterio.open(f); print(s.crs,s.res,s.shape,s.nodata)
n=0;tot=0.0
for _,w in s.block_windows(1):
    a=s.read(1,window=w).astype('float64')
    m=np.isfinite(a)&(a>0)
    if s.nodata is not None: m&=(a!=s.nodata)
    n+=int(m.sum()); tot+=float(a[m].sum())
A=n*s.res[0]*s.res[1]
print('valued cells',n,'area_Mha',A/1e10,'sum_value_Busd',tot*(s.res[0]*s.res[1]/4046.8564)/1e9,'mean_usd_ha',tot*2.47105/n)
