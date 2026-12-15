# Statewide Chapter 21 map prep. Raster of regulatory classes only (no FIA data, no coordinates of plots).
import numpy as np, rasterio, json
from rasterio.windows import Window
from rasterio.transform import Affine
from osgeo import osr
J='/home/aaron/jobs/fia_ch21_20261214/'
src=rasterio.open(J+'zone.vrt'); H,W=src.height,src.width
Hc,Wc=H//30*30,W//30*30
X0,Y0=336160.0,5324800.0
# rank codes: 0 not mapped forest, 1 forest outside Ch21 zones, 2 GAP 1-2, 3 forested wetland exempt, 4 75 ft shade only, 5 75 ft standard, 6 250 ft
lut=np.zeros(256,np.uint8); lut[6]=1; lut[1]=2; lut[5]=3; lut[4]=4; lut[3]=5; lut[2]=6
o60=np.zeros((Hc//6,Wc//6),np.uint8); o150=np.zeros((Hc//15,Wc//15),np.uint8)
S=3000
for r0 in range(0,Hc,S):
    h=min(S,Hc-r0); a=lut[src.read(1,window=Window(0,r0,Wc,h))]
    o60[r0//6:(r0+h)//6]=a.reshape(h//6,6,Wc//6,6).max(axis=(1,3))
    o150[r0//15:(r0+h)//15]=a.reshape(h//15,15,Wc//15,15).max(axis=(1,3))
    print('strip',r0,flush=True)
np.save(J+'map_150m_rank.npy',o150)
cm={0:(244,239,224,255),1:(207,227,198,255),2:(123,63,152,255),3:(232,163,61,255),4:(143,211,232,255),5:(27,158,158,255),6:(11,60,138,255)}
with rasterio.open(J+'ME_ch21_zones_60m_utm19.tif','w',driver='GTiff',height=o60.shape[0],width=o60.shape[1],count=1,dtype='uint8',crs='EPSG:32619',
        transform=Affine(60,0,X0,0,-60,Y0),compress='deflate',tiled=True,nodata=None) as d:
    d.write(o60,1); d.write_colormap(1,cm)
    d.update_tags(ns='classes',values='0 not mapped forest; 1 forest outside Chapter 21 zones; 2 GAP 1-2; 3 forested wetland exempt; 4 75 ft shade only; 5 75 ft standard; 6 250 ft zone. Block maximum of 10 m cells, so zone lines are widened.')
# zoom windows from the 5 km block counts
cnt=np.load(J+'zgrid_counts.npy').astype(float); nr,nc=cnt.shape[:2]; k=4
lim=cnt[...,[2,3,4]].sum(-1); fo=cnt[...,1:].sum(-1)
best=[]
sc=np.full((nr,nc),-1.0)
for i in range(nr-k+1):
    for j in range(nc-k+1):
        f=fo[i:i+k,j:j+k].sum()
        if f>0.7*k*k*250000: sc[i,j]=lim[i:i+k,j:j+k].sum()/f
picks=[]
ii,jj=np.meshgrid(np.arange(nr),np.arange(nc),indexing='ij')
xw=X0+jj*5000.0; yw=Y0-ii*5000.0     # window top-left in UTM 19N
regions=[xw<430000, (xw>=430000)&(yw>5150000), (xw>=430000)&(yw<=5150000)]   # west, north, east and south
for m in regions:
    t=np.where(m,sc,-1.0); i,j=np.unravel_index(np.argmax(t),t.shape); picks.append((int(i),int(j),float(t[i,j])))
ct=osr.CoordinateTransformation(osr.SpatialReference(),osr.SpatialReference())
s=osr.SpatialReference(); s.ImportFromEPSG(32619); s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
g=osr.SpatialReference(); g.ImportFromEPSG(4326); g.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
ct=osr.CoordinateTransformation(s,g)
Z={}; info=[]
for n,(i,j,sh) in enumerate(picks):
    a=lut[src.read(1,window=Window(j*500,i*500,k*500,k*500))]
    x0=X0+j*500*10.0; y0=Y0-i*500*10.0
    Z[f'z{n}']=a; Z[f'xy{n}']=np.array([x0,y0])
    lo,la=ct.TransformPoint(x0+10000,y0-10000)[:2]
    info.append({'panel':n,'limited_share_pct':round(100*sh,2),'center_lon':round(lo,3),'center_lat':round(la,3),'x0':x0,'y0':y0})
np.savez_compressed(J+'map_zoom_10m.npz',**Z)
tot=cnt.sum(axis=(0,1)); 
res={'cells_by_class_10m':{n:int(tot[c]) for n,c in zip(['gap12','z250','s75std','s75shade','pfo_exempt','free'],range(1,7))},'zoom':info,'shape60':list(o60.shape),'shape150':list(o150.shape),'origin':[X0,Y0]}
json.dump(res,open(J+'map_prep_AGG.json','w'),indent=1); print(json.dumps(res,indent=1)); print('MAPPREPDONE')
