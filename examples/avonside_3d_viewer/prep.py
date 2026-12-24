import json, base64, numpy as np, csv, rasterio, warnings
from scipy import ndimage as nd
from PIL import Image, ImageDraw
warnings.simplefilter("ignore")
O="VIEWER/"; J="REPOS/"
R=np.load("rast.npz"); cx,cy=float(R["cx"]),float(R["cy"]); X0=float(R["x0"])-cx; Y1=float(R["y1"])-cy; Z0=1222.0
d=np.load("dem05.npy"); m=np.isnan(d)
def fill(a,bad):
    ii=nd.distance_transform_edt(bad,return_distances=False,return_indices=True); return a[tuple(ii)]
f=fill(d,m); low=f<nd.median_filter(f,41)-2.0; low=nd.binary_dilation(low,iterations=2); f=fill(f,m|low)
op=nd.grey_opening(f,(17,17)); hi=nd.binary_dilation((f-op)>0.8,iterations=2)
# smooth fill of removed objects
g=np.where(hi,np.nan,f); w=np.isfinite(g)*1.; s=nd.gaussian_filter(np.where(w>0,g,0),4)/np.maximum(nd.gaussian_filter(w,4),1e-6)
g=np.where(hi,np.where(nd.gaussian_filter(w,4)>.01,s,op),f); g=nd.gaussian_filter(g,.7)
H,W=g.shape; valid=~m; valid=nd.binary_closing(np.pad(valid,8),iterations=6)[8:-8,8:-8]
print("ground",g[valid].min(),g[valid].max(),"object cells",(hi&valid).mean())
np.save("ground.npy",np.where(valid,g,np.nan))
# points
P=np.load("pts.npz"); x,y,z,c=P["x"],P["y"],P["z"],P["c"][:,0]
r=.125; TW,TH=int(W*.5/r),int(H*.5/r)
i=((Y1-y)/r).astype(int).clip(0,TH-1); j=((x-X0)/r).astype(int).clip(0,TW-1); k=i*TW+j
n=np.bincount(k,minlength=TW*TH); t=np.bincount(k,c,minlength=TW*TH)/np.maximum(n,1)
t=fill(t.reshape(TH,TW),(n==0).reshape(TH,TW)); Image.fromarray(t.astype(np.uint8)).save(O+"ground.jpg",quality=82)
gi=nd.map_coordinates(g,[(Y1-y)/.5-.5,(x-X0)/.5-.5],order=1,mode="nearest"); h=z-gi
poly=[(22,31),(33,32),(47,35),(48.5,50),(54,57),(61,69),(51,72),(43,74),(30,73),(21,70),(18.5,62),(21,50)]
im=Image.new("L",(W,H)); ImageDraw.Draw(im).polygon([((70+a)*2,(70+b)*2) for a,b in poly],fill=1); pad=np.array(im)>0
onpad=pad[((Y1-y)/.5).astype(int).clip(0,H-1),((x-X0)/.5).astype(int).clip(0,W-1)]
q=(h>.35)&(h<30)&~onpad; idx=np.where(q)[0]; print("above ground pts",len(idx),"heights",np.percentile(h[idx],[50,95,99.9]),"dropped on pad",((h>.35)&onpad).sum())
v=.15; key=((x[idx]-X0)//v).astype(np.int64)*4000000+((Y1-y[idx])//v).astype(np.int64)*1000+(h[idx]//v).astype(np.int64)
_,u=np.unique(key,return_index=True); idx=idx
rng=np.random.default_rng(1)
if len(idx)>650000: idx=np.sort(rng.choice(idx,650000,False))
print("kept",len(idx))
xyz=np.round(np.c_[x[idx],y[idx],z[idx]-Z0]*100).astype("<i2"); hh=np.clip(h[idx]*10,0,255).astype(np.uint8)
b=lambda a: base64.b64encode(a.tobytes()).decode()
json.dump(dict(n=len(idx),xyz=b(xyz),grey=b(c[idx]),h=b(hh)),open(O+"trees.json","w"))
G=np.where(valid,np.round((g-Z0)*100),-32768).astype("<i2")
# farm: 30 m DEM (decimetres), 3 m samples, boundary mask
ds=rasterio.open(J+"pyterrainwind/data/snowy_monaro_dem30_mga55.tif"); A=ds.read(1).astype(float)/10
def dem30(E,N):
    q=~ds.transform*(np.asarray(E),np.asarray(N)); return nd.map_coordinates(A,[q[1]-.5,q[0]-.5],order=3)
rows=list(csv.DictReader(open(J+"pyterrainsol/tests/farm_grid3m_sample.csv")))
E=np.array([float(a["easting"]) for a in rows]);N=np.array([float(a["northing"]) for a in rows]);Z=np.array([float(a["elev_m_ahd"]) for a in rows])
print("30m minus 3m lidar samples: median %.2f sd %.2f"%(np.median(dem30(E,N)-Z),np.std(dem30(E,N)-Z)), "n",len(Z))
ii=((Y1-(N-cy))/.5).astype(int); jj=((E-cx-X0)/.5).astype(int); ok=(ii>=0)&(ii<H)&(jj>=0)&(jj<W); ok[ok]&=valid[ii[ok],jj[ok]]
of=g[ii[ok],jj[ok]]-Z[ok]; print("drone minus LiDAR AHD: n",ok.sum(),"median %.2f range %.2f..%.2f"%(np.median(of),of.min(),of.max())); off=float(np.median(of))
mask=np.load(J+"pylandgraze/data/farm_part_id.npy",allow_pickle=False)>=0
from pyproj import Transformer
a_=np.load(J+"pychannelform/data/slga/avonside_slga_soc_4tile.npz",allow_pickle=False); tm=a_["_title_mask_30m"].astype(bool); T_=a_["_v1_30m_transform"]
tr=Transformer.from_crs(28355,4326,always_xy=True); my,mx=np.where(mask); sub=rng.choice(len(my),6000,False)
sE0=653690.5; best=[]
for de in range(-12,13):
  for dn in range(-12,13):
    e0=sE0-3*mx.min()+3*de; n0=N.max()+3*my.min()+3*dn
    ri=np.round((n0-N)/3).astype(int); ci=np.round((E-e0)/3).astype(int); o=(ri>=0)&(ri<mask.shape[0])&(ci>=0)&(ci<mask.shape[1]); hit=(mask[ri[o],ci[o]]).sum()/len(E)
    lo,la=tr.transform(e0+3*mx[sub],n0-3*my[sub]); cc=((lo-T_[2])/T_[0]).astype(int).clip(0,tm.shape[1]-1); rc=((la-T_[5])/T_[4]).astype(int).clip(0,tm.shape[0]-1)
    best.append((hit+tm[rc,cc].mean(),hit,tm[rc,cc].mean(),de,dn,e0,n0))
best.sort(reverse=True); print("mask registration",best[:3]); e0,n0=best[0][5:]
yy,xx=np.where(mask); hull_e=e0+3*xx; hull_n=n0-3*yy
print("farm E",hull_e.min()-cx,hull_e.max()-cx,"N",hull_n.min()-cy,hull_n.max()-cy)
# farm terrain on 10 m grid
gs=10.; fx=np.arange(np.floor((hull_e.min()-cx-350)/gs)*gs,hull_e.max()-cx+350,gs); fy=np.arange(np.ceil((hull_n.max()-cy+350)/gs)*gs,hull_n.min()-cy-350,-gs)
FX,FY=np.meshgrid(fx,fy); F=dem30(FX+cx,FY+cy)+off
# correct towards LiDAR samples and drone surface
from scipy.interpolate import RBFInterpolator, griddata
vs=nd.binary_erosion(valid,iterations=3); a,bb=np.where(vs); s=rng.choice(len(a),1500,False); a,bb=a[s],bb[s]; px=X0+bb*.5+.25; py=Y1-a*.5-.25
pts=np.r_[np.c_[E-cx,N-cy],np.c_[px,py]]; res=np.r_[Z+off,g[a,bb]]-(dem30(pts[:,0]+cx,pts[:,1]+cy)+off)
rb=RBFInterpolator(pts,res,neighbors=40,smoothing=5,kernel="linear"); corr=rb(np.c_[FX.ravel(),FY.ravel()]).reshape(F.shape)
dd=nd.distance_transform_edt  # fade correction away from data
occ=np.zeros(F.shape,bool); occ[((fy[0]-pts[:,1])/gs).round().astype(int).clip(0,len(fy)-1),((pts[:,0]-fx[0])/gs).round().astype(int).clip(0,len(fx)-1)]=1
F+=corr*np.exp(-(dd(~occ)*gs/150)**2)
# inside flag: grid nodes covered by drone data
gi=((Y1-FY)/.5).astype(int); gj=((FX-X0)/.5).astype(int); ins=(gi>=0)&(gi<H)&(gj>=0)&(gj<W); er=nd.binary_erosion(valid,iterations=6); ins[ins]=er[gi[ins],gj[ins]]
# boundary outline
import rasterio.features as rf, shapely.geometry as sg
T=rasterio.transform.Affine(3,0,e0-1.5-cx,0,-3,n0+1.5-cy); sh=max((sg.shape(s) for s,v in rf.shapes(mask.astype(np.uint8),mask=mask,transform=T)),key=lambda s:s.area)
br=sh.simplify(4); print("farm area ha",sh.area/1e4,"pts",len(br.exterior.coords))
def hz(px,py): return float(nd.map_coordinates(F,[[(fy[0]-py)/gs],[(px-fx[0])/gs]],order=1)[0])
bd=[]
C=list(br.exterior.coords)
for (x1,y1),(x2,y2) in zip(C,C[1:]):
    n=max(1,int(np.hypot(x2-x1,y2-y1)//8))
    for t in range(n):
        u,vv=x1+(x2-x1)*t/n,y1+(y2-y1)*t/n; zz=hz(u,vv); I,Jj=int((Y1-vv)/.5),int((u-X0)/.5)
        if 0<=I<H and 0<=Jj<W and valid[I,Jj]: zz=max(zz,g[I,Jj])
        bd+= [round(u,1),round(vv,1),round(zz-Z0+1.5,1)]
site=dict(z0=Z0,e0=cx,n0=cy,off=off,ground=dict(w=W,h=H,x0=X0,y1=Y1,res=.5,z=b(G)),
 farm=dict(w=len(fx),h=len(fy),x0=float(fx[0]),y1=float(fy[0]),res=gs,z=b(np.round((F-Z0)*10).astype("<i2")),inside=b(ins.astype(np.uint8))),boundary=bd)
json.dump(site,open(O+"site.json","w"))
import os; print({q:os.path.getsize(O+q)//1024 for q in os.listdir(O)})
