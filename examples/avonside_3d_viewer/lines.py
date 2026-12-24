import numpy as np, csv, json
from PIL import Image
from scipy import ndimage as nd, optimize as op
from scipy.spatial import cKDTree
from skimage.morphology import skeletonize, remove_small_objects
from pyproj import Transformer
J="REPOS/"; EC,NC=653854.4375,5966604.315
rd=lambda p: np.array(Image.open(J+p).convert("RGB")).astype(float)
tr=Transformer.from_crs(4326,28355,always_xy=True)
pr=list(csv.DictReader(open(J+"pychannelform/tests/jacobs_creek_profile.csv"))); pe,pn=tr.transform([float(r["lon"]) for r in pr],[float(r["lat"]) for r in pr]); pz=[float(r["elev_m_ahd"]) for r in pr]
JC=np.c_[pe,pn,pz]; we=list(csv.DictReader(open(J+"pylandstore/tests/jacobs_creek_weirs.csv"))); a,b=tr.transform([float(r["lon"]) for r in we],[float(r["lat"]) for r in we]); WE=np.c_[a,b,[float(r["crest_elev_m"]) for r in we]]
print("Jacob's",JC[0],JC[-1],len(JC))
A=rd("pylandstore/docs/weir_siting.png")[559:1002,209:1256]
# line = locally darker and bluer than surroundings
blue=A[...,2]-A[...,0]; lum=A.mean(2)
hi=lum-nd.median_filter(lum,11); hb=blue-nd.median_filter(blue,11)
d=(hi<-14)&(blue>12)&(hb>-25)
wm=np.zeros(d.shape,bool); wm[375:,:330]=1   # legend
for (y,x,r) in ((744,653,12),(752,709,12),(786,754,17),(759,804,20),(746,859,24),(813,704,17)): 
    yy,xx=np.ogrid[:d.shape[0],:d.shape[1]]; wm|=(yy-(y-559))**2+(xx-(x-209))**2<r*r
d&=~wm; d=remove_small_objects(nd.binary_closing(d,np.ones((3,3))),max_size=14,connectivity=2); sk=skeletonize(d); yy,xx=np.where(sk); print("skeleton px",len(yy))
# register: extents from title polygon corners in panel a, then refine on Jacob's Creek profile
A0=rd("pylandstore/docs/weir_siting.png")
s0=(655533-653720)/1010; p0=[s0,653720-(239-209)*s0,-s0,5966776+(59-53)*s0]
def err(p): 
    t=cKDTree(np.c_[p[1]+xx*p[0],p[3]+yy*p[2]]); q=t.query(JC[::2,:2])[0]; return np.minimum(q,12).mean()+3000*abs(p[0]-s0)**1*0.02+3000*abs(p[0]+p[2])*.02
best=min((op.minimize(err,[p0[0]*(1+k),p0[1]+u,p0[2]*(1+k),p0[3]+v],method="Nelder-Mead",options=dict(maxiter=500,initial_simplex=None)) for k in (-.01,0,.01) for u in (-15,0,15) for v in (-15,0,15)),key=lambda r:r.fun); p=best.x
q=cKDTree(np.c_[p[1]+xx*p[0],p[3]+yy*p[2]]).query(JC[:,:2])[0]; print("start",p0,"fit",p,"dist to profile median %.1f p90 %.1f m"%(np.median(q),np.percentile(q,90)))
np.savez("creek_sk.npz",sk=sk,p=p,JC=JC,WE=WE)
o=A.copy(); o[sk]=[255,0,255]; Image.fromarray(o.astype(np.uint8)).resize((2094,886),0).save("sk.png")
# ---- working contours and points
B=rd("pylandstore/docs/contour_siting.png"); ex=lambda c:653750+(c-336)*1750/(1903-336); ny=lambda r:5966800-(r-112)*800/(829-112)
B=B[:924]; near=lambda c,t:(np.abs(B-np.array(c)).max(2)<t)
sep={}
for n,c,t in (("pond",(212,38,122),25),("pump",(43,108,176),25),("weir",(224,123,0),25)):
    L,k=nd.label(near(c,t)); sz=nd.sum(L>0,L,range(1,k+1)); sep[n]=[(ex(x),ny(y)) for i,(y,x) in enumerate(nd.center_of_mass(L>0,L,range(1,k+1))) if sz[i]>150]; print(n,np.round(sep[n]).tolist())
L,k=nd.label(near((242,186,0),40)); sz=nd.sum(L>0,L,range(1,k+1)); sp=[(ex(x),ny(y)) for i,(y,x) in enumerate(nd.center_of_mass(L>0,L,range(1,k+1))) if sz[i]>60]; print("spillways",len(sp))
json.dump(dict(points=sep,spill=sp),open("points.json","w"))
P=(B[...,1]-B[...,0]>65)&(B[...,1]<150)&(B[...,0]<60); S=near((102,194,138),34)
np.savez("wc.npz",P=P,S=S); Image.fromarray((np.dstack([P*255,S*255,P*0]).astype(np.uint8))).save("wc.png")
