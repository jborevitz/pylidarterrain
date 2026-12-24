import numpy as np, json, csv, base64, warnings, os
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.interpolate import RBFInterpolator
from skimage.morphology import skeletonize, remove_small_objects
from PIL import Image, ImageDraw
import rasterio, contourpy, shapely.geometry as sg, shapely, sys
warnings.simplefilter("ignore"); sys.setrecursionlimit(10000)
J="REPOS/"; O="VIEWER/"; S="SITE/"
EC,NC=653854.4375,5966604.315; Z0=1222.; rng=np.random.default_rng(3)
b64=lambda a: base64.b64encode(a.tobytes()).decode()
g=np.load(S+"ground.npy"); valid=np.isfinite(g); H,W=g.shape; X0,Y1=-114.5085,115.216
# ---------- skeleton -> polylines
def trace(sk,prune):
    sk=skeletonize(sk); K=np.ones((3,3))
    def branches(sk):
        n=nd.convolve(sk.astype(int),K.astype(int),mode="constant")-1; px=set(map(tuple,np.argwhere(sk))); node={p for p in px if n[p]!=2}
        nb=lambda p:[(p[0]+a,p[1]+b) for a in(-1,0,1) for b in(-1,0,1) if (a or b) and (p[0]+a,p[1]+b) in px]
        seen=set(); out=[]
        for s in node:
            for q in nb(s):
                if (s,q) in seen: continue
                path=[s,q]; 
                while path[-1] not in node:
                    c=[r for r in nb(path[-1]) if r!=path[-2] and r not in path[-4:]]
                    if not c: break
                    path.append(c[0])
                seen.add((path[-1],path[-2])); seen.add((s,q)); out.append(path)
        used={p for b in out for p in b}
        for p in px-used:   # closed loops
            if p in used: continue
            path=[p]; 
            while True:
                c=[r for r in nb(path[-1]) if r not in used and r not in path[-3:] and r not in set(path)]
                if not c: break
                path.append(c[0])
            used|=set(path); out.append(path+[p] if len(path)>8 else path)
        return out,n
    if prune:
        for _ in range(2):
            br,n=branches(sk); sk=sk.copy()
            for b in br:
                e=[n[b[0]]<=1,n[b[-1]]<=1]
                if len(b)<prune and sum(e)==1:
                    for p in b:
                        if n[p]<=2: sk[p]=0
            sk=skeletonize(sk)
    return [np.array(b,float) for b in branches(sk)[0] if len(b)>2]
def smooth(p,s): 
    if len(p)<5: return p
    q=nd.gaussian_filter1d(p,s,axis=0,mode="nearest"); q[0],q[-1]=p[0],p[-1]; return q
def link(L,maxd):
    L=[l for l in L]; 
    ends=lambda L:[(i,k,l[k]) for i,l in enumerate(L) for k in(0,-1)]
    while len(L)>1:
        E=ends(L); P=np.array([e[2] for e in E]); D=np.hypot(*(P[:,None]-P[None]).transpose(2,0,1)); own=np.array([e[0] for e in E]); D[own[:,None]==own[None]]=1e9
        i,j=np.unravel_index(D.argmin(),D.shape)
        if D[i,j]>maxd: break
        a,ka,_=E[i]; c,kc,_=E[j]; A=L[a] if ka==-1 else L[a][::-1]; C=L[c] if kc==0 else L[c][::-1]
        L=[l for q,l in enumerate(L) if q not in(a,c)]+[np.vstack([A,C])]
    return L
title=sg.Polygon([(653720,5966776),(655533,5966248),(655483,5965990),(655448,5965950),(653680,5966597)]); print("title ha",title.area/1e4)
# ---------- working contours
w=np.load("wc.npz"); ex=lambda c:653750+(c-336)*1750/1567; ny=lambda r:5966800-(r-112)*800/717
lv=[940,981,1002,1060,1100,1141,1172,1178.5,1192]
ds=rasterio.open(J+"pyterrainwind/data/snowy_monaro_dem30_mga55.tif"); A30=ds.read(1).astype(float)/10
def d30(E,N): q=~ds.transform*(np.asarray(E),np.asarray(N)); return nd.map_coordinates(A30,[q[1]-.5,q[0]-.5],order=3)
S_=nd.binary_opening(w["S"],np.ones((3,2)))|nd.binary_opening(w["S"],np.ones((2,3))); wc={l:[] for l in lv}
for nm,M,cand in (("P",w["P"],[981,1002,1178.5]),("S",S_,[940,1060,1100,1141,1172,1192])):
    M=remove_small_objects(nd.binary_closing(M,iterations=1),max_size=60 if nm=="S" else 25,connectivity=2)
    for b in trace(M,10):
        p=np.c_[ex(b[:,1]),ny(b[:,0])]
        if len(b)<(28 if nm=="S" else 8): continue
        zz=np.median(d30(p[:,0],p[:,1])); l=min(cand,key=lambda c:abs(c-zz)); wc[l].append(p); 
for l in lv:
    wc[l]=[smooth(p,3) for p in link(wc[l],38)]; wc[l]=[p for p in wc[l] if len(p)>25]
    ln=shapely.union_all([sg.LineString(p) for p in wc[l]]); q=np.vstack(wc[l]); print(l,"pieces",len(wc[l]),"m on title %.0f"%ln.intersection(title).length,"30m DEM sd %.1f med %.1f"%(d30(*q.T).std(),np.median(d30(*q.T))))
# ---------- creeks
c=np.load("creek_sk.npz"); p=c["p"]; JC=c["JC"]; WE=c["WE"]
sk=remove_small_objects(c["sk"],max_size=18,connectivity=2); cr=[np.c_[p[1]+b[:,1]*p[0],p[3]+b[:,0]*p[2]] for b in trace(sk,14)]
tj=cKDTree(JC[:,:2]); cr=[q for q in cr if np.median(tj.query(q)[0])>9]
near=title.buffer(260); cr=[smooth(q,2) for q in link([q for q in cr if near.intersects(sg.LineString(q))],42) ]
cr=[q for q in cr if sg.LineString(q).length>45]; print("creek lines",len(cr),"total km",sum(sg.LineString(q).length for q in cr)/1e3)
# ---------- trails
import xml.etree.ElementTree as ET
from pyproj import Transformer
tr=Transformer.from_crs(4326,28355,always_xy=True); U="{http://www.topografix.com/GPX/1/1}"; TR={}; WP={}
for k,f in (("mtb","avonside_mtb_trail.gpx"),("machine","avonside_trail_network.gpx")):
    r=ET.parse(J+"trails/examples/avonside_trails/trails/"+f).getroot(); X=lambda n:(*tr.transform(float(n.get("lon")),float(n.get("lat"))),float(n.find(U+"ele").text))
    TR[k]=[(t.find(U+"name").text,np.array([X(q) for q in t.iter(U+"trkpt")])) for t in r.iter(U+"trk")]; WP[k]=[(w_.find(U+"name").text,*X(w_)) for w_ in r.iter(U+"wpt")]
    for n_,q in TR[k]: print(k,n_,"%.0f m"%sg.LineString(q[:,:2]).length,"inside title",round(sg.LineString(q[:,:2]).intersection(title).length/sg.LineString(q[:,:2]).length,3))
tp=np.vstack([q for k in TR for _,q in TR[k]])
# ---------- DEM in AHD
rows=list(csv.DictReader(open(J+"pyterrainsol/tests/farm_grid3m_sample.csv"))); sm=np.array([[float(r[k]) for k in("easting","northing","elev_m_ahd")] for r in rows])
cp=np.vstack([np.c_[q[::9],np.full(len(q[::9]),l)] for l in lv for q in wc[l]])
con=np.vstack([sm,JC[::3],WE[:, :3],cp,tp[::2]]); _,u=np.unique(np.round(con[:,:2]/4),axis=0,return_index=True); con=con[u]
gs=5.; b=title.bounds; fx=np.arange(np.floor((b[0]-EC-260)/gs)*gs,b[2]-EC+260,gs); fy=np.arange(np.ceil((b[3]-NC+260)/gs)*gs,b[1]-NC-260,-gs); FX,FY=np.meshgrid(fx,fy)
F30=nd.gaussian_filter(d30(FX+EC,FY+NC),1.5)
smp=lambda F,e,n,o=1: nd.map_coordinates(F,[(fy[0]-np.atleast_1d(n))/gs,(np.atleast_1d(e)-fx[0])/gs],order=o,mode="nearest")
def corr(con,F,fade): 
    r=con[:,2]-smp(F,con[:,0]-EC,con[:,1]-NC); k=RBFInterpolator(con[:,:2]-[EC,NC],r,neighbors=48,smoothing=1,kernel="linear")(np.c_[FX.ravel(),FY.ravel()]).reshape(F.shape)
    dd=cKDTree(con[:,:2]-[EC,NC]).query(np.c_[FX.ravel(),FY.ravel()])[0].reshape(F.shape); return F+k*np.exp(-(dd/fade)**2)
_l=np.load("CACHE/lidar.npz"); _g=nd.gaussian_filter(_l["DEM"],.6); lz=lambda e,n: nd.map_coordinates(_g,[(_l["gy"][0]-n)/2.,(e-_l["gx"][0])/2.],order=1,mode="nearest")
AHD=lz(FX+EC,FY+NC); r=lz(sm[:,0],sm[:,1])-sm[:,2]; print("LiDAR ground minus repo 3 m samples: n %d median %.2f rms %.2f"%(len(r),np.median(r),np.sqrt((r**2).mean())))
for nm,q in (("Jacob's Creek profile",JC),("trail heights",tp)): r=lz(q[:,0],q[:,1])-q[:,2]; print(nm,"median %.2f rms %.2f"%(np.median(r),np.sqrt((r**2).mean())))
cw=contourpy.contour_generator(np.arange(653352,655900,2.),_l["gy"],nd.gaussian_filter(_l["DEM"],1.2))
for l in lv:
    old=np.vstack(wc[l]); new=[q for q in cw.lines(l) if len(q)>15]; dd=cKDTree(np.vstack(new)).query(old)[0]; print("contour",l,"traced vs LiDAR median %.1f m p90 %.1f"%(np.median(dd),np.percentile(dd,90))); wc[l]=[q for q in new if sg.LineString(q).intersection(title).length>40]
off=31.22; F=AHD+off
er=nd.binary_erosion(valid,iterations=4); yy,xx=np.where(er); s=rng.choice(len(yy),2500,False); dp=np.c_[X0+xx[s]*.5+.25+EC,Y1-yy[s]*.5-.25+NC,g[yy[s],xx[s]]]; F=corr(dp,F,110)
gi=((Y1-FY)/.5).astype(int); gj=((FX-X0)/.5).astype(int); ins=(gi>=0)&(gi<H)&(gj>=0)&(gj<W); e6=nd.binary_erosion(valid,iterations=6); ins[ins]=e6[gi[ins],gj[ins]]
def top(e,n):
    z=smp(F,e,n); i=((Y1-np.asarray(n))/.5).astype(int); j=((np.asarray(e)-X0)/.5).astype(int); ok=(i>=0)&(i<H)&(j>=0)&(j<W); ok[ok]&=valid[i[ok],j[ok]]; z=z.copy(); z[ok]=np.where(True,g[i[ok],j[ok]],0); return z
def drape(q,step,up,abs_=True):
    q=np.asarray(q,float)-([EC,NC] if abs_ else [0,0]); l=np.r_[0,np.cumsum(np.hypot(*np.diff(q,axis=0).T))]; t=np.linspace(0,l[-1],max(2,int(l[-1]/step)+1)); e=np.interp(t,l,q[:,0]); n=np.interp(t,l,q[:,1])
    return [round(float(v),1) for a in np.c_[e,n,top(e,n)-Z0+up] for v in a]
def clip(q,buf):
    x=sg.LineString(q).intersection(title.buffer(buf)); return [np.array(k.coords) for k in getattr(x,"geoms",[x]) if k.geom_type=="LineString" and k.length>12]
cr+=[np.array([(654526,5966298),(654550,5966311),(654573,5966342),(654604,5966354),(654656,5966384)],float),np.array([(654618,5966250),(654631,5966297),(654644,5966351),(654656,5966384)],float)]
L=dict(boundary=[drape(np.array(title.exterior.coords),6,1.2)],creeks=[drape(k,6,.7) for q in cr for k in clip(q,250)],jacob=[drape(smooth(JC[:,:2],1),5,.7)])
L["working"]=[dict(level=l,cls="priority" if l in(981,1002,1178.5) else "secondary",lines=[drape(k,6,.9) for q in wc[l] for k in clip(q,0)]) for l in lv]
sF=nd.gaussian_filter(AHD,1.); cg=contourpy.contour_generator(fx,fy,sF); L["contours"]=[dict(level=l,lines=[drape(k,8,.5,False) for q in cg.lines(l) for k in [a-[EC,NC] for a in clip(q+[EC,NC],120)]]) for l in range(int(sF.min()//10*10)+10,int(sF.max()),10)]
cg=contourpy.contour_generator(X0+.25+.5*np.arange(W),Y1-.25-.5*np.arange(H),np.ma.masked_invalid(nd.gaussian_filter(np.where(valid,g,np.nanmedian(g)),3)*np.where(valid,1,np.nan)))
L["fine"]=[drape(q,2,.12,False) for l in np.arange(1206,1228) for q in cg.lines(l) if sg.LineString(q).length>15]
pd=[("Pond P1141",654254,5966534),("Pond P1010",654546,5966448),("Eva's pond P981",654656,5966384),("Pump P962",654780,5966444),("Weir W1002",654524,5966298)]
L["trails"]=[dict(name=n_,kind=k,pts=drape(q[:,:2],3,.8)) for k in TR for n_,q in TR[k]]
L["turns"]=[dict(name=n_,kind=k,p=[round(e-EC,1),round(q-NC,1),round(float(top(np.array([e-EC]),np.array([q-NC]))[0]-Z0),1)]) for k in WP for n_,e,q,_ in WP[k]]
for n,e,q in pd: print(n,"AHD at point %.0f"%smp(AHD,e-EC,q-NC)[0])
L["points"]=[dict(name=n,kind="weir" if "Weir" in n else "pump" if "Pump" in n else "pond",p=[round(e-EC,1),round(q-NC,1),round(float(top(np.array([e-EC]),np.array([q-NC]))[0]-Z0),1)]) for n,e,q in pd]
L["weirs"]=[round(float(v),1) for e,n,_ in WE[:,:3] for v in (e-EC,n-NC,top(np.array([e-EC]),np.array([n-NC]))[0]-Z0)]
json.dump(L,open(O+"lines.json","w"),separators=(",",":"))
np.savez("dem8.npz",F=F,AHD=AHD,fx=fx,fy=fy)
# ---------- trees: crowns measured from the 2018 LiDAR; seen_2026 == "no" means the February 2026 drone scan shows nothing there
import pandas as pd
cm=np.load("chm.npy"); poly=[(22,31),(33,32),(47,35),(48.5,50),(54,57),(61,69),(51,72),(43,74),(30,73),(21,70),(18.5,62),(21,50)]; pad=sg.Polygon([(X0+70+a,Y1-70-b_) for a,b_ in poly])
D=pd.read_pickle("CACHE/crowns_typed.pkl"); D=D[shapely.contains_xy(title.buffer(230),D.easting.values,D.northing.values)&(D.seen_2026!="no")]; e,n=D.easting.values-EC,D.northing.values-NC; k=~shapely.contains_xy(pad,e,n); D,e,n=D[k],e[k],n[k]
near=(np.hypot(e+10,n+10)<130); o=np.lexsort((~near,D.type.values)); D,e,n,near=D.iloc[o],e[o],n[o],near[o]; ky=D.type.values*2+(~near); cutp=np.r_[0,np.flatnonzero(np.diff(ky))+1,len(D)]; groups=[dict(type=int(D.type.values[a]),near=bool(near[a]),start=int(a),end=int(b_)) for a,b_ in zip(cutp,cutp[1:])]; print(groups)
base=np.clip(D.crown_base_m.values,.12*D.height_m.values,.45*D.height_m.values)
json.dump(dict(n=len(D),k=6,groups=groups,d=b64(np.round(np.c_[e,n,top(e,n)-Z0,D.height_m.values,D.crown_diameter_m.values/2,base]*10).astype("<i2"))),open(O+"crowns.json","w")); print("crowns drawn",len(D),"near house",near.sum())
# ---------- grass tufts near the house
im=np.array(Image.open(O+"ground.jpg").convert("L")).astype(float); gl=nd.uniform_filter(im,5); n0=60000; e=rng.uniform(-95,80,n0); n=rng.uniform(-95,75,n0)
i=((Y1-n)/.125).astype(int); j=((e-X0)/.125).astype(int); ok=(i>=0)&(j>=0)&(i<im.shape[0])&(j<im.shape[1]); e,n,i,j=e[ok],n[ok],i[ok],j[ok]; l=gl[i,j]; ok=valid[i//4,j//4]&(l<135)&(l>25)&~shapely.contains_xy(pad.buffer(1.5),e,n)&(nd.maximum_filter(cm,3)[i//4,j//4]<.4)
e,n=e[ok][:26000],n[ok][:26000]; json.dump(dict(n=len(e),d=b64(np.round(np.c_[e,n,top(e,n)-Z0]*100).astype("<i2"))),open(O+"grass.json","w")); print("tufts",len(e))
# ---------- ground cover texture for the farm
tw,th=int(len(fx)*gs),int(len(fy)*gs); tx=fx[0]-gs/2+(np.arange(tw)+.5); ty=fy[0]+gs/2-(np.arange(th)+.5); TX,TY=np.meshgrid(tx,ty); cp_=np.load("CACHE/canopy.npz"); sgm=cp_["seg"]>0; mi=((TY+NC-cp_["y0"])/1.5).astype(int); mj=((TX+EC-cp_["x0"])/1.5).astype(int); ok=(mi>=0)&(mi<sgm.shape[0])&(mj>=0)&(mj<sgm.shape[1]); tr=np.zeros((th,tw)); tr[ok]=sgm[mi[ok],mj[ok]]; tr=nd.gaussian_filter(tr,1.6)
noise=lambda s:(lambda a:(a-a.mean())/a.std())(nd.gaussian_filter(rng.normal(size=(th,tw)),s)); k=(noise(1)*.35+noise(6)*.4+noise(30)*.5)[...,None]
grass=np.array([134,140,82])+k*np.array([13,10,9]); lit=np.array([92,88,58])+k*np.array([9,9,7]); tex=grass*(1-tr[...,None])+lit*tr[...,None]; Image.fromarray(np.clip(tex,0,255).astype(np.uint8)).save(O+"farm.jpg",quality=80)
st=json.load(open(O+"site.json")); st["farm"]=dict(w=len(fx),h=len(fy),x0=float(fx[0]),y1=float(fy[0]),res=gs,z=b64(np.round((F-Z0)*10).astype("<i2")),inside=b64(ins.astype(np.uint8))); st.pop("boundary",None); json.dump(st,open(O+"site.json","w"))
print({q:os.path.getsize(O+q)//1024 for q in os.listdir(O)})
fig=Image.new("RGB",(1900,1000),"white"); dr=ImageDraw.Draw(fig)
def pl(a,c,w=1): 
    a=np.array(a).reshape(-1,3); dr.line([((q[0]+200)*.95,(330-q[1])*.95) for q in a],fill=c,width=w)
for x in L["contours"]: [pl(a,(200,190,170) if x["level"]%50 else (140,110,70)) for a in x["lines"]]
for x in L["working"]: [pl(a,(20,120,50) if x["cls"]=="priority" else (120,200,140),3) for a in x["lines"]]
for a in L["creeks"]+L["jacob"]: pl(a,(30,90,220),2)
pl(L["boundary"][0],(200,60,20),4)
for x in L["trails"]: pl(x["pts"],(220,80,0) if x["kind"]=="mtb" else (90,40,140),2)
for x in L["points"]: a,b_=x["p"][:2]; dr.ellipse([(a+200)*.95-7,(330-b_)*.95-7,(a+200)*.95+7,(330-b_)*.95+7],fill=(210,30,120)); dr.text(((a+210)*.95,(330-b_)*.95),x["name"],fill=(0,0,0))
fig.save("map.png")
