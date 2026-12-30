"""Least-cost trail routing on a LiDAR bare-earth surface of any cell size (845 Avonside example).

Builds, from the bare-earth DEM and the title mask, everything the trail designs use:
smoothed ground, hillside slope, D8 flow accumulation (creeks = cells draining more than 0.8 ha),
the divide between Jacob's Creek and the south creek, the planned contour-swale levels, and a
16-direction, heading-aware routing graph (`build`) whose edge costs are:

  * length, rising with grade above a target and forbidden above a cap;
  * the bench-cut area for a tread of width w on the cross slope (cut face 1.5 V : 1 H);
  * a penalty where the grade breaks the half rule (grade > half the hillside slope);
  * per turn of 70 degrees or more ("landing"): T0 plus the cut for a level platform of
    diameter Dland, allowed only where the hillside is Sturn or less, cheaper on a swale level.

Cell size. Distances are in metres throughout. Steps between nodes stay 3 to 6.7 m long whatever the cell size
(STEP cells), so grades and turns mean the same thing on 1 m and 3 m ground; only the ground under them gets finer.

Inputs, by environment variable:
  AVONSIDE_DEM    npz with 'z' (m AHD, NaN = no data), 'e0' (west edge), 'n1' (north edge), 'res' (m), EPSG:28355.
                  The original 3 m file ('dem', 'dem_filled', 'e0', 'n1') also works.
  AVONSIDE_TITLE  npz with 'north' and 'south': the title's long sides as E, N points, west to east.
  AVONSIDE_FORDS  optional extra creek crossings, "E,N,radius;E,N,radius"
"""
import os
import numpy as np
from scipy import ndimage as ndi
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

HERE = os.path.dirname(os.path.abspath(__file__))
d = np.load(os.environ['AVONSIDE_DEM']); _t = np.load(os.environ['AVONSIDE_TITLE'])
res = float(d['res']) if 'res' in d else 3.0; dem = d['z' if 'z' in d else 'dem'].astype('float64')
e0,n1=float(d['e0']),float(d['n1']); STEP=max(1,int(round(3/res))); SMOOTH_M=float(os.environ.get('AVONSIDE_SMOOTH_M',3.0 if res>=3 else 1.5))
def fill(z):
    """Priority-flood pit filling with a tiny downhill gradient, so every cell drains."""
    import heapq
    H,W=z.shape; o=z.copy(); done=np.isnan(z); q=[]
    edge=ndi.binary_dilation(done,np.ones((3,3)))|(np.pad(np.zeros((H-2,W-2),bool),1,constant_values=True)); edge&=~done
    for i in np.flatnonzero(edge): heapq.heappush(q,(o.flat[i],i)); done.flat[i]=True
    while q:
        v,i=heapq.heappop(q); r,c=divmod(i,W)
        for a in (-1,0,1):
            for b in (-1,0,1):
                R,C=r+a,c+b
                if 0<=R<H and 0<=C<W and not done[R,C]: done[R,C]=True; o[R,C]=max(o[R,C],v+1e-5); heapq.heappush(q,(o[R,C],R*W+C))
    return o
demf=d['dem_filled'].astype('float64') if 'dem_filled' in d else fill(dem)
def rc(E,N): return (n1-np.asarray(N))/res-0.5, (np.asarray(E)-e0)/res-0.5
_E,_N=np.meshgrid(e0+(np.arange(dem.shape[1])+.5)*res,n1-(np.arange(dem.shape[0])+.5)*res)
title=(_N<np.interp(_E,*_t['north'].T))&(_N>np.interp(_E,*_t['south'].T))
zr=np.where(np.isnan(dem),demf,dem); zsm=ndi.gaussian_filter(zr,SMOOTH_M/res)
Ea,Eb,Na,Nb=654040,654830,5966250,5966600
ra,ca=[int(np.floor(v)) for v in rc(Ea,Nb)]; rb,cb=[int(np.ceil(v)) for v in rc(Eb,Na)]
zs=zsm[ra:rb,ca:cb]; Hc,Wc=zs.shape
gyy,gxx=np.gradient(zs,res); S=np.hypot(gxx,gyy); titc0=title[ra:rb,ca:cb]
EE,NN=np.meshgrid(e0+(np.arange(ca,cb)+0.5)*res, n1-(np.arange(ra,rb)+0.5)*res)
pad=int(180/res); R0,R1,C0,C1=ra-pad,rb+pad,ca-pad,cb+pad
zf=demf[R0:R1,C0:C1]; H,W=zf.shape
off=[(-1,-1),(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0),(1,1)]
best=np.full(zf.shape,-1); bsl=np.zeros(zf.shape)
for dr,dc in off:
    sh=np.full(zf.shape,np.nan)
    sh[max(0,-dr):H-max(0,dr), max(0,-dc):W-max(0,dc)]=zf[max(0,dr):H+min(0,dr), max(0,dc):W+min(0,dc)]
    s=np.nan_to_num((zf-sh)/(res*np.hypot(dr,dc)),nan=-1)
    idx=np.arange(zf.size).reshape(H,W)+dr*W+dc; m=s>bsl; bsl[m]=s[m]; best[m]=idx[m]
acc=np.ones(zf.size); bf=best.ravel()
for i in np.argsort(-zf,axis=None):
    if bf[i]>=0: acc[bf[i]]+=acc[i]
acc=acc.reshape(H,W)*res**2/1e4; accc=acc[pad:-pad,pad:-pad]
chan=acc>=0.8
EEw,NNw=np.meshgrid(e0+(np.arange(C0,C1)+0.5)*res, n1-(np.arange(R0,R1)+0.5)*res)
lab,nl=ndi.label(chan&~(np.hypot(EEw-654656,NNw-5966384)<25),structure=np.ones((3,3)))
def lab_at(E,N_):
    r,c=[int(round(v)) for v in rc(E,N_)]; r-=R0; c-=C0; k=int(round(12/res)); w=lab[r-k:r+k+1,c-k:c+k+1]; y,x=np.nonzero(w)
    return w[y,x][np.argmin(np.hypot(y-k,x-k))]
LJ,LS=lab_at(654254,5966534),lab_at(654524,5966298)
labf=lab.ravel(); first=np.zeros(zf.size,int)
for i in np.argsort(zf,axis=None):
    if labf[i]>0: first[i]=labf[i]
    elif bf[i]>=0: first[i]=first[bf[i]]
first=first.reshape(H,W)[pad:-pad,pad:-pad]; _jac=first==LJ; sou=first==LS
divide=_jac&ndi.binary_dilation(sou,np.ones((3,3))); dist_div=ndi.distance_transform_edt(~divide)*res
structs={'P1141':(654254,5966534,1140.9),'P1010':(654546,5966448,1009.7),'P981':(654656,5966384,980.7),'W1002':(654524,5966298,1001.2),'P962':(654780,5966444,962.3)}
P=structs; L13=(654425.5,5966402.5,1066.4)
dirs=[(a*STEP,b*STEP) for a,b in [(0,1),(-1,2),(-1,1),(-2,1),(-1,0),(-2,-1),(-1,-1),(-1,-2),(0,-1),(1,-2),(1,-1),(2,-1),(1,0),(2,1),(1,1),(1,2)]]
ang=np.array([np.degrees(np.arctan2(-dr,dc)) for dr,dc in dirs]); nD=16; NC=Hc*Wc; NN_=NC*nD
levels=[981.0,1002.0,1060.0,1100.0,1141.0]
swale=np.zeros_like(zs,bool)
for lv in levels: swale|=np.abs(zs-lv)<0.75
def cut_area(w,cross,bs=1.5):
    h=w*cross/np.maximum(1-cross/bs,1e-6); return 0.5*w*h
def build(ok,gmax=0.15,w=1.2,Dland=4.5,Sturn=0.55,kc=2.0,gt=0.08,T0=120.,cellpen=None,swale_turn=0.3):
    idx=np.arange(NC).reshape(Hc,Wc); okp=np.pad(ok,2*STEP,constant_values=False)
    rows=[];cols=[];vals=[]; pen=np.zeros(NC) if cellpen is None else cellpen.ravel()
    for k,(dr,dc) in enumerate(dirs):
        L=res*np.hypot(dr,dc)
        src=idx[max(0,-dr):Hc-max(0,dr), max(0,-dc):Wc-max(0,dc)].ravel()
        dst=idx[max(0,dr):Hc+min(0,dr), max(0,dc):Wc+min(0,dc)].ravel()
        rs,cs_=np.divmod(src,Wc); sweep=np.ones(src.size,bool)
        for a in range(min(0,dr),max(0,dr)+1):
            for b in range(min(0,dc),max(0,dc)+1): sweep&=okp[rs+2*STEP+a,cs_+2*STEP+b]
        z1=zs.ravel()[src]; z2=zs.ravel()[dst]; g=np.abs(z2-z1)/L
        Sm=0.5*(S.ravel()[src]+S.ravel()[dst]); cross=np.sqrt(np.maximum(Sm**2-g**2,0))
        valid=sweep&(g<=gmax)&(cross<1.1)
        cost=L*(1+0.15*np.maximum(0,(g-gt)/0.01)+kc*cut_area(w,cross)+0.5*((g>0.5*Sm)&(g>0.05))+pen[dst])
        same=np.zeros(src.size,bool)
        for lv in levels: same|=(np.abs(z1-lv)<0.75)&(np.abs(z2-lv)<0.75)
        cost=np.where(same,np.minimum(cost,L*(1+pen[dst])),cost)
        rows.append(NN_+src[valid]*nD+k); cols.append(dst[valid]*nD+k); vals.append(cost[valid])
    Sc=S.ravel(); cells=np.arange(NC)[ok.ravel()]
    land=T0+kc*(np.pi*(Dland/2)**2)*(Dland*Sc[cells]/3); land=np.where(swale.ravel()[cells],land*swale_turn,land)
    for j in range(nD):
        for k in range(nD):
            dth=abs((ang[k]-ang[j]+180)%360-180)
            if dth<=23: tc=np.full(cells.size,0.01)
            elif dth<=46: tc=np.full(cells.size,2.0)
            elif dth<=68: tc=np.full(cells.size,6.0)
            else: tc=np.where(Sc[cells]<=Sturn,land,np.inf)
            m=np.isfinite(tc); rows.append(cells[m]*nD+j); cols.append(NN_+cells[m]*nD+k); vals.append(tc[m])
    return csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(2*NN_,2*NN_))
def near(E,N_,rad): return np.hypot(EE-E,NN-N_)<rad
dt_title=ndi.distance_transform_edt(titc0)*res; dt_chan=ndi.distance_transform_edt(~(accc>=0.8))*res
_fords=[tuple(float(v) for v in q.split(',')) for q in os.environ.get('AVONSIDE_FORDS','').split(';') if q]
open_pts=_fords+[(P['P1141'][0],P['P1141'][1],14),(P['P1010'][0],P['P1010'][1],14),(P['W1002'][0],P['W1002'][1],16),(P['P981'][0],P['P981'][1],30),(P['P962'][0],P['P962'][1],20)]
ok=titc0&(dt_title>4.5)&(dt_chan>4.5)
for (E_,N__,rad) in open_pts: ok|=near(E_,N__,rad)&titc0
def path_from(pred,node):
    out=[]
    while node>=0: out.append(node); node=pred[node]
    return out[::-1]
def cells_of(nodes):
    cs=[(n%NN_)//nD for n in nodes]; return np.array([c for i,c in enumerate(cs) if i==0 or c!=cs[i-1]])
def tcells(name,rad,zlo,zhi,mask=None):
    E,N_,_=P[name]; m=near(E,N_,rad)&ok&(zs>=zlo)&(zs<=zhi)
    if mask is not None: m&=mask
    return np.where(m.ravel())[0]
st=tcells('P1141',12,1141.2,1144); tN=tcells('P1010',12,1010.2,1013); tS=tcells('W1002',14,1001.8,1005)
tP962=np.where((near(*P['P962'][:2],16)&ok&(zs>=963)&(zs<=966)).ravel())[0]
def leg2(start_cells,targets,okm,T0=70):
    G=build(okm,T0=T0)
    d_,p_,_=dijkstra(G,indices=[NN_+c*nD+k for c in start_cells for k in range(nD)],return_predecessors=True,min_only=True)
    inn=d_[:NN_].reshape(NC,nD); tc=targets[np.argmin(inn[targets].min(1))]
    if not np.isfinite(inn[tc].min()): return None
    return cells_of(path_from(p_,tc*nD+int(np.argmin(inn[tc]))))
def legs_of(p,win=3,thr=100):
    r,c=np.divmod(p,Wc); E=EE[r,c].astype(float); Nn=NN[r,c].astype(float)
    hd=np.degrees(np.arctan2(Nn[win:]-Nn[:-win],E[win:]-E[:-win])); brk=[0]; i=0
    while i < len(hd)-win:
        if abs((hd[i+win]-hd[i]+180)%360-180)>=thr: j=i+win; brk.append(j); i=j+win
        else: i+=1
    brk.append(len(p)-1); return sorted(set(brk))
def pathlen(p):
    r,c=np.divmod(p,Wc); E=EE[r,c]; Nn=NN[r,c]; return np.r_[0,np.cumsum(np.hypot(np.diff(E),np.diff(Nn)))]
