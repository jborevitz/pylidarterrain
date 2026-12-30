"""Re-run the bike trail (design 3) and a single 1.2 m machine line, P1141 to Eva's pond, on whatever DEM trail_routing loads.

    AVONSIDE_DEM=... AVONSIDE_TITLE=... python route_on_dem.py OUT.npz
"""
import sys
from trail_routing import *

to = np.where((near(*P['P981'][:2],14)&ok&(zs>=981.6)&(zs<=985)).ravel())[0]
DES = {'mtb': dict(gmax=.20,w=.30,Dland=3.,Sturn=.65,gt=.10,T0=70.), 'machine': dict(gmax=.15,w=1.2,Dland=4.5,Sturn=.55,gt=.08,T0=120.)}
out = dict(chan=accc>=.8, ok=ok, res=res, e0=e0+ca*res, n1=n1-ra*res)
for name, kw in DES.items():
    for tag, pen in (('ridge',.02*np.maximum(0,dist_div-30)),('free',None)):
        G=build(ok,cellpen=pen,**kw)
        d_,p_,_=dijkstra(G,indices=[NN_+c*nD+k for c in st for k in range(nD)],return_predecessors=True,min_only=True); del G
        inn=d_[:NN_].reshape(NC,nD); tc=to[np.argmin(inn[to].min(1))]
        if not np.isfinite(inn[tc].min()): print(name,tag,'no route'); continue
        p=cells_of(path_from(p_,tc*nD+int(np.argmin(inn[tc])))); r,c=np.divmod(p,Wc); E,N,z=EE[r,c],NN[r,c],zs[r,c]
        seg=np.hypot(np.diff(E),np.diff(N)); s=np.r_[0,np.cumsum(seg)]; g=(z[:-1]-z[1:])/seg; b=np.array(legs_of(p)[1:-1]); Sp=S[r,c]
        bench=np.sum(seg*cut_area(kw['w'],np.sqrt(np.maximum(Sp[1:]**2-g**2,0)))); land=np.sum(np.pi*(kw['Dland']/2)**2*kw['Dland']*Sp[b]/3)
        print('%-8s %-5s res %.0f m: length %4.0f m, turns %2d, mean grade %.1f%%, max %.1f%%, steepest hillside at a turn %.0f%%, bench %.0f m3, turns %.0f m3, creek cells crossed %d'%(name,tag,res,s[-1],len(b),100*(z[0]-z[-1])/s[-1],100*np.abs(g).max(),100*Sp[b].max(),bench,land,(accc[r,c]>=.8).sum()),flush=True)
        out[f'{name}_{tag}']=np.c_[E,N,z]; out[f'{name}_{tag}_turns']=b
np.savez(sys.argv[1],**out)
