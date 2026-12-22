"""Avonside design 3: 30 cm mountain-bike singletrack, 20% max grade, P1141 to Eva's pond.

Routes the line, compares its digging with the machine-trail route over the same descent,
and writes out/avonside_mtb_trail.png, out/avonside_mtb_trail_turns.csv and out/avonside_mtb_trail.gpx.
Run from this folder:  python design3_mtb.py   (inputs: see trail_routing.py)"""
import numpy as np, pandas as pd
import os
from trail_routing import *
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out'); os.makedirs(OUT, exist_ok=True)

# ---- design parameters (MTB singletrack)
GMAX, W_TREAD, D_TURN, S_TURN, G_TARGET, T0 = 0.20, 0.30, 3.0, 0.65, 0.10, 70.0

# targets: bank of Eva's pond, south of Jacob's Creek (same rule as the machine design)
tP981 = np.where((near(*P['P981'][:2], 14) & ok & (zs >= 981.6) & (zs <= 985)).ravel())[0]
ridge_pen = 0.02 * np.maximum(0, dist_div - 30)          # stay near the ridge, as on the trunk
G = build(ok, gmax=GMAX, w=W_TREAD, Dland=D_TURN, Sturn=S_TURN, gt=G_TARGET, T0=T0, cellpen=ridge_pen)
d_, p_, _ = dijkstra(G, indices=[NN_ + c * nD + k for c in st for k in range(nD)], return_predecessors=True, min_only=True)
inn = d_[:NN_].reshape(NC, nD)
tc = tP981[np.argmin(inn[tP981].min(1))]
assert np.isfinite(inn[tc].min()), 'no route'
mtb = cells_of(path_from(p_, tc * nD + int(np.argmin(inn[tc]))))

def stats(p, w, dland):
    r, c = np.divmod(p, Wc); E = EE[r, c].astype(float); Nn = NN[r, c].astype(float); z = zs[r, c]
    seg = np.hypot(np.diff(E), np.diff(Nn)); s = np.r_[0, np.cumsum(seg)]; g = (z[:-1] - z[1:]) / seg
    g9 = np.array([(z[i] - z[j]) / (s[j] - s[i]) for i in range(len(s)) for j in [np.searchsorted(s, s[i] + 9)] if j < len(s)])
    b = legs_of(p); apex = np.array(b[1:-1]); legs = np.diff(s[b]); Sp = S[r, c]
    cross = np.sqrt(np.maximum(Sp[1:] ** 2 - g ** 2, 0))
    bench = np.sum(seg * cut_area(w, cross))
    land = np.sum(np.pi * (dland / 2) ** 2 * dland * Sp[apex] / 3) if len(apex) else 0.0
    return dict(E=E, N=Nn, z=z, s=s, apex=apex, legs=legs, Sp=Sp,
                length_m=s[-1], turns=len(apex), median_grade_pct=np.median(g9) * 100,
                p90_grade_pct=np.percentile(g9, 90) * 100, max_grade_pct=np.max(np.abs(g)) * 100,
                share_over_15=np.mean(g9 > 0.15) * 100, leg_median=np.median(legs), leg_min=legs.min(),
                turn_hillside_max=(Sp[apex].max() * 100 if len(apex) else np.nan),
                bench_m3=bench, turns_m3=land)

M = stats(mtb, W_TREAD, D_TURN)
# machine route P1141 -> Eva's pond on the current network: trunk, junction->N2, N2->S10, S10->Eva's (Eva's direct)
pv = np.load(os.path.join(HERE, 'data', 'design2_paths.npz'))
bN1 = pv['bN1']; dep = int(pv['dep']); i_dep = int(np.where(bN1 == dep)[0][0])
pSa = pv['pSa']; bSa = legs_of(pSa); i_s10 = bSa[10]
machine = np.r_[pv['tr'], bN1[1:i_dep + 1], pSa[1:i_s10 + 1], pv['pD'][1:]]
Mm = stats(machine, 1.2, 4.5)

def ser(x):
    return {k: (round(float(v), 1) if np.ndim(v) == 0 else None) for k, v in x.items() if np.ndim(v) == 0}
print('MTB    ', ser(M))
print('MACHINE', ser(Mm))

# ---------------- outputs ----------------
import matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from xml.sax.saxutils import escape


def smooth(p, n_iter=2):
    r, c = np.divmod(p, Wc); Pp = np.c_[EE[r, c], NN[r, c]].astype(float); brk = legs_of(p)
    for _ in range(n_iter):
        Q = Pp.copy(); Q[1:-1] = 0.25 * Pp[:-2] + 0.5 * Pp[1:-1] + 0.25 * Pp[2:]; Q[brk] = Pp[brk]; Pp = Q
    seg = np.hypot(*np.diff(Pp, axis=0).T); ch = np.r_[0, np.cumsum(seg)]
    s = np.r_[np.arange(0, ch[-1], 1.0), ch[-1]]
    E = np.interp(s, ch, Pp[:, 0]); Nn = np.interp(s, ch, Pp[:, 1])
    rr, cc = rc(E, Nn); z = ndi.map_coordinates(zsm, [rr, cc], order=1)
    return dict(E=E, N=Nn, z=z, s=s, apex_s=ch[brk[1:-1]], apexE=Pp[brk[1:-1], 0], apexN=Pp[brk[1:-1], 1])

SMm = smooth(mtb); SMc = smooth(machine)
print('smoothed length: MTB', round(SMm['s'][-1]), 'm; machine route', round(SMc['s'][-1]), 'm')

# ---- MGA55 -> lat/lon (GRS80, Krueger series)
a = 6378137.0; f = 1 / 298.257222101; n = f / (2 - f); k0 = 0.9996; FE, FN = 500000.0, 1e7; lon0 = np.radians(147.0)
A = a / (1 + n) * (1 + n ** 2 / 4 + n ** 4 / 64)
be = [n / 2 - 2 * n ** 2 / 3 + 37 * n ** 3 / 96, n ** 2 / 48 + n ** 3 / 15, 17 * n ** 3 / 480]
de = [2 * n - 2 * n ** 2 / 3 - 2 * n ** 3, 7 * n ** 2 / 3 - 8 * n ** 3 / 5, 56 * n ** 3 / 15]
def mga_to_ll(E, N):
    xi = (np.asarray(N) - FN) / (k0 * A); eta = (np.asarray(E) - FE) / (k0 * A)
    xip = xi - sum(be[j] * np.sin(2 * (j + 1) * xi) * np.cosh(2 * (j + 1) * eta) for j in range(3))
    etap = eta - sum(be[j] * np.cos(2 * (j + 1) * xi) * np.sinh(2 * (j + 1) * eta) for j in range(3))
    chi = np.arcsin(np.sin(xip) / np.cosh(etap)); phi = chi + sum(de[j] * np.sin(2 * (j + 1) * chi) for j in range(3))
    return np.degrees(phi), np.degrees(lon0 + np.arctan2(np.sinh(etap), np.cos(xip)))
la, lo = mga_to_ll(654656.0, 5966384.0); assert abs(la + 36.435312) < 1e-6 and abs(lo - 148.725422) < 1e-6

# ---- turn table (legs measured on the smoothed line, grades on the routed line)
r, c = np.divmod(mtb, Wc); s_raw = M['s']; b = [0] + list(M['apex']) + [len(mtb) - 1]
names = ['P1141'] + [f'B{i+1}' for i in range(len(M['apex']))] + ["Eva's pond (P981)"]
ch = np.r_[0, SMm['apex_s'], SMm['s'][-1]]
rows = []
for k, (nm, i) in enumerate(zip(names, b)):
    zz = M['z'][i]; on = [lv for lv in levels if abs(zz - lv) < 0.75]
    nxt = b[k + 1] if k + 1 < len(b) else None
    rows.append(dict(point=nm, kind='turn' if nm.startswith('B') else 'end', E_mga55=round(M['E'][i], 1), N_mga55=round(M['N'][i], 1),
                     elev_m=round(zz, 1), chain_m=round(ch[k]), hillside_pct=round(M['Sp'][i] * 100),
                     on_swale_line=(f'{on[0]:g} m line' if on else ''),
                     leg_to_next_m=(round(ch[k + 1] - ch[k]) if nxt is not None else np.nan),
                     leg_avg_grade_pct=(round((zz - M['z'][nxt]) / (s_raw[nxt] - s_raw[i]) * 100, 1) if nxt is not None else np.nan)))
T = pd.DataFrame(rows); la, lo = mga_to_ll(T.E_mga55.values, T.N_mga55.values); T['lat'] = la.round(7); T['lon'] = lo.round(7)
T.to_csv(os.path.join(OUT, 'avonside_mtb_trail_turns.csv'), index=False)
print(T[['point', 'elev_m', 'chain_m', 'hillside_pct', 'on_swale_line', 'leg_to_next_m', 'leg_avg_grade_pct']].to_string(index=False))

# ---- GPX
L = ['<?xml version="1.0" encoding="UTF-8"?>', '<gpx version="1.1" creator="Avonside MTB trail design" xmlns="http://www.topografix.com/GPX/1/1">']
for _, q in T.iterrows():
    desc = f"{q.kind}; {q.elev_m} m; {q.chain_m} m from P1141; hillside {q.hillside_pct}%" + (f"; on {q.on_swale_line}" if q.on_swale_line else '')
    L.append(f'<wpt lat="{q.lat:.7f}" lon="{q.lon:.7f}"><ele>{q.elev_m}</ele><name>{escape("MTB " + q.point)}</name><desc>{escape(desc)}</desc></wpt>')
i = np.r_[np.arange(0, SMm['s'].size, 5), SMm['s'].size - 1]; la, lo = mga_to_ll(SMm['E'][i], SMm['N'][i])
L.append("<trk><name>MTB singletrack: P1141 to Eva's pond</name><trkseg>")
L += [f'<trkpt lat="{a_:.7f}" lon="{b_:.7f}"><ele>{z_:.1f}</ele></trkpt>' for a_, b_, z_ in zip(la, lo, SMm['z'][i])]
L += ['</trkseg></trk>', '</gpx>']
open(os.path.join(OUT, 'avonside_mtb_trail.gpx'), 'w').write('\n'.join(L))

# ---- figure
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 9, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'legend.fontsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 300, 'savefig.bbox': 'tight'})
MTBC, MACH, CRK, SWL = '#D55E00', '0.45', '#56B4E9', '#8C510A'
ext = [e0 + ca * res, e0 + cb * res, n1 - rb * res, n1 - ra * res]; extc = [ext[0], ext[1], ext[3], ext[2]]
hs = matplotlib.colors.LightSource(315, 45).hillshade(zs, dx=res, dy=res, vert_exag=1.5)
fig = plt.figure(figsize=(7.2, 6.6)); gs = fig.add_gridspec(2, 1, height_ratios=[1.4, 1], hspace=0.66)
ax = fig.add_subplot(gs[0]); bx = fig.add_subplot(gs[1])
ax.imshow(hs, cmap='gray', extent=ext, alpha=0.45)
im = ax.imshow(np.clip(S * 100, 0, 90), cmap='Greys', extent=ext, alpha=0.5, vmin=0, vmax=90)
ax.contour(zs, levels=np.arange(960, 1200, 10), extent=extc, colors='0.35', linewidths=0.3)
ax.imshow(np.ma.masked_where(accc < 0.8, np.ones_like(zs)), cmap=matplotlib.colors.ListedColormap([CRK]), extent=ext, interpolation='nearest')
ax.contour(titc0.astype(float), levels=[0.5], extent=extc, colors='0.15', linewidths=0.9, linestyles='--')
ax.contour(np.where(titc0, zs, np.nan), levels=[981, 1002, 1060, 1100, 1141], extent=extc, colors=SWL, linewidths=0.9, linestyles=':')
pv_sm = np.load(os.path.join(HERE, 'data', 'design2_smoothed.npz'))
for k in ['trunk', 'north_a', 'north_b', 'south_a', 'south_b', 'eva_direct']:
    ax.plot(pv_sm[k + '_E'], pv_sm[k + '_N'], '-', color=MACH, lw=0.9, alpha=0.8, zorder=4)
ax.plot(SMm['E'], SMm['N'], '-', color=MTBC, lw=2.2, zorder=6)
tt = T[T.kind == 'turn']
ax.plot(tt.E_mga55, tt.N_mga55, 'o', ms=3.5, mfc='w', mec=MTBC, mew=1, zorder=7)
for _, q in tt.iterrows():
    ax.annotate(q.point, (q.E_mga55, q.N_mga55), xytext=(0, 4), textcoords='offset points', ha='center', fontsize=7, color=MTBC, zorder=8,
                bbox=dict(boxstyle='round,pad=0.05', fc='white', ec='none', alpha=0.75))
for nm, (E, N_, zz) in structs.items():
    ax.plot(E, N_, 's', ms=5, mfc=CRK, mec='k', mew=0.6, zorder=7)
for nm, (dx, dy, ha) in {'P1141': (-4, 4, 'right'), 'P1010': (5, 4, 'left'), 'P981': (6, -4, 'left'), 'W1002': (-6, 2, 'right'), 'P962': (-3, 6, 'right')}.items():
    E, N_, _ = structs[nm]
    ax.annotate(nm if nm != 'P981' else "Eva's pond\n(P981)", (E, N_), xytext=(dx, dy), textcoords='offset points', fontsize=7, ha=ha, va='top' if dy < 0 else 'baseline', zorder=8)
ax.set_xlim(654200, 654815); ax.set_ylim(5966280, 5966560); ax.set_aspect('equal')
ax.set_xticks(np.arange(654200, 654900, 100)); ax.set_yticks([5966300, 5966400, 5966500])
ax.set_xticklabels([f'{int(v/1000)}.{int(v%1000):03d}' for v in ax.get_xticks()]); ax.set_yticklabels([f'{int(v/1000)}.{int(v%1000):03d}' for v in ax.get_yticks()])
ax.set_xlabel('Easting, MGA55 (km)'); ax.set_ylabel('Northing (km)')
ax.set_title(f"MTB singletrack P1141 to Eva's pond: {SMm['s'][-1]/1000:.1f} km, {int(M['turns'])} turns, max grade 20%", loc='left')
h = [Line2D([], [], color=MTBC, lw=2.2, marker='o', mfc='w', ms=3.5, label='MTB singletrack, 30 cm tread, turns B1-B%d' % int(M['turns'])),
     Line2D([], [], color=MACH, lw=0.9, label='machine trail network (design 2)'),
     Line2D([], [], color=SWL, lw=1, ls=':', label='planned contour swales'),
     Line2D([], [], color=CRK, lw=3, label='creeks (> 0.8 ha catchment)'),
     Line2D([], [], color='0.15', lw=0.9, ls='--', label='title boundary')]
ax.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, handlelength=2.2)
cb = fig.colorbar(im, ax=ax, shrink=0.55, pad=0.01, aspect=15); cb.set_label('hillside slope (%)', fontsize=7); cb.ax.tick_params(labelsize=7)
ax.text(-0.09, 1.02, 'a', transform=ax.transAxes, fontsize=10, fontweight='bold')
bx.plot(SMc['s'], SMc['z'], '-', color=MACH, lw=1.2, label="machine trail, P1141 to Eva's pond via S10 (15% max)")
bx.plot(SMm['s'], SMm['z'], '-', color=MTBC, lw=2.2, label='MTB singletrack (20% max)')
bx.plot(tt.chain_m, tt.elev_m, 'o', ms=3.5, mfc='w', mec=MTBC, mew=1)
for lv in [981, 1002, 1060, 1100, 1141]:
    bx.axhline(lv, color=SWL, ls=':', lw=0.8, zorder=0); bx.text(2120, lv + 1.5, f'{lv} m swale', fontsize=7, color=SWL, ha='right', va='bottom')
bx.set_xlim(-30, 2130); bx.set_ylim(970, 1185); bx.set_xlabel('distance from P1141 (m)'); bx.set_ylabel('elevation (m AHD)')
bx.set_title(f"Long profile: same 157 m of fall in {SMm['s'][-1]/SMc['s'][-1]*100:.0f}% of the distance", loc='left')
bx.legend(loc='upper center', bbox_to_anchor=(0.5,1.0), ncol=2, frameon=False)
bx.text(-0.09, 1.02, 'b', transform=bx.transAxes, fontsize=10, fontweight='bold')
fig.savefig(os.path.join(OUT, 'avonside_mtb_trail.png')); plt.close(fig)
print('fall', round(SMm['z'][0] - SMm['z'][-1], 1), 'm MTB;', round(SMc['z'][0] - SMc['z'][-1], 1), 'm machine')
