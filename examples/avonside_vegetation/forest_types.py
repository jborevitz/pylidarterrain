"""Tree crowns and satellite forest types for 845 Avonside.

    python forest_types.py --lidar DIR_WITH_LAZ --cache DIR [--out data]

1. Crowns: pylidarterrain.units on a 1.5 m canopy height model of the 2018 ELVIS LiDAR.
2. Colour: Sentinel-2 L2A, every scene under 60% cloud since 2017, cropped to the farm on a
   10 m grid through Microsoft Planetary Computer.
3. Types: seasonal medians of seven band indices on closed-canopy pixels, four principal
   components, three k-means groups. Slope direction is NOT an input.
4. A crown gets a type only where alternate growing years give the same answer.

The types are spectral groups, not species. Needs laspy[lazrs], rasterio, scikit-learn,
scikit-image, pandas. The four ELVIS tiles (Berridale201802, 652/654 E, 5964/5966 N) are not
in this repository; download them from elevation.fsdf.org.au.
"""
import argparse, glob, json, os, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from pylidarterrain import units

TITLE = [(653720, 5966776), (655533, 5966248), (655483, 5965990), (655448, 5965950), (653680, 5966597)]
E0, N1, NX, NY = 653656, 5966905, 190, 103            # 10 m grid, EPSG:28355
X0, Y0, RES = 653400.0, 5965650.0, 1.5                # canopy height model
NAMES = ["Tall moist forest", "North-facing dry woodland", "Lower shrubby forest"]
API = "https://planetarycomputer.microsoft.com/api"
BANDS = ["B02", "B03", "B04", "B05", "B08", "B8A", "B11", "B12", "SCL"]


def in_title(e, n):
    from matplotlib.path import Path
    return Path(TITLE).contains_points(np.c_[np.ravel(e), np.ravel(n)]).reshape(np.shape(e))


def load_lidar(folder):
    """Returns (x, y, z, class) near the farm, height above a ground TIN, and a 2 m ground grid."""
    import laspy
    from scipy import ndimage as nd
    from scipy.interpolate import LinearNDInterpolator
    parts = []
    for f in sorted(glob.glob(os.path.join(folder, "*Berridale*.laz"))):
        a = laspy.read(f); x, y = np.asarray(a.x), np.asarray(a.y)
        k = (x > 653350) & (x < 655900) & (y > 5965600) & (y < 5967150)
        parts.append(np.c_[x, y, np.asarray(a.z), np.asarray(a.classification)][k])
    P = np.vstack(parts); P = P[~np.isin(P[:, 3], [7, 18])]
    g = P[P[:, 3] == 2]; g = g[np.unique(np.round(g[:, :2] * 2) / 2, axis=0, return_index=True)[1]]
    o = np.array([653854.4375, 5966604.315]); tin = LinearNDInterpolator(g[:, :2] - o, g[:, 2])
    gx, gy = np.arange(653352, 655900, 2.0), np.arange(5967148, 5965602, -2.0)
    dem = tin(*np.meshgrid(gx - o[0], gy - o[1])); bad = np.isnan(dem)
    dem = dem[tuple(nd.distance_transform_edt(bad, return_distances=False, return_indices=True))]
    ground = lambda e, n: nd.map_coordinates(dem, [(gy[0] - n) / 2, (e - gx[0]) / 2], order=1, mode="nearest")
    h = P[:, 2] - tin(P[:, 0] - o[0], P[:, 1] - o[1])
    h = np.where(np.isfinite(h), h, P[:, 2] - ground(P[:, 0], P[:, 1])); ok = h < 45
    return P[ok], h[ok], ground


def find_crowns(P, H, ground):
    from scipy import ndimage as nd
    shape = (int(1450 / RES), int(2450 / RES))
    c, filled = units.chm(P[:, 0], P[:, 1], H, X0, Y0, res=RES, shape=shape); print("cells with a return %.2f" % filled)
    seg = units.crowns(c, np.ones(shape, bool), RES, min_separation=3, min_area=6.75, canopy_cut=2.0)
    n = int(seg.max()); ids = np.arange(1, n + 1); area = np.bincount(seg.ravel(), minlength=n + 1)[1:] * RES ** 2
    cen = np.array(nd.center_of_mass(seg > 0, seg, ids)); e, nn = X0 + RES * (cen[:, 1] + .5), Y0 + RES * (cen[:, 0] + .5)
    got, r, _ = units.unit_returns(seg, P[:, 0], P[:, 1], H, np.ones(len(H)), X0, Y0, RES)
    held = dict(zip(got, r)); r = [held.get(k, np.empty(0)) for k in ids]; r = [v[v > 1] for v in r]
    d = pd.DataFrame(dict(easting=e, northing=nn, ground_m_ahd=ground(e, nn), height_m=[v.max() if len(v) else np.nan for v in r],
        crown_base_m=[np.percentile(v, 15) if len(v) else np.nan for v in r], crown_area_m2=area,
        crown_diameter_m=2 * np.sqrt(area / np.pi), returns=[len(v) for v in r]))
    return d[(d.height_m >= 3) & (d.returns >= 3)].reset_index(drop=True), seg


def fetch_sentinel2(cache, end):
    """Cloud-masked reflectance (date, band, row, col). Baseline 04.00 and later carry a 1000 offset."""
    from rasterio.io import MemoryFile
    os.makedirs(cache, exist_ok=True)
    def post(u, d): return json.load(urllib.request.urlopen(urllib.request.Request(u, json.dumps(d).encode(), {"Content-Type": "application/json"}), timeout=60))
    body = dict(collections=["sentinel-2-l2a"], intersects=dict(type="Point", coordinates=[148.7248, -36.4356]),
                datetime=f"2017-01-01/{end}", limit=250, query={"eo:cloud_cover": {"lt": 60}})
    items = []
    while body:
        r = post(API + "/stac/v1/search", body); items += r["features"]; nxt = [l for l in r["links"] if l["rel"] == "next"]; body = nxt[0]["body"] if nxt else None
    q = "&".join(["assets=" + b for b in BANDS] + ["coord_crs=EPSG:28355", "dst_crs=EPSG:28355", "asset_as_band=true", "resampling=nearest", "nodata=0"])
    box = f"{E0},{N1 - NY * 10},{E0 + NX * 10},{N1}/{NX}x{NY}"
    def get(it):
        f = os.path.join(cache, it["id"] + ".npy")
        for k in range(4):
            if os.path.exists(f): return np.load(f)
            try:
                with MemoryFile(urllib.request.urlopen(f"{API}/data/v1/item/bbox/{box}.tif?collection=sentinel-2-l2a&item={it['id']}&{q}", timeout=90).read()) as m, m.open() as d: np.save(f, d.read())
            except OSError: time.sleep(2 * (k + 1))
        return None
    with ThreadPoolExecutor(6) as ex: arr = list(ex.map(get, items))
    best = {}
    for it, a in zip(items, arr):
        if a is None: print("missing", it["id"]); continue
        base = it["properties"].get("s2:processing_baseline") or it["id"].split("_N")[-1][:4]
        d = it["properties"]["datetime"][:10]; best[d] = max(best.get(d, ("", "")), (base, it["id"])); 
    by = {it["id"]: a for it, a in zip(items, arr)}; days, X = [], []
    for d in sorted(best):
        base, i = best[d]; a = by[i].astype(np.float32); x = (a[:8] - (1000 if float(base.replace(".", "").zfill(4)) >= 400 else 0)) / 1e4
        good = np.isin(a[8], [4, 5, 6, 7]) & (a[4] > 0) & (x[0] < .25) & (x[4] > .02)
        if good.mean() >= .3: days.append(d); X.append(np.where(good, x, np.nan))
    return np.array(days, "datetime64[D]"), np.array(X, np.float32)


def classify(days, X, seg, crowns):
    from sklearn.cluster import KMeans
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler
    cx, cy = E0 + 10 * (np.arange(NX) + .5), N1 - 10 * (np.arange(NY) + .5); inside = in_title(*np.meshgrid(cx, cy))
    r, c = np.mgrid[0:seg.shape[0], 0:seg.shape[1]]; i = ((N1 - (Y0 + RES * (r + .5))) // 10).astype(int).ravel(); j = ((X0 + RES * (c + .5) - E0) // 10).astype(int).ravel()
    k = (i >= 0) & (i < NY) & (j >= 0) & (j < NX); flat = i[k] * NX + j[k]
    cover = (np.bincount(flat, (seg.ravel() > 0)[k], NY * NX) / np.maximum(np.bincount(flat, minlength=NY * NX), 1)).reshape(NY, NX)
    b = [X[:, q] for q in range(8)]; nd_ = lambda p, q: (p - q) / (p + q)
    index = [nd_(b[4], b[2]), nd_(b[5], b[3]), nd_(b[5], b[6]), nd_(b[1], b[2]), b[4], b[7] / b[6], b[0] / b[2]]
    month = days.astype("datetime64[M]").astype(int) % 12 + 1; year = days.astype("datetime64[Y]").astype(int) + 1970 + (month >= 7)
    def feat(sel, M): return np.array([np.nanmedian(v[np.isin(month, s) & sel][:, M], 0) for v in index for s in ([12, 1, 2], [3, 4, 5], [6, 7, 8], [9, 10, 11])]).T
    dense = (cover >= .6) & inside; F = feat(np.ones(len(days), bool), dense); pc = PCA(4).fit(StandardScaler().fit_transform(F))
    km = KMeans(3, n_init=30, random_state=0).fit(pc.transform(StandardScaler().fit_transform(F)))
    # name groups by what they are, not by k-means order: driest = woodland; of the rest, moister = tall forest
    wet = np.array([np.median(F[km.labels_ == g, 8:12]) for g in range(3)]); order = np.argsort(wet); name = {order[0]: 1, order[1]: 2, order[2]: 0}
    M = inside & (cover >= .35); half = []
    for p in (0, 1):
        s = year % 2 == p; A = feat(s, M); ok = np.isfinite(A).all(1); g = np.full(len(A), -1)
        g[ok] = [name[v] for v in km.predict(pc.transform(StandardScaler().fit(feat(s, dense)).transform(A[ok])))]; half.append(g)
    grid = np.full((NY, NX), -1); grid[M] = np.where(half[0] == half[1], half[0], -1)
    i, j = ((N1 - crowns.northing) // 10).astype(int).values, ((crowns.easting - E0) // 10).astype(int).values; t = np.full(len(crowns), -1); k = (i >= 0) & (i < NY) & (j >= 0) & (j < NX)
    t[k] = grid[i[k], j[k]]; return [NAMES[v] if v >= 0 else "not classed" for v in t], dense.sum()


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--lidar", required=True); a.add_argument("--cache", required=True); a.add_argument("--out", default="data"); a.add_argument("--end", default="2026-12-23"); a = a.parse_args()
    P, H, ground = load_lidar(a.lidar); crowns, seg = find_crowns(P, H, ground)
    days, X = fetch_sentinel2(a.cache, a.end); crowns["satellite_type"], n = classify(days, X, seg, crowns); print("dates", len(days), "dense pixels", n)
    t = crowns[in_title(crowns.easting.values, crowns.northing.values)].round(1).sort_values("height_m", ascending=False)
    print(len(t), "crowns on the title"); print(t.satellite_type.value_counts().to_string())
    os.makedirs(a.out, exist_ok=True); t.to_csv(os.path.join(a.out, "avonside_tree_crowns_2018_rerun.csv"), index=False)
