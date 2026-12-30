#!/usr/bin/env python3
"""1 m ground model of the farm: 2018 LiDAR ground, with the December 2026 drone ground where it helps.

    python examples/avonside_dem/build_dem.py [OUT_FOLDER]

LiDAR carries the surface. Tested on hidden LiDAR returns, the drone ground is better only where the nearest LiDAR return
is about 2 m away or more, so its weight rises from 0 at 1.2 m to 0.5 at 2.2 m. It replaces the LiDAR where the ground has
changed: the house pad, and open-ground patches of 25 m2 or more that moved over 0.3 m. EPSG:28355, heights in m AHD.
"""
import sys
from pathlib import Path

import laspy
import numpy as np
from scipy import ndimage as ndi
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
BOX = (653560, 655100, 5965980, 5966960)            # E, E, N, N
PAD = (653767, 653884, 5966566, 5966658)            # house pad: the 2026 surface is used as it is
OPEN_E = 654120                                     # east of this is steep forest, where a difference is drift, not change


def lidar_ground(path):
    f = laspy.read(str(path))
    k = (np.asarray(f.classification) == 2) & (f.x > BOX[0] - 20) & (f.x < BOX[1] + 20) & (f.y > BOX[2] - 20) & (f.y < BOX[3] + 20)
    return np.c_[f.x[k], f.y[k], f.z[k]]


def drone_ground(path):
    """(easting, northing, height) of each 0.5 m cell that saw ground."""
    d = np.load(path)
    i, j = np.nonzero(d["z_cm"] > -32768)
    return np.c_[d["e0"] + (j + .5) * d["res"], d["n1"] - (i + .5) * d["res"], d["z0"] + d["z_cm"][i, j] / 100]


def grid(res=1.):
    return np.meshgrid(np.arange(BOX[0], BOX[1], res) + res / 2, np.arange(BOX[3], BOX[2], -res) - res / 2)


def build(L, D, res=1.):
    """(height, source, distance to the nearest LiDAR return). source: 0 LiDAR, 1 drone fills a gap, 2 drone, ground changed."""
    o = np.array([BOX[0], BOX[2], 0.])
    tin = LinearNDInterpolator(L[:, :2] - o[:2], L[:, 2])
    E, N = grid(res)
    z = tin(E - o[0], N - o[1])
    dist = cKDTree(L[:, :2]).query(np.c_[E.ravel(), N.ravel()])[0].reshape(E.shape)
    dz = D[:, 2] - tin(D[:, 0] - o[0], D[:, 1] - o[1])
    c = ((BOX[3] - D[:, 1]) / res).astype(int) * E.shape[1] + ((D[:, 0] - BOX[0]) / res).astype(int)
    k = np.isfinite(dz)
    n = np.bincount(c[k], minlength=E.size).reshape(E.shape)
    m = np.where(n >= 2, np.bincount(c[k], dz[k], E.size).reshape(E.shape) / np.maximum(n, 1), np.nan)
    has = np.isfinite(m)
    pad = (E > PAD[0]) & (E < PAD[1]) & (N > PAD[2]) & (N < PAD[3])
    near = ndi.distance_transform_edt(~has, return_distances=False, return_indices=True)
    full = m[tuple(near)]                            # nearest drone difference, for holes inside the changed areas
    big = has & (E < OPEN_E) & (np.abs(ndi.median_filter(full, 5)) > .3)
    lab, q = ndi.label(big)
    big &= np.isin(lab, 1 + np.nonzero(ndi.sum(big, lab, range(1, q + 1)) >= 25 / res ** 2)[0])
    changed = pad | ndi.binary_closing(big, iterations=2)
    w = np.where(has & (np.abs(np.nan_to_num(m)) < 1), np.clip((dist - 1.2) / 1., 0, 1) * .5, 0)
    w = np.maximum(w, np.clip(ndi.gaussian_filter(changed.astype(float), 1) * 1.02, 0, 1) * ndi.binary_dilation(changed, iterations=2))
    src = np.where(changed, 2, np.where(w > .05, 1, 0)).astype(np.uint8)
    return z + w * np.nan_to_num(full), src, dist


def test(L, D, share=.1, seed=1):
    """Hide some LiDAR returns near drone ground, rebuild, and compare: (LiDAR only, combined, distance to the nearest return, source)."""
    near = cKDTree(D[:, :2]).query(L[:, :2])[0] < .5
    pad = (L[:, 0] > PAD[0]) & (L[:, 0] < PAD[1]) & (L[:, 1] > PAD[2]) & (L[:, 1] < PAD[3])
    hide = near & ~pad & (np.random.default_rng(seed).random(len(L)) < share)
    T, z0 = L[hide], L[~hide]
    r = lambda g: ndi.map_coordinates(g, [BOX[3] - T[:, 1] - .5, T[:, 0] - BOX[0] - .5], order=1, mode="nearest")
    a, s, dist = build(z0, D)
    b, _, _ = build(z0, D[:10])
    src = s[(BOX[3] - T[:, 1]).astype(int), (T[:, 0] - BOX[0]).astype(int)]
    return r(b) - T[:, 2], r(a) - T[:, 2], cKDTree(z0[:, :2]).query(T[:, :2])[0], src


if __name__ == "__main__":
    import rasterio
    from rasterio.transform import from_origin
    data = HERE.parents[1] / "data"
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else data / "dem"
    out.mkdir(parents=True, exist_ok=True)
    L, D = lidar_ground(data / "point_clouds/avonside_Berridale201802_ELVIS_clip.laz"), drone_ground(data / "dem/drone_ground_2026-12-27_50cm.npz")
    z, src, dist = build(L, D)
    kw = dict(driver="GTiff", width=z.shape[1], height=z.shape[0], count=1, crs="EPSG:28355", transform=from_origin(BOX[0], BOX[3], 1, 1), compress="deflate", tiled=True)
    with rasterio.open(out / "avonside_dem_1m.tif", "w", dtype="float32", nodata=-9999, predictor=3, **kw) as f:
        f.write(np.where(np.isfinite(z), np.round(z, 2), -9999).astype(np.float32), 1)
    with rasterio.open(out / "avonside_dem_1m_source.tif", "w", dtype="uint8", **kw) as f:
        f.write(src, 1)
    a, b, d, s = test(L, D)
    a, b, d, s = [v[s != 2] for v in (a, b, d, s)]  # 2018 returns cannot test ground that has changed since
    rm = lambda v: np.sqrt(np.nanmean(v ** 2))
    print(f"{len(a)} hidden returns: LiDAR only {rm(a):.3f} m, combined {rm(b):.3f} m; where the drone fills gaps ({(s == 1).sum()}): {rm(a[s == 1]):.3f}, {rm(b[s == 1]):.3f}")
