# 1 m ground model of the farm

EPSG:28355, heights in m AHD, E 653560 to 655100, N 5965980 to 5966960. Rebuild with `python examples/avonside_dem/build_dem.py` (needs laspy, lazrs, scipy, rasterio).

| file | what it is |
|---|---|
| `avonside_dem_1m.tif` | ground height |
| `avonside_dem_1m_source.tif` | 0 = 2018 LiDAR, 1 = drone fills a gap, 2 = drone, ground changed since 2018 |
| `drone_ground_2026-12-27_50cm.npz` | ground seen by the December 2026 drone flights, 0.5 m cells |
| `jacobs_creek_sections_1m.csv` | creek section every 2.5 m |
| `jacobs_creek_crossings_weirs.csv` | 9 possible crossings (A to I) and 10 leaky-weir sites |

**Accuracy.** Tested on LiDAR returns hidden from the model, where the drone also saw ground: 0.07 m rms, and 0.11 m where the drone fills gaps. Ground the drone did not see is LiDAR only. That includes the creek below about E 654500, where returns can be metres apart, so narrow slots may be deeper than shown.

**Rock.** Justin (29 December 2026): bedrock at the bottom of the creek, some loose rock elsewhere. The model cannot tell rock from soil. Check every site on foot before building.

Maps: [crossings and weirs](../../docs/creek/jacobs_creek_crossings.png), [creek depth](../../docs/creek/jacobs_creek_depth.png). LiDAR terms: see `data/point_clouds/README.md`.
