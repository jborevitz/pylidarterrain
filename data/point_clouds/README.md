# Point clouds for 845 Avonside

| file | what it is | points | coordinates |
|---|---|---|---|
| `avonside_Berridale201802_ELVIS_clip.laz` (20 MB) | 2018 airborne LiDAR, four tiles joined and clipped to the farm plus a margin | 3,870,444 | GDA94 / MGA zone 55 (EPSG:28355), heights in m AHD |
| `avonside_drone_2026-02-16_10cm.laz` (15 MB) | drone scan of the house site, thinned to one point per 10 cm cube | 4,008,303 | WGS 84 / UTM zone 55S (EPSG:32755), heights not AHD |

**LiDAR.** Every point and attribute inside E 653350 to 655900, N 5965600 to 5967150 is kept. The source tiles are
`Berridale201802-LID2-C3-AHD_` `6525964`, `6525966`, `6545964` and `6545966`, from ELVIS (elevation.fsdf.org.au).
The clip is enough to rebuild the tree crowns:

    cd examples/avonside_vegetation
    python forest_types.py --lidar ../../data/point_clouds --cache /tmp/s2

**Drone.** The full scan has 15,672,612 points (46 MB,
`Task-of-2026-02-16T034553259Z-georeferenced_model.laz`) and is not here; Justin holds it. Its colour is greyscale.
Heights read about 31 m above AHD and drift by several metres across the scan, so do not take levels from it.

## Terms

These files are data and are not covered by the repository's MIT licence.
LiDAR: (c) State of New South Wales (Spatial Services), through ELVIS; check the terms that came with the download before
reusing it. Drone scan: Justin Borevitz.
