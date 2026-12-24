# Trees and forest types at Avonside

![Map of three forest types, and their share by slope direction](avonside_forest_types.png)

3,027 crowns on the title, measured from the 2018 LiDAR. Median height is 12 m and median width 9 m.
Sentinel-2 colour from 386 clear dates (2017 to 2026) splits the closed canopy into three types.
Slope direction was not an input.

| type | crowns | where | median height | low hits on plants 0.3 to 2 m | canopy hits at 2 to 5 m |
|---|---|---|---|---|---|
| North-facing dry woodland | 1,265 | 92% of tree cover on north slopes | 11 m | 10% | 19% |
| Tall moist forest | 592 | mostly the upper forest | 17 m | 6% | 6% |
| Lower shrubby forest | 732 | lower slopes facing away from north, and the creek | 12 m | 19% | 30% |
| not classed | 438 | alternate years disagree, or canopy too sparse | | | |

- Alternate growing years give nearly the same three groups (adjusted Rand index 0.86).
- It is not only shade. In December and January, under matched light, the dry woodland is still less green and drier.
- Justin reports red stringybark (*Eucalyptus macrorhyncha*) growing over blackthorn (*Bursaria spinosa*) in the north-facing woodland (24 December 2026). The LiDAR cannot identify either, and the check points there have not been visited yet.

## What this does not show

- **Species.** The types could be eucalypt species, dieback, soil moisture, shrubs, or a mix.
- **Single trees in dense forest.** One crown can be several trees; 336 are wider than 14 m.
- **Crown base.** Few returns get below the treetops, so `crown_base_m` reads too high.
- **Warm- or cool-season grass.** Tested on the 2.9 ha of open grass: independent years do not agree, so no map was made.

## Files

- `forest_types.py`: the whole analysis. It reproduces the crown table exactly.
- `data/avonside_tree_crowns_2018.csv`: every crown on the title, EPSG:28355. `seen_2026` compares with the drone scan near the house.
- `data/avonside_field_check_points.csv` and `.gpx`: 31 tree and 12 grass points to visit, with blank columns to fill in.

LiDAR (c) State of New South Wales (Spatial Services), through ELVIS. Contains modified Copernicus Sentinel data.
