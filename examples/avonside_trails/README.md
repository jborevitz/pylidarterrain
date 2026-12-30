# Avonside access trails: router, designs and peg-out files

The designs, figures and findings are described in [`docs/trails.md`](../../docs/trails.md).
This folder holds the code and the files to take into the field.

## Files to peg from

| file | what it holds |
|---|---|
| `trails/avonside_trail_network_control_points.csv` | design 2, the machine-built network. One row per structure, junction and switchback landing (T, N, S and E). Each row gives the MGA55 easting and northing, elevation, distance from P1141, hillside slope, the swale line it sits on (if any), the length of the next leg, the average grade of the next leg (measured on the routed line), and latitude/longitude. |
| `trails/avonside_trail_network.gpx` | design 2 landings as waypoints, plus the six route lines as tracks. Loads into a phone GPS app. |
| `trails/avonside_mtb_trail_turns.csv`, `trails/avonside_mtb_trail.gpx` | design 3, the 30 cm MTB singletrack: turns B1–B11. |
| `trails/avonside_trail_design1_*` | design 1, the first zig-zag (superseded). |

Find each landing with GPS. Then set the legs between landings with a clinometer at the listed grade.

## Code

- `trail_routing.py` builds everything the routing needs from the 3 m bare-earth DEM and the title
  mask:
  - smoothed ground and hillside slope;
  - D8 flow accumulation and creeks;
  - the divide between Jacob's Creek and the south creek;
  - the planned swale levels;
  - `build()`, the 16-direction, heading-aware routing graph, whose costs are explained in the
    module docstring.
- `design3_mtb.py` routes the MTB singletrack and compares its digging with the machine route over
  the same descent. It writes the design 3 figure, table and GPX to `out/`.
- `data/design2_paths.npz` and `data/design2_smoothed.npz` hold the design 2 routes as grid-cell
  paths and as smoothed lines. They are used for that comparison and for the background of the map.

## Running on the 1 m ground model

`trail_routing.py` now takes any cell size. Steps between nodes stay 3 to 6.7 m, so grades and turns mean the same thing. It needs the DEM as an npz (`z`, `e0`, `n1`, `res`) and the title's long sides:

```bash
export AVONSIDE_DEM=dem_1m.npz AVONSIDE_TITLE=data/title_lines.npz
python route_on_dem.py out.npz      # bike trail, and one 1.2 m machine line
```

Check, 29 December 2026: at 3 m the bike trail comes out at 11 turns and about 80 m3, as published; at 1 m it is the same. **`design3_mtb.py` still needs the old 3 m inputs and the version of `trail_routing.py` before this change**, because its comparison route is stored as 3 m cell numbers.

## Running it

The DEM and title mask are not in the repository. Build the DEM with `pylidarterrain.build_dem` and
`fill_voids` on the 3 m MGA55 grid E652000–656000, N5964000–5968000. Then point the two variables at
the inputs:

```bash
export AVONSIDE_DEM=/path/to/avonside_dem3m_4tile.npz   # keys: dem, dem_filled, e0, n1
export AVONSIDE_PARTS=/path/to/farm_part_id.npy         # -1 outside the title
python design3_mtb.py
```

With the original inputs this reproduces `trails/avonside_mtb_trail_turns.csv` and
`trails/avonside_mtb_trail.gpx` byte for byte.

Designs 1 and 2 and the switchback detail sheets were made interactively with the same router.
Their parameters are listed in `docs/trails.md`, and they are not yet scripted here.
