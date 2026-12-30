# Status

Last updated 29 December 2026.

## Done

- **1 m ground model** (`data/dem`), from the 2018 LiDAR and the December 2026 drone ground, with Jacob's Creek sections, possible crossings and leaky-weir sites. Used by the forest track design in `solarbike`.
- **3D viewer** at https://jborevitz.github.io/pylidarterrain/avonside-3d/ : LiDAR ground, measured crowns coloured by forest type, trails, creeks, contours, pond sites, house and shed exterior. Files in `docs/avonside-3d`.
- **Tree crowns and forest types**: `examples/avonside_vegetation`, with one script that reproduces the table.
- **Field check points in the viewer**: two layers, trees (T) and grass (G), off until switched on. Made by `examples/avonside_3d_viewer/check_points.py`.
- **Trails**: `docs/trails.md` and `examples/avonside_trails`.

## Next

- Visit the check points in `examples/avonside_vegetation/data`. Three or four of each type, noting main tree, main shrub and shrub cover, is enough to test what the types are.
- Record dates and GPS points of flowering blackthorn, to look for a flowering signal in Sentinel-2.
- Then test whether height, crown shape and colour separate the eucalypts: red stringybark in the north-facing woodland, and possibly snow gum, ribbon gum or candlebark elsewhere.

## Decisions

- The house interior is left out of the viewer. The full drawing, interior included, is in `data/house_model` at Justin's request (24 December).
- Forest types have descriptive names until they are checked in the field.
- House floor 0.6 m above the pad; shed floor 0.5 m above the house floor (Justin, 22 December). He confirmed the shed on 24 December: the new grading puts it above the house, and replaces the architect's 0.8 m below. Trail design 1 is not shown, because design 2 superseded it.
- Red stringybark (*Eucalyptus macrorhyncha*) over blackthorn in the north-facing woodland is Justin's field observation (24 December). The type keeps its descriptive name until the check points are visited.
- Check point T02 had its height corrected from 956 to 964 m; LiDAR ground at the nearest crowns is 964 to 967 m.
- Crown seeds are 3 m apart here, not the 5 m used for the dieback units, so the counts differ from `docs/methods.md`.
- **Eva's pond is P981**, where the three creeks meet (Justin, 24 December). The trails and viewer here already use P981 (654656 E, 5966384 N). The `pylandstore` water scheme table and figure were recalculated for P981 on 24 December: bed 980.7 m, 1596 m³ behind a 5 m dam, 46.4 ha of catchment. They had used the P962 pump site, 137 m away.

## Open questions for Justin

- **Pad levels.** The 2026 drone scan domes in elevation, so the clearances shown at the pad are not reliable.
- What is the shrub layer in the lower forest?
- **Eva's pond wall.** The third creek joins about 10 m below the P981 point, so should the wall go there instead? Numbers are in `STATUS.md` in `pylandstore`.

## Where things are

- Point clouds: `data/point_clouds` has the 2018 LiDAR clipped to the farm, and the drone scan thinned to 10 cm.
- House and shed drawing (DWG): `data/house_model`.
- The full drone scan and the four full ELVIS tiles are not in the repository; Justin holds them.
- Viewer build scripts: `examples/avonside_3d_viewer`.
- Shared notes for all the landscape repos: https://github.com/jborevitz/jborevitz/blob/main/NOTES.md
