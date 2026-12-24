# Status

Last updated 24 December 2026.

## Done

- **3D viewer** at https://jborevitz.github.io/pylidarterrain/avonside-3d/ : LiDAR ground, measured crowns coloured by forest type, trails, creeks, contours, pond sites, house and shed exterior. Files in `docs/avonside-3d`.
- **Tree crowns and forest types**: `examples/avonside_vegetation`, with one script that reproduces the table.
- **Trails**: `docs/trails.md` and `examples/avonside_trails`.

## Next

- Visit the check points in `examples/avonside_vegetation/data`. Three or four of each type, noting main tree, main shrub and shrub cover, is enough to test what the types are.
- Record dates and GPS points of flowering blackthorn, to look for a flowering signal in Sentinel-2.
- Then test whether height, crown shape and colour separate snow gum from ribbon gum or candlebark.

## Decisions

- The house interior is left out of the viewer. The full drawing, interior included, is in `data/house_model` at Justin's request (24 December).
- Forest types have descriptive names until they are checked in the field.
- House floor 0.6 m above the pad; shed floor 0.5 m above the house floor (Justin, 22 December). Trail design 1 is not shown, because design 2 superseded it.
- Crown seeds are 3 m apart here, not the 5 m used for the dieback units, so the counts differ from `docs/methods.md`.
- **Eva's pond is P981**, where the three creeks meet (Justin, 24 December). This answers the open question below. The trails and viewer here already use P981; the 962 m entry in the `pylandstore` water scheme table and figure needs correcting.

## Open questions for Justin

- **Shed level.** The architect drew the shed floor 0.8 m below the house floor. Is 0.5 m above right?
- **Eva's pond.** The trail files put it at P981; the `pylandstore` water scheme table lists it at 962 m.
- **Pad levels.** The 2026 drone scan domes in elevation, so the clearances shown at the pad are not reliable.
- Which eucalypt grows over the blackthorn, and what is the shrub layer in the lower forest?

## Where things are

- Point clouds: `data/point_clouds` has the 2018 LiDAR clipped to the farm, and the drone scan thinned to 10 cm.
- House and shed drawing (DWG): `data/house_model`.
- The full drone scan and the four full ELVIS tiles are not in the repository; Justin holds them.
- Viewer build scripts: `examples/avonside_3d_viewer`.
- Shared notes for all the landscape repos: https://github.com/jborevitz/jborevitz/blob/main/NOTES.md
