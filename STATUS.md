# Status

Last updated 24 December 2026.

## Done

- **3D viewer** at https://jborevitz.github.io/pylidarterrain/avonside-3d/ : LiDAR ground, measured crowns coloured by forest type, trails, creeks, contours, pond sites, house and shed exterior. Files in `docs/avonside-3d`.
- **Tree crowns and forest types**: `examples/avonside_vegetation`, with one script that reproduces the table.
- **Field check points in the viewer**: two layers, trees (T) and grass (G), off until switched on. Made by `examples/avonside_3d_viewer/check_points.py`. Branch `viewer-check-points`, not merged yet.
- **Trails**: `docs/trails.md` and `examples/avonside_trails`.

## Next

- Visit the check points in `examples/avonside_vegetation/data`. Three or four of each type, noting main tree, main shrub and shrub cover, is enough to test what the types are.
- Record dates and GPS points of flowering blackthorn, to look for a flowering signal in Sentinel-2.
- Then test whether height, crown shape and colour separate the eucalypts: red stringybark in the north-facing woodland, and possibly snow gum, ribbon gum or candlebark elsewhere.

## Decisions

- The house interior is left out of the public model, because the page names the address.
- Forest types have descriptive names until they are checked in the field.
- House floor 0.6 m above the pad; shed floor 0.5 m above the house floor (Justin, 22 December). He confirmed the shed on 24 December: the new grading puts it above the house, and replaces the architect's 0.8 m below. Trail design 1 is not shown, because design 2 superseded it.
- Red stringybark (*Eucalyptus macrorhyncha*) over blackthorn in the north-facing woodland is Justin's field observation (24 December). The type keeps its descriptive name until the check points are visited.
- Check point T02 had its height corrected from 956 to 964 m; LiDAR ground at the nearest crowns is 964 to 967 m.
- Crown seeds are 3 m apart here, not the 5 m used for the dieback units, so the counts differ from `docs/methods.md`.

## Open questions for Justin

- **Eva's pond: P981 or P962?** They are two places about 137 m apart. The trails and viewer end at P981 (654656 E, 5966384 N). The `pylandstore` water scheme puts Eva's pond at 962.3 m with a 5 m dam and 85.8 ha of catchment. That is on Jacob's Creek within 3 m of the site its later contour map marks as pump P962. If P962 is right, the trail ends, the viewer label and `docs/trails.md` here need changing; if P981, the `pylandstore` table and figure do.
- **Pad levels.** The 2026 drone scan domes in elevation, so the clearances shown at the pad are not reliable.
- What is the shrub layer in the lower forest?

## Where things are

- Drone scan, the four ELVIS LiDAR tiles and the architect's DWG are not in the repository; Justin holds them.
- Viewer build scripts: `examples/avonside_3d_viewer`.
- Shared notes for all the landscape repos: https://github.com/jborevitz/jborevitz/blob/main/NOTES.md
