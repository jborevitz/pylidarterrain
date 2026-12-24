# How the 3D viewer's data was made

A record of the scripts that wrote the files in [docs/avonside-3d](../../docs/avonside-3d/), run in this order:

1. `prep.py`: drone point cloud to ground surface, photo and low points.
2. `lines.py`: creeks, working contours and pond points traced from figures in `pylandstore` and `pychannelform`.
3. `build.py`: LiDAR ground, contours, creeks, trails, crowns, grass and the farm texture.
4. `check_points.py`: the field check points. This one runs from the repository alone; rerun it if the check point table changes.

The first three are not a one-command pipeline. `SITE/`, `VIEWER/`, `REPOS/` and `CACHE/` stand for folders on the
machine that ran them and need changing first. The drone scan and the ELVIS tiles are not in this
repository. `inputs/` holds the traced lines, so step 2 need not be repeated.
