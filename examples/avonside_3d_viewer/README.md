# How the 3D viewer's data was made

A record of the scripts that wrote the files in [docs/avonside-3d](../../docs/avonside-3d/), run in this order:

1. `prep.py`: drone point cloud to ground surface, photo and low points.
2. `lines.py`: creeks, working contours and pond points traced from figures in `pylandstore` and `pychannelform`.
3. `build.py`: LiDAR ground, contours, creeks, trails, crowns, grass and the farm texture.

They are not a one-command pipeline. `SITE/`, `VIEWER/`, `REPOS/` and `CACHE/` stand for folders on the
machine that ran them and need changing first. The LiDAR and a thinned
drone scan are in [data/point_clouds](../../data/point_clouds/); `prep.py` used the full drone scan. `inputs/` holds the traced lines, so step 2 need not be repeated.
