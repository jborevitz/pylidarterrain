# Avonside 3D viewer

Open it at https://jborevitz.github.io/pylidarterrain/avonside-3d/

A static page: `index.html` plus the data files beside it. No build step. To run it locally,
start `python -m http.server` in this folder and open http://localhost:8000.

| file | what it holds | from |
|---|---|---|
| `site.json`, `ground.jpg`, `trees.json` | ground at 0.5 m, photo and low points around the house | February 2026 drone point cloud |
| `site.json` (`farm`), `farm.jpg` | farm terrain at 8 m | Copernicus GLO-30, corrected to LiDAR points, traced contours and trail heights |
| `crowns.json` | tree positions and heights | 3 m tree mask from the 2018 LiDAR (`terrasim-avonside`); drone scan near the house |
| `lines.json` | boundary, creeks, contours, trails, pond, pump and weir sites | trail GPX files in this repository; `pychannelform` and `pylandstore` data and figures |
| `model.json` | exterior of the proposed house and shed | architect's drawing; interior left out |

## Limits

- For looking, not for set-out. Farm terrain is typically within 0.4 m of held-out LiDAR points (rms 1.1 m).
- Drone heights read about 31 m above AHD and the offset drifts by several metres across the scan.
- Creeks (other than Jacob's Creek), working contours and the title outline were traced from map figures and are good to a few metres.
- Tree cover is from 2018. Colours, grass and the fill under the shed are illustrative.

## Credits

LiDAR-derived layers: (c) State of New South Wales (Spatial Services), through ELVIS.
Wider terrain: Copernicus DEM GLO-30, ESA / Airbus DS.
