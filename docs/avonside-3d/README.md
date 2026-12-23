# Avonside 3D viewer

Open it at https://jborevitz.github.io/pylidarterrain/avonside-3d/

A static page: `index.html` plus the data files beside it. No build step. To run it locally,
start `python -m http.server` in this folder and open http://localhost:8000.

| file | what it holds | from |
|---|---|---|
| `site.json`, `ground.jpg`, `trees.json` | ground at 0.5 m, photo and low points around the house | February 2026 drone point cloud |
| `site.json` (`farm`), `farm.jpg` | farm terrain at 5 m | ground returns of the 2018 LiDAR, four ELVIS tiles |
| `crowns.json` | crown centre, height, radius and base | `units.crowns` on a 1.5 m canopy height model of the 2018 LiDAR, seeds 3 m apart |
| `lines.json` | boundary, creeks, contours, trails, pond, pump and weir sites | trail GPX files in this repository; `pychannelform` and `pylandstore` data and figures |
| `model.json` | exterior of the proposed house and shed | architect's drawing; interior left out |

## Limits

- For looking, not for set-out. Farm terrain agrees with the 500 sample points of the 3 m grid to 0.2 m rms.
- Drone heights read about 31 m above AHD and the offset drifts by several metres across the scan.
- Creeks (other than Jacob's Creek) and the title outline were traced from map figures and are good to a few metres.
- Tree crowns are from 2018. In dense forest one crown can be several trees. Near the house, crowns that the 2026 drone scan no longer shows are left out. Crown bases are capped at 45% of height, because sparse returns read them too high.
- Colours, grass and the fill under the shed are illustrative.

## Credits

LiDAR-derived layers: (c) State of New South Wales (Spatial Services), through ELVIS.
