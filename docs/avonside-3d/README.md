# Avonside 3D viewer

Open it at https://jborevitz.github.io/pylidarterrain/avonside-3d/

A static page: `index.html` plus the data files beside it. No build step. To run it locally,
start `python -m http.server` in this folder and open http://localhost:8000.

| file | what it holds | from |
|---|---|---|
| `site.json`, `ground.jpg`, `trees.json` | ground at 0.5 m, photo and low points around the house | February 2026 drone point cloud |
| `site.json` (`farm`), `farm.jpg` | farm terrain at 5 m | ground returns of the 2018 LiDAR, four ELVIS tiles |
| `crowns.json` | crown centre, height, radius, base and forest type | 2018 LiDAR and Sentinel-2 colour: [examples/avonside_vegetation](../../examples/avonside_vegetation/) |
| `lines.json` | boundary, creeks, contours, trails, pond, pump and weir sites | trail GPX files in this repository; `pychannelform` and `pylandstore` data and figures |
| `checks.json` | 43 field check points, off until switched on | `check_points.py`, from the table in [examples/avonside_vegetation](../../examples/avonside_vegetation/) |
| `model.json` | exterior of the proposed house and shed | architect's drawing; interior left out |

The page data is written by the scripts in [examples/avonside_3d_viewer](../../examples/avonside_3d_viewer/).

## Limits

- For looking, not for set-out. Farm terrain agrees with the 500 sample points of the 3 m grid to 0.2 m rms.
- Drone heights read about 31 m above AHD and the offset drifts by several metres across the scan.
- Creeks (other than Jacob's Creek) and the title outline were traced from map figures and are good to a few metres.
- Tree crowns are from 2018. In dense forest one crown can be several trees. Near the house, crowns that the 2026 drone scan no longer shows are left out. Crown bases are capped at 45% of height, because sparse returns read them too high.
- The three forest types are groups by satellite colour, not confirmed species. Red stringybark (*Eucalyptus macrorhyncha*) over blackthorn (*Bursaria spinosa*) in the north-facing woodland is Justin's field observation; single bushes are not mapped.
- Colours, grass and the fill under the shed are illustrative.

## Credits

LiDAR-derived layers: (c) State of New South Wales (Spatial Services), through ELVIS.
Forest types: contains modified Copernicus Sentinel data 2017 to 2026.
