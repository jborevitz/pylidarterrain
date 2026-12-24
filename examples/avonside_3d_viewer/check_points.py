"""Field check points for the 3D viewer: the CSV in, docs/avonside-3d/checks.json out.

    python examples/avonside_3d_viewer/check_points.py

Runs from the repository alone. Heights come from the 5 m farm terrain in site.json.
"""
import base64, csv, json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
VIEWER = ROOT / "docs/avonside-3d"
TYPES = ["Tall moist forest", "North-facing dry woodland", "Lower shrubby forest", "not classed"]

site = json.loads((VIEWER / "site.json").read_text())
farm = site["farm"]
z = np.frombuffer(base64.b64decode(farm["z"]), "<i2").reshape(farm["h"], farm["w"]) / 10


def height(e, n):
    """Bilinear height on the farm grid, in viewer metres."""
    c, r = (e - farm["x0"]) / farm["res"], (farm["y1"] - n) / farm["res"]
    j, i = int(c), int(r)
    u, v = c - j, r - i
    return float((z[i, j] * (1 - u) + z[i, j + 1] * u) * (1 - v) + (z[i + 1, j] * (1 - u) + z[i + 1, j + 1] * u) * v)


out = []
with open(ROOT / "examples/avonside_vegetation/data/avonside_field_check_points.csv", newline="") as f:
    for row in csv.DictReader(f):
        e, n = float(row["easting"]) - site["e0"], float(row["northing"]) - site["n0"]
        kind = TYPES.index(row["satellite_class"]) if row["type"] == "tree" else 4
        out.append(dict(id=row["id"], kind=kind, p=[round(e, 1), round(n, 1), round(height(e, n), 1)]))
        ahd = out[-1]["p"][2] + site["z0"] - site["off"]
        if abs(ahd - float(row["elev_m"])) > 3:
            print(row["id"], "viewer %.1f m AHD, table %s" % (ahd, row["elev_m"]))
(VIEWER / "checks.json").write_text(json.dumps(out, separators=(",", ":")))
print(len(out), "check points")
