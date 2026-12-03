"""
Visualize an sm_gco result saved by run_sm_gco.py with polyscope.

Usage:
    python show_matching.py results/spot_surf__spot_surf.npz
    python show_matching.py results/spot_surf__spot_surf.npz --screenshot
        (no window; saves results/spot_surf__spot_surf.png)
    --axes=z,x,y   data axes to show as screen right, up, toward viewer
                   (default x,y,z; prefix '-' to flip)

Shape X is colored by its vertex positions; shape Y receives those colors
through the point map, so a good matching shows the same color pattern on both.
"""
import sys

import numpy as np
import polyscope as ps

args = sys.argv[1:]
screenshot = "--screenshot" in args
axes = next((a.split("=", 1)[1] for a in args if a.startswith("--axes=")), "x,y,z")
args = [a for a in args if not a.startswith("--")]
path = args[0] if args else "results/spot_surf__spot_surf.npz"
d = np.load(path)
vx, fx, vy, fy = d["vx"], d["fx"], d["vy"], d["fy"]
point_map = np.asarray(d["point_map"]).astype(int)

# GCOSM was called as GCOSM(vy, fy, vx, fx, ...), so inside sm_gco "X" is our Y.
# point_map rows are (index into vy, matched index into vx).
idx_y, idx_x = point_map[:, 0], point_map[:, 1]
assert idx_y.max() < len(vy) and idx_x.max() < len(vx), "point_map does not fit the meshes"
print(f"point_map: {len(point_map)} rows, {len(np.unique(idx_x))} distinct X vertices used")

# ----------------------------------------------------------------------------
# CSV export: row i = target (Y) vertex matched to source (X) vertex i.
# point_map goes Y -> X, so it is inverted here. If several Y vertices map to
# the same X vertex, the first one is kept; X vertices with no match get -1.
# ----------------------------------------------------------------------------
x_to_y = np.full(len(vx), -1, dtype=int)
first = np.unique(idx_x, return_index=True)[1]
x_to_y[idx_x[first]] = idx_y[first]
csv_path = path.rsplit(".", 1)[0] + ".csv"
np.savetxt(csv_path, x_to_y, fmt="%d", header="target_vertex", comments="")
n_unmatched = int((x_to_y < 0).sum())
print(f"Wrote {csv_path} ({len(vx)} rows, {n_unmatched} source vertices without a match = -1)")

# color X by normalized coordinates
cx = (vx - vx.min(0)) / (np.ptp(vx, axis=0) + 1e-12)

# transfer colors to Y (vertices without a match stay grey)
cy = np.full((len(vy), 3), 0.6)
cy[idx_y] = cx[idx_x]

# reorient for display (colors and CSV above use the original coordinates)
def reorient(v):
    return np.stack([(-1 if a.startswith("-") else 1) * v[:, "xyz".index(a[-1])]
                     for a in axes.split(",")], axis=1)

vx, vy = reorient(vx), reorient(vy)

# place Y next to X
offset = np.array([1.5 * np.ptp(vx[:, 0]) + 0.2, 0.0, 0.0])
vy_shift = vy + offset

ps.init()
ps.set_up_dir("y_up")
ps.set_ground_plane_mode("shadow_only")

mx = ps.register_surface_mesh("X (source)", vx, fx, smooth_shade=True)
mx.add_color_quantity("xyz color", cx, enabled=True)

my = ps.register_surface_mesh("Y (colors via point map)", vy_shift, fy, smooth_shade=True)
my.add_color_quantity("transferred color", cy, enabled=True)

# a few correspondence lines (toggle in the UI)
n_lines = min(200, len(point_map))
sel = np.random.default_rng(0).choice(len(point_map), n_lines, replace=False)
nodes = np.vstack([vy_shift[idx_y[sel]], vx[idx_x[sel]]])
edges = np.stack([np.arange(n_lines), np.arange(n_lines) + n_lines], axis=1)
lines = ps.register_curve_network("correspondences", nodes, edges, enabled=False)
lines.add_color_quantity("color", np.vstack([cx[idx_x[sel]]] * 2), defined_on="nodes", enabled=True)
lines.set_radius(0.002, relative=True)

if screenshot:
    png_path = path.rsplit(".", 1)[0] + ".png"
    ps.screenshot(png_path, transparent_bg=False)
    print(f"Wrote {png_path}")
else:
    ps.show()
