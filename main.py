"""
Shape matching with sm_gco on two .obj meshes from ../data/.

Usage:
    python run_sm_gco.py                      # uses the first two .obj files in ../data/
    python run_sm_gco.py shape_x.obj shape_y.obj
"""
import sys
import time
from pathlib import Path

import numpy as np
import igl
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from sm_gco import GCOSM, COST_MODE, TriangleWiseOpts

DATA_DIR = (Path(__file__).resolve().parent / ".." / "data").resolve()
OUT_DIR = Path(__file__).resolve().parent / "results"


# ----------------------------------------------------------------------------
# Mesh loading / features
# ----------------------------------------------------------------------------
def load_mesh(path):
    v, f = igl.read_triangle_mesh(str(path))
    v = np.asarray(v, dtype=np.float64)
    f = np.asarray(f, dtype=np.int32)
    if len(f) == 0:
        raise ValueError(f"{path} has no faces")
    # center and scale to unit surface area so both shapes are comparable
    v = v - v.mean(axis=0)
    area = 0.5 * igl.doublearea(v, f).sum()
    v = v / np.sqrt(area)
    return v, f


def lumped_mass(v, f):
    """Barycentric lumped mass matrix (1/3 of adjacent triangle areas per vertex)."""
    tri_area = 0.5 * igl.doublearea(v, f)
    m = np.zeros(len(v))
    for k in range(3):
        np.add.at(m, f[:, k], tri_area / 3.0)
    return sp.diags(m)


def laplace_beltrami_eig(v, f, k):
    L = -igl.cotmatrix(v, f)          # positive semi-definite stiffness matrix
    M = lumped_mass(v, f)
    k = min(k, len(v) - 2)
    evals, evecs = spla.eigsh(L.tocsc(), k=k, M=M.tocsc(), sigma=-1e-8, which="LM")
    order = np.argsort(evals)
    return np.clip(evals[order], 0.0, None), evecs[:, order]


def wave_kernel_signature(evals, evecs, n_desc=100, variance=6.0):
    """Wave Kernel Signature (Aubry et al. 2011), shape (n_vertices, n_desc)."""
    evals, evecs = evals[1:], evecs[:, 1:]          # drop the constant eigenpair
    log_e = np.log(np.maximum(evals, 1e-12))
    energies = np.linspace(log_e[0], log_e[-1] / 1.02, n_desc)
    sigma = variance * (energies[1] - energies[0])
    coefs = np.exp(-((energies[:, None] - log_e[None, :]) ** 2) / (2 * sigma ** 2))
    wks = (evecs ** 2) @ coefs.T
    wks /= coefs.sum(axis=1)[None, :]
    # per-descriptor normalisation so every channel has similar scale
    wks /= np.linalg.norm(wks, axis=0, keepdims=True) + 1e-12
    return wks


def compute_features(v, f, n_eig=128, n_desc=100):
    evals, evecs = laplace_beltrami_eig(v, f, n_eig)
    return wave_kernel_signature(evals, evecs, n_desc)


# ----------------------------------------------------------------------------
# Pick input shapes
# ----------------------------------------------------------------------------
if len(sys.argv) >= 3:
    path_x, path_y = Path(sys.argv[1]), Path(sys.argv[2])
    if not path_x.is_absolute():
        path_x = DATA_DIR / path_x
    if not path_y.is_absolute():
        path_y = DATA_DIR / path_y
else:
    objs = sorted(DATA_DIR.glob("*.obj"))
    if len(objs) < 2:
        sys.exit(f"Need at least two .obj files in {DATA_DIR}, found {len(objs)}")
    path_x, path_y = objs[0], objs[1]

print(f"Shape X: {path_x}\nShape Y: {path_y}")

# ----------------------------------------------------------------------------
# Options (same as the repo example)
# ----------------------------------------------------------------------------
opts = TriangleWiseOpts()
opts.algorithm = 5  # 0 alpha-beta swap, 1 alpha expansion, 5 custom alpha expansion
opts.cost_mode = COST_MODE.MULTIPLE_LABLE_SPACE_GEODIST

opts.smooth_weight = 10000.0
opts.unary_weight = 1.0
opts.smooth_scale_before_robust = 0.1 #1.0

opts.robust_cost = 8 #0

opts.lable_space_cycle_size = 4
opts.lable_space_angle_thres = np.pi / 3
opts.lable_space_degenerate = True

opts.set_initial_lables = 4

opts.glue_solution = True

#opts.label_order = 4
#opts.membrane_energy_weight = 0.0
#opts.bending_energy_weight = 0.0
#opts.feature_weight = 1.0
#opts.same_label_cost = 0.0

maxiter = -1  # run until converged

# ----------------------------------------------------------------------------
# Load shapes and compute per-vertex features
# ----------------------------------------------------------------------------
vx, fx = load_mesh(path_x)
vy, fy = load_mesh(path_y)
print(f"X: {len(vx)} vertices, {len(fx)} faces | Y: {len(vy)} vertices, {len(fy)} faces")
if max(len(fx), len(fy)) > 2000:
    print("Warning: the label space grows quickly with mesh size; "
          "consider decimating to a few hundred to ~1000 faces first.")

t0 = time.time()
feat_x = compute_features(vx, fx)
feat_y = compute_features(vy, fy)
print(f"Features computed in {time.time() - t0:.1f} s, dim = {feat_x.shape[1]}")

# ----------------------------------------------------------------------------
# Feature difference matrix (len(vx) x len(vy))
# ----------------------------------------------------------------------------
feature_difference = np.linalg.norm(feat_x[:, None, :] - feat_y[None, :, :], axis=2)

def orient_outward(v, f):
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    signed_vol = np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0
    return f[:, ::-1].copy() if signed_vol < 0 else f

fx = orient_outward(vx, fx)
fy = orient_outward(vy, fy)

#fx, _ = igl.orient_outward(vx, fx, np.ones_like(fx)[:, 0])
#fy, _ = igl.orient_outward(vy, fy, np.ones_like(fy)[:, 0])

# ----------------------------------------------------------------------------
# Run the matching (note: GCOSM takes shape Y first, then X)
# ----------------------------------------------------------------------------
smgco = GCOSM(vy, fy, vx, fx, np.ascontiguousarray(feature_difference.T))
smgco.set_max_iter(maxiter)
optime, point_map, tri_tri_matching, raw_matching, raw_tri_tri_matching = smgco.triangle_wise(opts)
print(f"Took {optime} s")

# ----------------------------------------------------------------------------
# Save results
# ----------------------------------------------------------------------------
OUT_DIR.mkdir(exist_ok=True)
out_file = OUT_DIR / f"{path_x.stem}__{path_y.stem}.npz"
np.savez(out_file,
         point_map=point_map,
         tri_tri_matching=tri_tri_matching,
         raw_matching=raw_matching,
         raw_tri_tri_matching=raw_tri_tri_matching,
         vx=vx, fx=fx, vy=vy, fy=fy)
print(f"Saved results to {out_file}")
