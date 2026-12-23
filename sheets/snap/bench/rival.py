"""The official snap, on the same vertices: snap_to_paper of villa/lasagna/offset_ct_snap.py (nearest ridge of CT intensity).
Set VILLA to a checkout of github.com/ScrollPrize/villa. Its lengths are in voxels of a 2.4 um scan, so on our 9.4 um blocks it is
run twice: with its defaults, and with every length scaled by 0.256 to the same micrometres. run_native.py runs it at 2.4 um."""
import os, sys, warnings
import numpy as np
from scipy import ndimage as ni

sys.path.insert(0, os.path.join(os.environ.get("VILLA", "villa"), "lasagna"))
LENGTHS = ["dense_step_vox", "reach_vox", "profile_smooth_vox", "anchor_snap_vox", "follow_tol_vox", "island_step_vox", "consensus_tol_vox"]


def params(f=1.0):
    import offset_ct_snap as oc
    p = dict(oc.PARAMS)
    for k in LENGTHS:
        p[k] = int(round(p[k] * f)) if k == "reach_vox" else type(p[k])(p[k] * f)
    return p


def snap(ct, P, v, p):
    """P zyx in voxels of ct -> positions and which vertices it placed"""
    import offset_ct_snap as oc
    near = ni.distance_transform_edt(~v, return_distances=False, return_indices=True)     # it wants a full grid
    lo = np.maximum(np.floor(P[v].min(0)).astype(int) - p["reach_vox"] - 3, 0)
    hi = np.minimum(np.ceil(P[v].max(0)).astype(int) + p["reach_vox"] + 4, ct.shape)
    box = np.asarray(ct[tuple(slice(a, b) for a, b in zip(lo, hi))])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = oc.snap_to_paper(P[tuple(near)][..., ::-1].astype(np.float64), box, lo[::-1].astype(float), p)
    return s.snapped[..., ::-1].astype(np.float32), v & (s.state > 0)
