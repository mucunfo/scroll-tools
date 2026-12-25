# Published meshes and axes, moved to the new volumes

Meshes and scroll axes that the open data bucket has on the first volume of the ten scrolls, in voxels of level 0 of the
reconstruction of December 2026: the segments, and the traces in `segments/raw/` that were not published again as a segment
(only their last version). Made by `python volumes/ready.py`; how far off they are is in [the README above](../README.md).
Coordinates are rounded to 1/8 of a voxel. The number after `-on-` in a name, or the first number in the name of an axis, is the
new volume. Nobody has corrected the meshes: a mistake of the original is still there. The files are deflate TIFF with predictor 3.

Meshes, axes and these copies: Vesuvius Challenge open data and its contributors,
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) ([text](LICENSE.txt)). Changed: the coordinates, and `meta.json`, where `moved` is new
and the seed, the list of channels and the settings of the tracing program are gone.

"Highest third" says whether the mesh enters the part of the scroll that is reserved for the evaluation of the
3D Ink Detection Prize, which may not be used for training.

"On a surface" is a check that the mesh really belongs to the first volume: the share of its cells on the published surface prediction,
less the same share with the mesh shifted 6 to 12 voxels along its normal, and the 95 % interval. The meshes fall in two
groups, up to 0.010 (left out, below) and from 0.030 (kept); the form of the check and its limit of 0.02 were chosen after looking at them.
It says nothing about how good the trace is.

| Scroll | File | z in the new volume | In the highest third? | On a surface: difference [95 %] |
|---|---|---|---|---|
| PHerc0125 | [`20261223220532-umbilicus-20260808111524.json`](PHerc0125/20261223220532-umbilicus-20260808111524.json) (axis) | | | |
| PHerc0211 | [`20261028201525-on-20261223201402-9.362um.tifxyz`](PHerc0211/20261028201525-on-20261223201402-9.362um.tifxyz) | 7557 to 9335 | no | +0.132 [+0.101, +0.164] |
| PHerc0211 | [`20261223201402-umbilicus-20260808112626.json`](PHerc0211/20261223201402-umbilicus-20260808112626.json) (axis) | | | |
| PHerc0358 | [`20261223203033-umbilicus-20260922235631.json`](PHerc0358/20261223203033-umbilicus-20260922235631.json) (axis) | | | |
| PHerc0813 | [`20261223203449-umbilicus-20260924033203.json`](PHerc0813/20261223203449-umbilicus-20260924033203.json) (axis) | | | |
| PHerc1203 | [`auto_grown_20250923163217042-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923163217042-on-20261223201356.tifxyz) | 5943 to 7985 | no | +0.056 [+0.043, +0.069] |
| PHerc1203 | [`auto_grown_20250923163219195-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923163219195-on-20261223201356.tifxyz) | 6062 to 7971 | no | +0.071 [+0.057, +0.085] |
| PHerc1203 | [`auto_grown_20250923163223390-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923163223390-on-20261223201356.tifxyz) | 6024 to 8249 | no | +0.081 [+0.065, +0.097] |
| PHerc1203 | [`auto_grown_20250923163227956-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923163227956-on-20261223201356.tifxyz) | 5954 to 8245 | no | +0.103 [+0.087, +0.121] |
| PHerc1203 | [`auto_grown_20250923163230146-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923163230146-on-20261223201356.tifxyz) | 6081 to 7990 | no | +0.107 [+0.084, +0.131] |
| PHerc1203 | [`auto_grown_20250923163231537-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923163231537-on-20261223201356.tifxyz) | 5718 to 8315 | no | +0.149 [+0.130, +0.168] |
| PHerc1203 | [`auto_grown_20250923163331524-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923163331524-on-20261223201356.tifxyz) | 5992 to 8127 | no | +0.206 [+0.189, +0.224] |
| PHerc1203 | [`auto_grown_20250923164241632-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923164241632-on-20261223201356.tifxyz) | 5775 to 8341 | no | +0.050 [+0.035, +0.068] |
| PHerc1203 | [`auto_grown_20250923164608661-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923164608661-on-20261223201356.tifxyz) | 5630 to 8382 | no | +0.140 [+0.124, +0.158] |
| PHerc1203 | [`auto_grown_20250923164615417-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923164615417-on-20261223201356.tifxyz) | 5620 to 8292 | no | +0.155 [+0.136, +0.175] |
| PHerc1203 | [`auto_grown_20250923164713356-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250923164713356-on-20261223201356.tifxyz) | 5916 to 8191 | no | +0.132 [+0.113, +0.151] |
| PHerc1203 | [`auto_grown_20250925165041633-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250925165041633-on-20261223201356.tifxyz) | 5460 to 8582 | no | +0.279 [+0.266, +0.293] |
| PHerc1203 | [`auto_grown_20250925223153537-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250925223153537-on-20261223201356.tifxyz) | 7335 to 9521 | no | +0.102 [+0.089, +0.115] |
| PHerc1203 | [`auto_grown_20250929222256117-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250929222256117-on-20261223201356.tifxyz) | 5532 to 8290 | no | +0.113 [+0.093, +0.135] |
| PHerc1203 | [`auto_grown_20250930000321811-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250930000321811-on-20261223201356.tifxyz) | 5615 to 8291 | no | +0.088 [+0.067, +0.108] |
| PHerc1203 | [`auto_grown_20250930104534929-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20250930104534929-on-20261223201356.tifxyz) | 5832 to 8700 | no | +0.100 [+0.081, +0.122] |
| PHerc1203 | [`auto_grown_20251005221856743-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20251005221856743-on-20261223201356.tifxyz) | 5414 to 9099 | no | +0.085 [+0.067, +0.103] |
| PHerc1203 | [`auto_grown_20251005230118636-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20251005230118636-on-20261223201356.tifxyz) | 5418 to 8500 | no | +0.081 [+0.062, +0.101] |
| PHerc1203 | [`auto_grown_20251005230830030-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20251005230830030-on-20261223201356.tifxyz) | 6129 to 8910 | no | +0.046 [+0.028, +0.065] |
| PHerc1203 | [`auto_grown_20251005230830031-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20251005230830031-on-20261223201356.tifxyz) | 5832 to 10176 | no | +0.051 [+0.033, +0.069] |
| PHerc1203 | [`auto_grown_20251005231446963-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20251005231446963-on-20261223201356.tifxyz) | 6228 to 8590 | no | +0.091 [+0.066, +0.115] |
| PHerc1203 | [`auto_grown_20251005231446965-on-20261223201356.tifxyz`](PHerc1203/auto_grown_20251005231446965-on-20261223201356.tifxyz) | 5416 to 9466 | no | +0.030 [+0.013, +0.048] |
| PHerc1203 | [`20261223201356-umbilicus-20260924035533.json`](PHerc1203/20261223201356-umbilicus-20260924035533.json) (axis) | | | |
| PHerc1447 | [`20250702235910-on-20261223155235-8.64um.tifxyz`](PHerc1447/20250702235910-on-20261223155235-8.64um.tifxyz) | 11266 to 14067 | no | +0.202 [+0.185, +0.218] |
| PHerc1447 | [`20250703025628-on-20261223155235-8.64um.tifxyz`](PHerc1447/20250703025628-on-20261223155235-8.64um.tifxyz) | 2948 to 6910 | no | +0.247 [+0.226, +0.270] |
| PHerc1447 | [`20250703034159-on-20261223155235-8.64um.tifxyz`](PHerc1447/20250703034159-on-20261223155235-8.64um.tifxyz) | 3628 to 7139 | no | +0.324 [+0.303, +0.344] |
| PHerc1447 | [`20251105093211-on-20261223155235-8.64um.tifxyz`](PHerc1447/20251105093211-on-20261223155235-8.64um.tifxyz) | 5780 to 15251 | no | +0.211 [+0.189, +0.234] |
| PHerc1447 | [`20260928183143-on-20261223155235-8.64um.tifxyz`](PHerc1447/20260928183143-on-20261223155235-8.64um.tifxyz) | 10964 to 14468 | no | +0.036 [+0.010, +0.063] |
| PHerc1447 | [`20260928183144-on-20261223155235-8.64um.tifxyz`](PHerc1447/20260928183144-on-20261223155235-8.64um.tifxyz) | 10965 to 14469 | no | +0.051 [+0.024, +0.078] |
| PHerc1447 | [`20260928183145-on-20261223155235-8.64um.tifxyz`](PHerc1447/20260928183145-on-20261223155235-8.64um.tifxyz) | 10962 to 14467 | no | +0.064 [+0.036, +0.093] |

## Left out

These carry the name of the first volume or lie in `segments/raw/`, but the check does not show that they follow a surface there.
We do not know why; they may have been traced on another reconstruction, and then moving them from the first volume would be wrong.

| Scroll | Mesh in the bucket | On a surface: difference [95 %] |
|---|---|---|
| PHerc1447 | `20250502180708-auto_grown_20250502160708188/mesh/20250502180708-on-20250521151220-8.64um.tifxyz` | +0.001 [-0.002, +0.004] |
| PHerc1447 | `20250502180748-auto_grown_20250502160748721/mesh/20250502180748-on-20250521151220-8.64um.tifxyz` | +0.003 [-0.001, +0.008] |
| PHerc1447 | `20250502182142-auto_grown_20250502161324419/mesh/20250502182142-on-20250521151220-8.64um.tifxyz` | -0.000 [-0.005, +0.005] |
| PHerc1447 | `20250502182456-auto_grown_20250502161202782/mesh/20250502182456-on-20250521151220-8.64um.tifxyz` | +0.005 [+0.001, +0.010] |
| PHerc1447 | `20250502183138-auto_grown_20250502162038685/mesh/20250502183138-on-20250521151220-8.64um.tifxyz` | -0.005 [-0.010, -0.000] |
| PHerc1447 | `20250502183421-auto_grown_20250502161744358/mesh/20250502183421-on-20250521151220-8.64um.tifxyz` | -0.006 [-0.013, +0.002] |
| PHerc1447 | `20250502184201-auto_grown_20250502163549332/mesh/20250502184201-on-20250521151220-8.64um.tifxyz` | -0.002 [-0.007, +0.003] |
| PHerc1447 | `20250502184658-auto_grown_20250502163923577/mesh/20250502184658-on-20250521151220-8.64um.tifxyz` | +0.001 [-0.005, +0.006] |
| PHerc1447 | `20250502184845-auto_grown_20250502164121265/mesh/20250502184845-on-20250521151220-8.64um.tifxyz` | +0.000 [-0.005, +0.005] |
| PHerc1447 | `20250502185519-auto_grown_20250502164303733/mesh/20250502185519-on-20250521151220-8.64um.tifxyz` | +0.001 [-0.003, +0.006] |
| PHerc1447 | `20250502205333-auto_grown_20250502181030065/mesh/20250502205333-on-20250521151220-8.64um.tifxyz` | -0.008 [-0.015, -0.001] |
| PHerc1447 | `raw/z_dbg_gen_00070_inp_hr` | +0.001 [-0.003, +0.004] |
| PHerc1447 | `raw/z_dbg_gen_00078_inp_hr` | -0.002 [-0.007, +0.003] |
| PHerc1447 | `raw/z_dbg_gen_00113_inp_hr` | -0.001 [-0.006, +0.004] |
| PHerc1447 | `raw/z_dbg_gen_00137_inp_hr` | +0.006 [-0.000, +0.013] |
| PHerc1447 | `raw/z_dbg_gen_00166_inp_hr` | +0.001 [-0.004, +0.007] |
| PHerc1447 | `raw/z_dbg_gen_00169_inp_hr` | +0.003 [-0.003, +0.009] |
| PHerc1447 | `raw/z_dbg_gen_00184` | -0.004 [-0.010, +0.003] |
| PHerc1447 | `raw/z_dbg_gen_00215` | +0.002 [-0.004, +0.007] |
| PHerc1447 | `raw/z_dbg_gen_00231` | -0.001 [-0.008, +0.005] |
| PHerc1447 | `raw/z_dbg_gen_00232` | +0.002 [-0.005, +0.009] |
| PHerc1447 | `raw/z_dbg_gen_00257` | +0.001 [-0.007, +0.009] |
| PHerc1447 | `raw/z_dbg_gen_00260` | -0.002 [-0.007, +0.004] |
| PHerc1447 | `raw/z_dbg_gen_00283_inp_hr` | +0.003 [-0.003, +0.009] |
| PHerc1447 | `raw/z_dbg_gen_00289` | -0.008 [-0.013, -0.002] |
| PHerc1447 | `raw/z_dbg_gen_00316` | +0.010 [+0.004, +0.016] |
| PHerc1447 | `raw/z_dbg_gen_00316_inp_hr` | +0.001 [-0.006, +0.008] |
| PHerc1447 | `raw/z_dbg_gen_00321` | -0.005 [-0.010, +0.000] |
| PHerc1447 | `raw/z_dbg_gen_00325_inp_hr` | +0.005 [+0.000, +0.010] |
| PHerc1447 | `raw/z_dbg_gen_00329` | -0.002 [-0.006, +0.002] |
| PHerc1447 | `raw/z_dbg_gen_00357` | -0.000 [-0.005, +0.004] |
| PHerc1447 | `raw/z_dbg_gen_00469` | +0.000 [-0.006, +0.007] |
| PHerc1447 | `raw/z_dbg_gen_00701` | -0.000 [-0.004, +0.004] |
