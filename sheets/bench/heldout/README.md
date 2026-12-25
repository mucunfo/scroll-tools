# The held-out check, to repeat

Coordinates, scores and programs behind [docs/HELDOUT.md](../../../docs/HELDOUT.md). From a clone with the whole history and `pip install -r requirements.txt`, one command for each block:

```
cd sheets/bench/heldout
python repeat.py 1667-f640              # sheets, about 1 minute: covered, purity, mixed, next to the published row
python repeat.py --ink 1667-e640        # ink on the traced sheets and on the published mesh, at the same labelled points
python repeat.py --page 0139-w044-0     # ink on one window of a published mesh, against its label
```

It runs `sheets.py` and `ink.py` of commit `28a193d`, the one that was measured; `--tool ../../..` runs the present ones. The scan, the meshes and the labels are read from the public bucket, only the parts that are needed. No graphics card.

| file | what is in it |
|---|---|
| `blocks.json` | corner and size of the 14 blocks (`block`), the small cubes (`cube`) and the three blocks added for ink (`ink`), in the format of [`../blocks.json`](../blocks.json) |
| `scores.csv` | every score of every method on every block: patches of 0.1, 0.02 and 0.5 cm² or more, trusted and whole reference, processor time, memory |
| `pairs.json`, `read_cells.npz` | the pairs of block and segment: mesh, label, the part of the mesh that was read and compared, points, AUC of both |
| `pages.json` | the 15 windows of published meshes: rows and columns, label, AUC |
| `controls.csv` | the score of every control map, on 15 published pages and 22 traced sheets (`ink.py --controls`) |
| `../references.json` | under `PHerc1667`, the 20 published meshes that judge its blocks; only this folder uses them |
| `surface/` | the surface prediction of the six PHerc1667 blocks, which has no published one: one bit per voxel, z y x, `xz` |
| `surface_m7.py` | how that prediction was made with the official model; not needed to repeat a score |

**Time.** On two threads of a shared processor, downloads included: 1 to 4 minutes for a block of the sheets table, 5 to 10 for a page. Ink takes 5 minutes of processor time on 1667-e640, 13 to 45 on the other PHerc1667 blocks, 29 on 0139-ink1, and about 100 on each of P4-ink1 and P4-ink2.

**The rivals**, with the programs that [RIVALS.md](../RIVALS.md) names, from `sheets/bench`:

```
export PY="python3 heldout/repeat.py --bench" SHEETS_BENCH_WORK=heldout/work
VILLA=villa/spiral-fitting VILLA_PY=python-with-its-requirements VC_BIN=folder-with-vc-binaries rivals/run_all.sh 1667-f640
$PY table.py sheets tracks_dense tracks growpatch --role block --md --per-block
```

They stop on processor time, so another machine gives them a little more or less.

**What we repeated** in a fresh clone with a fresh Python environment: 1667-f640, 0139-d1024 and P4-d1024 with `sheets.py`, and 1667-f640 with the two track graphs of `rivals/tracks.py`. Every score came out the same to the last digit; only the processor time moved. Ink on 1667-e640 (AUC 0.845 and 0.828), on 0139-ink1 (its two pairs) and page 0139-w044-0 (0.892) are the same to three decimals. GrowPatch and the other blocks were not run again. The rivals and `surface_m7.py` ran in the environment we already had. One tile of 1667-f640 made again with `surface_m7.py` differs from the file in 0.02 % of its voxels.

**What is not here.** PHerc0332 and the stretch of PHerc0172 are still closed: no coordinate of them is in this repository. The blocks were drawn by lot together with those, so the draw itself will be published when they are opened. The scribbles in 3-D that we also looked at are not in `docs/HELDOUT.md` and not here.

`surface/` and `read_cells.npz` are made from the [Vesuvius Challenge open data](https://scrollprize.org/data) and keep its licence, CC BY-NC 4.0 ([credits](../../../README.md#credits)).
