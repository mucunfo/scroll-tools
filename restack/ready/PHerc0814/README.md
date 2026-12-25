# PHerc0814: a published winding mesh, repaired

The published winding mesh of **PHerc0814** (slices 896 to 5496, a quarter of the height of the scroll; 82 windings, 1,167 cm²), repaired by [restack](../..). One `tifxyz` folder per winding, `w000` (innermost) to `w081`; nothing to unpack, 48 MB.

A spiral fit gives a whole scroll at once, but in places its windings run on the sheet next door. restack works out which winding every piece of papyrus belongs to and moves the mesh there. The original mesh is `PHerc0814_b1` of [GreenTomato5](https://huggingface.co/datasets/GreenTomato5/herculaneum-winding-meshes).

## Licence: CC BY-NC 4.0, not for commercial use

This mesh is made from the mesh of GreenTomato5 and from the scan and the surface prediction of the [Vesuvius Challenge open data](https://scrollprize.org/data). All three are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), and these files are published under the same licence. The MIT licence of the program does not cover it. What was changed: one node in three of the original grid was kept, and the nodes were moved; 42 % of them now lie on another winding. The authors of the originals did not check or endorse this version. How to cite the data: [credits](../../../README.md#credits).

## How good it is

Share of 1,305,620 reference points within 3 voxels (28 µm) of the mesh, on the right winding:

| original fit | each point to the nearest sheet (ours) | **this mesh** |
|---|---|---|
| 20.6 % | 33.9 % | **46.3 %** |

- **More than half of the reference points are still off.** Of the 17 windows of 256 slices, the two lowest and the three highest stay poor (1 % to 27 %).
- **In the lowest window (slices 896 to 1152) this mesh is worse than the original:** 0.8 % against 2.7 %. It beats the original in the other 16, and the nearest sheet in 15 of the 17.
- About one in four points that were right in the original are wrong here; in the lowest window, seven in eight.
- The reference is mostly segments that were grown automatically, not drawn by people.
- It is a tuned result: we chose how the bands of slices hand over to each other by looking at this same scroll.
- Winding numbers are not reliable over the whole scroll. Holes of the original stay holes.
- Reading was tested on one page of this scroll only, from a band solved alone, not from these files. The ink map improved (AUC 0.66 to 0.73) and was still far from readable.
- Nobody has checked these surfaces by hand.

`state.tif` says where each node lies: 3, on papyrus, 85 %; 2, between papyrus of the same winding, 11 %; 1, carried along by the windings around it, 3 %; 4, between two sheets at a seam, 1 %. `turn_shift.tif`, `stability.tif` and `changes.csv` say what changed. `w018` is `order_inner_to_outer` 18 in `windings.csv` of the original; -1 in `x`, `y`, `z` = no surface; `report.json` holds the settings, times and scores of the solve.

## Open it

Coordinates are voxels of level 0, rounded to 1/8 of a voxel (1.2 µm) to keep the files small, of `PHerc0814/volumes/20250804134230-9.362um-1.2m-113keV-masked.zarr`.

- **VC3D** (tried with VC3D 54e1f07 of 25 December 2026: all 82 windings open and lie where they should): *File > Open Data Catalog...*, PHerc0814, *Create Project...*, tick volume 20250804134230, *Create and Open*. Then *File > Stores > Import from Folder...*: *tifxyz surfaces*, this folder, *New* for the UUID namespace, *Bind to the active volume* ticked, scale 1. Click a winding in *Volume Package*; Ctrl+click on it moves the slices there. [Picture](../../README.md#open-it-in-vc3d). A copy of this folder from before 25 December 2026 is refused; only the number type of `turn_shift.tif` has changed.
- **Official renderer** (tried on a crop of winding `w060`: papyrus fibres, with holes):

```bash
vc_render_tifxyz -v https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0814/volumes/20250804134230-9.362um-1.2m-113keV-masked.zarr -s w060 -g 0 --scale 1 --strict-scale --tif-output w060_render
```

## Make it again

Commit 2c91306, in the folder `restack`. 71 minutes for the solve and the mesh on a shared 4-core machine, after about two hours of reading the scroll; 1.8 GB of memory.

```bash
python examples/fetch_fit.py PHerc0814_b1 fit/PHerc0814
python restack.py --fit fit/PHerc0814 --hand -1 --um 9.362 --out out/PHerc0814 --work out/work0814 \
  --pred https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0814/representations/predictions/surfaces/20250804134230-surface-20260413222639-surface-m7-L0-th0.2.zarr
```

