# volumes: the new reconstructions of December 2026, ready to use with what is already published

On 23 December 2026 new reconstructions of ten Grand Prize scrolls appeared in the open data bucket, made again from the same X-rays. They are sharper, but a surface, a label or an ink map made on the first volume does not fit them: along the scroll the two drift apart by as much as 73 voxels.
This folder has the change of coordinates for the ten scrolls, both ways, a command that moves any `tifxyz` sheet, and the reader for the compressed format in which the new volumes are published.

![The same mesh in the two volumes](img/1447.jpg)

*PHerc1447, published mesh w058 (CC BY-NC 4.0). Left: in the first volume. Middle: in the new volume, after `move.py`. Right: in the new volume with the coordinates left as they were.*

## Already moved, ready to download

**[`ready/`](ready)** has published meshes and scroll axes of these scrolls, already in the coordinates of the new volumes: 30 meshes (1 of PHerc0211, 22 of PHerc1203, 7 of PHerc1447) and the axes of five scrolls (PHerc0125, 0211, 0358, 0813, 1203), 3 MB in all. The other scrolls have no published mesh.
Published meshes that do not follow a predicted surface in the first volume, 11 of them with its number in their name, were left out; the list is there too. `python volumes/ready.py` makes the folder again.

## Move a sheet

```bash
pip install -r requirements.txt "vc-delta3d>=0.3.2"
python volumes/move.py PHerc1447 old-to-new SHEET.tifxyz OUT.tifxyz
python volumes/move.py PHerc1447 new-to-old SHEET.tifxyz OUT.tifxyz
```

`SHEET.tifxyz` is a folder or a web address, in voxels of level 0 as the published segments are. The grid of the sheet does not change, so masks and labels drawn on it stay in place: the files next to `x.tif` in a local folder are copied along, from a web address only `mask.tif`. The command stops if the sheet says that it lies on the other volume, for instance because it was moved before. A scroll axis works the same way (an `umbilicus.json` with `control_points`, as published), and so does a text file with `z y x` on each line.
It takes a second or two and does not read the scan (`vc-delta3d` is only needed to open the new volumes, not to move a sheet).

From Python: `Transform.load('PHerc1447').to_new(points)` and `.to_old(points)` in [`transform.py`](transform.py), points as `z, y, x`.

## The ten scrolls, and how far off the result is

Error of the position, in voxels of level 0 (8.64 or 9.362 µm), at places that took no part in the fit:

| Scroll | First volume -> new volume | Median | 95 % below | Outer fifth: median, 95 % | Whole bands left out: median | Worst seen | Matrix alone: median |
|---|---|---|---|---|---|---|---|
| PHerc0125 | 20250821151825 -> 20261223220532 | **0.14** | 0.44 | 0.26, 0.56 | 0.13 | 1.49 | 0.37 |
| PHerc0191 | 20250821151635 -> 20261223220531 | **0.23** | 0.71 | 0.38, 1.32 | 0.18 | 2.56 | 0.28 |
| PHerc0211 | 20250821151803 -> 20261223201402 | **0.16** | 0.41 | 0.24, 0.75 | 0.17 | 3.60 | 0.34 |
| PHerc0257 | 20250821151750 -> 20261223202814 | **0.11** | 0.32 | 0.19, 0.41 | 0.12 | 1.09 | 0.30 |
| PHerc0268 | 20251110183117 -> 20261223214137 | **0.35** | 0.71 | 0.41, 0.74 | 0.33 | 1.46 | 0.81 |
| PHerc0358 | 20250821151737 -> 20261223203033 | **0.27** | 0.94 | 0.43, 1.32 | 0.28 | 1.73 | 0.67 |
| PHerc0813 | 20250821151723 -> 20261223203449 | **0.11** | 0.31 | 0.17, 0.37 | 0.12 | 0.56 | 0.19 |
| PHerc1203 | 20250820131727 -> 20261223201356 | **0.15** | 0.35 | 0.27, 0.60 | 0.15 | 0.76 | 0.30 |
| PHerc1218 | 20250521120456 -> 20261223210333 | **0.27** | 0.63 | 0.33, 0.77 | 0.27 | 1.65 | 0.60 |
| PHerc1447 | 20250521151220 -> 20261223155235 | **0.25** | 0.55 | 0.27, 0.52 | 0.25 | 1.07 | 0.54 |

"95 % below" and "outer fifth" come from the second set of places, about 460 per scroll; the outer fifth is the fifth of them farthest from the axis. "Whole bands left out" is another check, on the first set: the same fit without one band of 512 slices in three, measured inside those bands. "Worst seen" is the largest error of any trusted place in either set and either check. "Matrix alone" is the best plain 3 x 4 matrix, which is what the files in the format of the bucket hold.

**These are not bounds.** They hold for cubes that lie inside the masked papyrus and look alike in the two volumes (correlation of 0.9 or more), found within a few voxels of where they were expected. Of the measured places 2 % did not pass, and 8 % on PHerc0268. A second AI agent, with its own program and its own places on five of the scrolls, found the same medians, and on PHerc0211 errors of 2 to 3 voxels at two places that we had left out and up to 2.9 at the rim.

**Where it is worst.** Errors of more than one voxel are nearly all in y and x, on the outer turns and on loose pieces. We measured the worst places of two scrolls again with cubes of 48 and 96 voxels (that script is not here) and most of the difference stayed, in the same direction: there the two reconstructions really differ, and a smooth function does not follow them.
Next to a seam (see below) z can be off by the height of the step if the seam is a little off its place. If a sheet has to sit better than all this, try [`sheets/snap/`](../sheets/snap) on it after moving it (we have not measured what that gives in the new volumes).

**Below and above the measured heights** (`measured_from_to_z` in the JSON; the lowest 4 to 11 % and the highest 2 to 8 % of the slices lie outside) the function goes on in a straight line and nobody has checked it.

## Which z is the highest third?

The [3D Ink Detection Prize](https://scrollprize.org/prizes) is judged on the highest third of the *first* volume, and the same piece of papyrus may not be used for training in any other reconstruction. In the new volumes that piece begins here:

| Scroll | First volume: z from | New volume: z from |
|---|---|---|
| PHerc0125 | 13893 | 13929 to 13931 |
| PHerc0191 | 12651 | 12684 to 12686 |
| PHerc0211 | 12944 | 12978 to 12980 |
| PHerc0257 | 12581 | 12614 to 12616 |
| PHerc0268 | 9889 | 9876 to 9879 |
| PHerc0358 | 9829 | 9817 to 9822 |
| PHerc0813 | 11329 | 11356 to 11357 |
| PHerc1203 | 12651 | 12682 to 12685 |
| PHerc1218 | 15498 | 15474 to 15477 |
| PHerc1447 | 16198 | 16173 to 16176 |

The cut is not quite flat in the new volume, hence two numbers, the lowest and the highest z of the cut according to the transform, rounded outwards. They are good to about a voxel. To stay out of the reserved piece, end well below the first number: a few slices, plus the depth of whatever cube or stack of layers you read. This is our reading of the rule and our measurement, not a statement of the organisers.

## What is in the files

`transforms/PHerc1447.json` holds the whole function, its error and the numbers of the tables above:

- **a stretch along z** of about 0.3 %, a shift and a small tilt: most of the drift;
- **seams**: some first volumes were put together from pieces of the scan. At the joints z jumps by 0.2 to 1.2 voxels;
- **rings**: the scans were also put side by side, and at the distances from the axis where they meet the shift changes by up to a voxel;
- **a wave** that goes around the axis once per turn of the helical scan (about 1,050 or 1,000 slices). It is 0.7 voxel high on PHerc0268, PHerc1218 and PHerc1447, which is why a matrix alone stays above half a voxel there, and less than 0.1 on PHerc0125, PHerc0211 and PHerc0257.

The other scrolls have no wave, and a seam or a wave is only written down where it takes away at least a fifth of the squared error in z. All of this describes the difference between the two volumes; it does not say which of them is closer to the papyrus.

`transforms/PHerc1447/20261223155235-to-20250521151220-r1/` has the layout of the `transforms/` folders of the bucket: points `x, y, z`, from the new volume to the first one, one 3 x 4 matrix, and every measured pair as a landmark. It has the same keys as the published files; we have not opened it in VC3D. It has the error of the column "matrix alone".

## Does ink read better in the new volume?

No difference that we can show. The model of [`ink/`](../ink) read four labelled pages of PHerc1447 (published meshes w058 and w060, published labels) in both volumes, with the same settings; AUC against the labels, 0.5 is chance:

| Page | First volume | New volume | New less first [95 %] | New, matrix alone | New, mesh not moved |
|---|---|---|---|---|---|
| w058-0 | 0.875 | 0.871 | -0.004 [-0.028, +0.014] | 0.872 | 0.471 |
| w058-1 | 0.777 | 0.794 | +0.017 [-0.014, +0.049] | 0.794 | 0.663 |
| w060-0 | 0.766 | 0.755 | -0.011 [-0.030, +0.005] | 0.751 | 0.612 |
| w060-1 | 0.837 | 0.851 | +0.014 [-0.007, +0.036] | 0.850 | 0.591 |
| mean of the pages | 0.814 | 0.818 | +0.004 [-0.009, +0.015] | 0.817 | 0.584 |

The interval is from drawing squares of 256 pixels of the page again, the same ones for both volumes. It holds for these four pages, not for other scrolls or other models. The model is older than the new reconstructions, and we did not train it again.
Moving the mesh is what matters: left where it was, it loses 0.23 [0.19, 0.27]. For ink the matrix alone does as well here as the full function; the difference between them is a fraction of a voxel.

## Reading the new format

The new volumes exist only as `...vcd3d.zarr`: zarr v3, chunks of 64 voxels packed in shards of 1024 and coded with [vc-delta3d](https://pypi.org/project/vc-delta3d/). `ink/`, `sheets/`, `sheets/snap/` and `restack/` now read them with the same commands as before, asking only for the chunks they need. Without the package they say what to install.
The first volumes are in the bucket in both formats, so the reader can be checked: `python volumes/same.py` reads random boxes from both through every tool. We ran it on three of the ten scrolls (PHerc0211, 0358, 1447): no voxel differs.

## How it was measured, and how to do it again

```bash
python volumes/measure.py PHerc1447 fit  --heights 240 --points 4            # 2 to 5 minutes and 2.4 GB of download, 4 cores
python volumes/measure.py PHerc1447 test --heights 130 --points 4 --seed 1
python volumes/fit.py PHerc1447 fit test
python volumes/bench/picture.py volumes/img/1447.jpg
python volumes/bench/reading.py                                              # the ink table
python -m pytest volumes/tests                                               # pip install pytest
```

Cubes of 64 voxels from the first volume, at many heights and in all directions around the axis, are looked for in the new one by correlation and placed to a fraction of a voxel. A place counts when the correlation is 0.9 or more and the match is not at the border of the search, both for the fit and for the error. Cubes that lay partly outside the masked papyrus were not measured.
The form of the function was chosen by looking at the first set of places only on some scrolls and then used for all ten; the second set is only measured.
For PHerc0125 the team has published its own transform for an earlier reconstruction of 2 December. We measured that pair of volumes too: next to their landmarks our shifts differ from theirs by less than 0.1 voxel on each axis (median, 20 places; that comparison is not among the scripts here).

## Licence

Code: MIT. Transforms and pictures are made from the Vesuvius Challenge open data and keep its licence, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).
