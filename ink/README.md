# ink: from a traced sheet to an ink map, without a GPU

One command takes a `tifxyz` sheet, flat or not, and the OME-Zarr scan it came from. It flattens the sheet, works out which side is written, runs an open ink model on the processor and gives back the flattened layers and the ink map with a 1 cm bar. No GPU, no torch, no download of the scan: only the chunks the sheet touches are read. A second command does the same for a folder of hundreds of sheets, can be killed at any moment, and sorts the result by how much it looks like writing.

![PHerc0306B](img/0306B.jpg)

*PHerc0306B, 8.64 um scan, published mesh, a scroll the model was not trained on. Ink over the papyrus fibres, and ink alone. The winners of the October 2026 First Letters prize give the likely reading of this line as "τὸ δι᾽ αὑτὸ αἱρ̣ε̣τ̣όν̣" (dots: doubtful letters). In our map the start of the line is clear and the end is faint.*

```bash
pip install -r requirements.txt

B=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com
python ink.py read \
  $B/PHerc0841/segments/20260220213127-w00/mesh/20260220213127-on-20250821151531-9.366um.tifxyz \
  $B/PHerc0841/volumes/20250821151531-9.366um-1.2m-113keV-masked.zarr \
  --cells 71:172 76:197 --face front -o out/w00
```

That is a page of 4.2 cm2 with published labels: 54 processor seconds on 2 threads, 1.9 GB read from the network, 1.8 GB of memory, nothing kept but the results. The first run also downloads the model (Argus V3, MIT, 273 MB) to `~/.cache/scroll-ink`.

| Output | What it is |
|---|---|
| `NAME.png` | ink map with the scale bar |
| `NAME_fibres.jpg` | the same ink over the papyrus fibres |
| `NAME_ink.tif` | 8 bit ink probability at scan resolution; 0 = outside the sheet |
| `layers.zarr` | 33 flattened layers, OME-Zarr, surface at layer 16, in the order of the published surface volumes (`vc_render_tifxyz` needs `--flip-normals` to give the same order) |
| `NAME.tifxyz` | the sheet as it was read: flattened if it needed it, front = written side. Opens in VC3D |
| `report.json` | area of the sheet and share that was not read, side and why, cost, writing score, everything needed to repeat the run |

Scans of 7.9 to 9.6 um per voxel work directly. For a 2.4 um scan use `--level 2`. If the sheet coordinates are not in voxels of level 0, say which level with `--mesh-level`. `--rows` adds a picture with the baselines and the height of the rows in millimetres:

![rows](img/rows_P4.png)

*PHercParis4, 20231106155351, `--rows`.*

## The new reconstructions of December 2026

`VOLUME` can also be one of the compressed `...vcd3d.zarr` volumes, the only format in which the new reconstructions of ten Grand Prize scrolls exist; they need one more package, `pip install "vc-delta3d>=0.3.2"`. The published meshes do not fit those volumes as they are: along the scroll they are off by up to 73 voxels. [`volumes/`](../volumes) moves them, both ways:

```bash
python ../volumes/move.py PHerc1447 old-to-new SHEET.tifxyz MOVED.tifxyz      # then: python ink.py read MOVED.tifxyz NEW_VOLUME.vcd3d.zarr ...
```

Error in voxels (8.64 or 9.362 um): the median at places that took no part in the fit, and the worst of all the places measured, which is not a bound:

| PHerc | 0125 | 0191 | 0211 | 0257 | 0268 | 0358 | 0813 | 1203 | 1218 | 1447 |
|---|---|---|---|---|---|---|---|---|---|---|
| median | 0.14 | 0.23 | 0.16 | 0.11 | 0.35 | 0.27 | 0.11 | 0.15 | 0.27 | 0.25 |
| worst seen | 1.49 | 2.56 | 3.60 | 1.09 | 1.46 | 1.73 | 0.56 | 0.76 | 1.65 | 1.07 |

The worst places, the limits and the z where the highest third of each scroll begins in the new volume are in [its README](../volumes/README.md).

## Does it read what is written?

Agreement with the published ink labels, on supervised points only. Settings and model were chosen on three *other* pages (one each of PHercParis4, PHerc0841 and PHerc0139), then frozen.

| Page | Model trained on this scroll? | Labelled cm2 | Ink share of the label | AUC | Average precision |
|---|---|---|---|---|---|
| PHerc1447 w058, a * | **no** | 0.8 | 0.22 | 0.875 | 0.711 |
| PHerc1447 w058, b * | **no** | 0.8 | 0.33 | 0.777 | 0.710 |
| PHerc1447 w060, a * | **no** | 1.0 | 0.27 | 0.767 | 0.615 |
| PHerc1447 w060, b * | **no** | 1.2 | 0.28 | 0.837 | 0.734 |
| PHerc0841 w00 | **no** | 1.4 | 0.22 | 0.911 | 0.782 |
| PHerc0841 20260221022814 | **no** | 1.1 | 0.23 | 0.846 | 0.693 |
| PHerc0009B 20250919125754 * | yes | 2.0 | 0.22 | 0.938 | 0.848 |
| PHerc0500P2 20250825181859 * | yes | 1.4 | 0.21 | 0.902 | 0.750 |
| PHerc0139 w035 | yes | 0.8 | 0.32 | 0.943 | 0.879 |
| PHerc0139 w039 * | yes | 0.2 | 0.36 | 0.829 | 0.751 |
| PHerc0139 w041 * | yes | 0.3 | 0.39 | 0.954 | 0.933 |
| PHerc0139 w044 | yes | 0.8 | 0.36 | 0.886 | 0.822 |
| PHercParis4 20231210121321 * | yes | 0.6 | 0.30 | 0.927 | 0.861 |
| PHercParis4 20231106155351 | yes | 1.4 | 0.32 | 0.976 | 0.952 |
| PHercParis4 20231012184424 * | yes | 2.4 | 0.18 | 0.968 | 0.932 |

Mean AUC 0.836 on the 6 pages of scrolls the model has not seen, 0.925 on the 9 others. * drawn at random after the settings were frozen, by a second AI agent that reviewed the tool; the other pages are the windows with most labelled area. No page that was read is left out.

How to read this table:

- **The rows marked "no" are the test.** The rows marked "yes" only show that the tool runs the model correctly: the model was trained on those scrolls, perhaps on those labels.
- **PHerc0841 w00 is not independent of the tuning.** One tuning page, segment 20260220214732, lies on the same winding of the same scroll. The two surfaces are about 8 voxels apart, and 8 to 13% of the labelled points are the same papyrus. w00 was also looked at once with Reader V3 before the settings were frozen. Take the rows of PHerc1447 as the clean test.
- **The labels are small.** A page has 0.2 to 2.4 cm2 of labelled papyrus, chosen by the people who drew the labels, mostly where they saw ink. The numbers say little about the rest of the page.
- A random map has AUC 0.5 and average precision equal to the ink share.
- **On parts set aside before any code was written** (15 pages, opened once, defaults) the mean AUC is 0.87 on PHerc1667, 0.97 on PHercParis4 and 0.88 on PHerc0139. The model was trained on all three, so this too says that the tool works, not that it reads a new scroll. Details: [HELDOUT.md](../docs/HELDOUT.md).

![PHerc0841 w00](img/0841.jpg)

*The page of the example, PHerc0841 w00. The model was not trained on this scroll.*

![PHerc1447 w058](img/1447.jpg)

*PHerc1447, w058. The model was not trained on this scroll. Mesh and label: YoussefMoNader, CC BY-NC 4.0.*

![PHercParis4](img/P4.jpg)

*PHercParis4, segment 20231106155351, 2.4 um scan read at level 2 (9.6 um). The model was trained on this scroll.*

Three published scrolls without labels, none of them in the training set, whole published mesh each, read with the same settings:

| Scroll | cm2 | What comes out |
|---|---|---|
| PHerc0306B | 22.7 | one line (picture at the top); the rest is faint |
| PHerc0343 | 7.4 | one clear line, upside down in the published mesh; turned with `--turn` it matches the published reading "πᾶν τὸ γινόμε[νον" |
| PHerc0211 | 7.7 | three rows of letters |

![PHerc0343](img/0343.jpg)
![PHerc0211](img/0211.png)

We compared shapes with the published readings. We are not papyrologists and do not propose new ones.

## Which side is written?

A `tifxyz` grid has a front and a back, and the file does not say which one carries the writing. An earlier version of this tool read both and kept the one that looked more like writing. That was wrong for 8 of 36 traced sheets, and nothing in the output said so. Now the side comes from geometry and density, for whole groups of sheets at once:

1. Sheets that touch or follow each other are turned the same way first. Then a group has one question to answer, not one per sheet.
2. The papyrus lies *behind* the written surface and the gap between two windings in front of it.
3. A scroll is rolled with the writing inside. Going once around any winding, crushed or not, the papyrus turns by 360 degrees towards its inside.
4. `--umbilicus` gives the scroll axis, when it is known: the written side looks towards it.

If the cues are weak or contradict each other, the side is **not decided**: both sides are read and saved (`NAME.png`, `NAME_other_side.png`), and the picture, the report and the ranking say so.

| Test | Right | Wrong | Not decided |
|---|---|---|---|
| 181 sheets traced by [`../sheets`](../sheets) in nine blocks, no umbilicus | 106 | **0** | 19 |
| sheets traced in the parts set aside, 93 comparisons with a published mesh | 92 | 1 | 0 |
| pieces of 9 mm of the published windings of PHerc0139, turned over at random, umbilicus only | 116 | **0** | 18 |
| all windings in 90 random blocks of PHerc0139 (10 to 29 mm), turned over at random, geometry only: blocks | 38 | **0** | 52 |
| 46 single published meshes of 11 scrolls, one window of 7.5 mm each, no umbilicus | 7 | 1 | 38 |

*Right means: the same side as the front of the published mesh (for PHercParis4, the side towards the published axis). In the first row 56 more sheets have no published mesh to compare with, and the 19 undecided ones are all in three fragments without an axis (PHerc0500P2, PHerc0343P, PHercMANBp). There both sides are read, at twice the cost.*

A single sheet without `--umbilicus` is a weak case: mostly undecided, and one wrong answer in eight (a flat piece of PHerc0500P2). The rule for single sheets was also made stricter after a first run of the last row (7 right, 2 wrong, 37 not decided), so that row is not a clean test. With five sheets or more we have seen one wrong side, in the second row.

`--umbilicus` takes a published `umbilicus.json` or the `index.json` of [`../sheets`](../sheets). The published files are written in voxels of the scan they were drawn on, often another one than you read (PHerc0139: 2.4 um against 9.4 um). The file says which, and the tool converts; a file that does not say is refused until you give `--umbilicus-um`.

The rule "the written side looks towards the axis" needs an axis. PHerc0500P2 is a flat fragment: there the published front reads well (AUC 0.90) and the geometry says nothing. For a published mesh, use `--face front`: the front was the written side in every one we could check.

## Does it invent letters?

The same model, on the same pages, where their letters cannot be:

![controls](img/controls_P4.png)

| | PHerc1447 w058, a | PHerc0841 w00 | PHerc0139 w044 | PHercParis4 155351 |
|---|---|---|---|---|
| **this sheet** | **0.875** (24%) | **0.911** (26%) | **0.886** (36%) | **0.976** (39%) |
| wrong side | 0.411 (56%) | 0.536 (6%) | 0.541 (2%) | 0.473 (5%) |
| 75 um further in | 0.630 (11%) | 0.770 (26%) | 0.837 (30%) | 0.818 (37%) |
| 75 um further out | 0.737 (12%) | 0.684 (23%) | 0.545 (2%) | 0.763 (30%) |
| shuffled papyrus (0.3 mm columns) | 0.466 (15%) | 0.530 (22%) | 0.510 (24%) | 0.520 (46%) |
| next winding in | 0.514 (4%) | 0.547 (17%) | 0.482 (9%) | 0.544 (25%) |
| next winding out | 0.466 (4%) | 0.447 (18%) | 0.461 (3%) | 0.556 (24%) |

*AUC against the label of the right sheet. In brackets: share of the labelled points that the model calls ink.* What this shows:

- The letters of the page are gone on the wrong side, in shuffled papyrus and one winding away. The neighbouring windings show their own.
- 75 um of depth error blurs the letters but does not remove them, so a legible page is not proof of a perfectly placed surface.
- **The amount of ink proves nothing.** On shuffled papyrus the model still marks 15 to 46% of the labelled points, as blobs, against 24 to 39% on the real pages. Look for strokes and rows.

`--controls` runs the same idea on any page of yours, without a label: wrong side, shuffled papyrus, half a winding above and below, next winding in and out, in one picture and with the correlation to the page in `report.json`. Look at the wrong side and the shuffled papyrus before believing a page. Two warnings:

- "Half a winding" often shows the neighbouring sheet and its letters, not empty papyrus.
- The controls cover the window with most ink, and that can be a flooded stretch. If the first map of the picture is not the writing you want to test, they test nothing.

## Is a sheet traced on a processor good enough to read?

Mostly. In the parts set aside, at the same labelled points, sheets from [`../sheets`](../sheets) give AUC 0.92 and the published meshes 0.96 (22 comparisons, 17 within 0.05, the worst 0.16 lower). 21% of the labelled papyrus got no sheet.

![The same letters on a traced sheet, on the published mesh and in the label](../docs/heldout_letters_PHercParis4.jpg)

*PHercParis4, set-aside part. Three places where the letters are clear, chosen by us. The model was trained on this scroll.*

An earlier test, without labels: sheets traced without a GPU by [`../sheets`](../sheets) (commit 0f56477) in the blocks of its benchmark that nobody tuned anything on (`role: measure`), read with this tool, then compared point by point with the ink of the published surface, read the same way. A block is 1024 voxels wide, about 1 cm. Two more blocks, 0139-t1 and P4-t1, were used while this test was being written. The tracer was tuned on them, so they are not in the table.

| Block | Sheets of 0.3 cm2 or more | Lie on a published mesh | On the same sheet | On another winding | 6 to 20 voxels off | Ink, r where they touch: median, worst | Ink, r whole sheet: median, worst |
|---|---|---|---|---|---|---|---|
| PHerc0139, 0139-1 | 56, 35.6 cm2 | 36, 15.7 cm2 | 71% | 9% | 19% | 0.87, 0.66 | 0.81, 0.31 |
| PHerc0139, 0139-2 | 18, 10.1 cm2 | 11, 5.3 cm2 | 82% | 10% | 7% | 0.91, 0.43 | 0.91, 0.31 |
| PHercParis4, P4-1 | 36, 15.6 cm2 | 16, 5.0 cm2 | 60% | 7% | 33% | 0.91, 0.67 | 0.86, 0.65 |
| PHercParis4, P4-2 | 13, 5.7 cm2 | 10, 3.6 cm2 | 64% | 4% | 32% | 0.93, 0.76 | 0.90, 0.38 |
| PHerc0814, 0814-1 | 30, 13.5 cm2 | 12, 4.8 cm2 | 82% | 0% | 18% | 0.89, 0.60 | 0.87, 0.38 |
| PHerc1447, 1447-1 | 3, 1.1 cm2 | none | | | | | |
| **all** | 156, 81.6 cm2 | 85, 34.4 cm2 | 72% | 7% | 20% | **0.90**, 0.43 | **0.85**, 0.31 |

r is the correlation of the two ink maps after a blur of 60 um, over the 69 sheets where the published surface has 3% ink or more. "Touch": only where the two surfaces are within 6 voxels. "Whole sheet": wherever the published surface is within 25 voxels, which is what a reader sees. All 69 beat the same map slid at random. The ceiling is about 0.97: one published mesh read twice with different tiles.

**So half of the traced sheets show the page nearly as the published mesh does, and one in ten does not** (7 of 69 have r under 0.5 over the whole sheet). Parts of these sheets lie on the next winding or between two windings, and nothing in their ink map or score says so. Checking the surface is a separate job. More than half of the traced area has no published mesh near it, so nothing can be said about it. The model was trained on the three scrolls that could be compared.

In 30 of the 69 sheets the model floods more than a tenth of the sheet: it calls nearly everything ink. It does so on the published mesh too. Without those sheets the two medians are 0.88 and 0.83.

![published mesh above, sheet traced on a processor below](img/traced.png)

*Best, upper quarter, median, lower quarter and worst of the 69 sheets, by r over the whole sheet.*

## Many sheets, one night

```bash
python ink.py batch folder_of_tifxyz SCAN.zarr -o out --hours 9
```

- Every sheet gets its folder as soon as it is done. Kill it at any moment and run the same command again: it goes on where it stopped. `--hours` stops by itself. A sheet that fails leaves `error.txt` and does not stop the others.
- A finished sheet is read again when anything that could change the result has changed: any option, the axis, the model, or the sheet itself.
- A sheet in several pieces is read whole: every piece over `--min-piece-cm2` (0.05) is flattened and put near its place on one page. `area_not_read` in the report and the ranking is what was left out, with a warning above 2%.
- `ranking.html` and `ranking.csv` sort the sheets by how much they look like writing: strokes of pen width, connected pieces of letter size, and rows that run along the horizontal fibres. The rows are compared with the same map after its vertical strips are slid at random (`row_z`).
- Sheets are visited in space order, so the chunks in memory are used again.

Measured on the blocks above, 2 threads, on a machine shared with many other jobs: 324 sheets and pieces, 137 cm2, no failures, 112 to 197 cm2 per hour in the five large blocks, 0.6% of the area of the traced sheets not read. The run was stopped and started again about every ten minutes.

![one traced winding](img/winding.jpg)

*What comes out at the end of the chain: one winding of PHerc0139, 27 cm long, traced on a processor by [`../sheets`](../sheets) and read in one go. Cut into four strips; the end of a strip goes on in the next. Ink in red over the fibres. The model was trained on this scroll.*

**Flooded papyrus.** On some stretches the model calls nearly everything ink, on published meshes too. We do not know why. The winding below came out as the best sheet of all until we looked at it. Now stretches where more than 60% of a 4 mm square is ink are left out of the score, their share is given in the report and the ranking (`flooded`), and there is a warning above 10%. On the 18 pages with published labels above the share is 0 to 9%; on the 15 set-aside pages it is 0 to 13%, but 31% and 74% on two of PHerc1667.

![a flooded winding](img/flooded.jpg)

*Another winding of the same scroll. Rows of letters on both sides, and in the middle a stretch that means nothing.*

How far to trust the ranking: not far. On the sheets that can be compared, the score follows the ink of the published mesh only weakly (Spearman 0.26 to 0.51 in the five blocks; -0.30 to 0.38 before flooded stretches were left out). On the four control pages above, shuffled papyrus and the wrong side score 0.2 to 2.0 and the real pages 2.6 to 5.8. **That gap did not hold on the parts set aside.** With 2.6 as the cut, 5 of 74 maps of the wrong side or of shuffled papyrus pass, 31 of 74 maps half a winding away pass, and 9 of 22 traced pages do not. The score is a reading order, not a detector.

## Cost

Processor seconds on 2 threads of a 2.1 GHz Xeon with AMX, on a busy machine.

| Page | Size, step of the mesh | Processor s per cm2 | Peak memory |
|---|---|---|---|
| the example above | 4.2 cm2, 20 voxels | 12.7 | 1.8 GB |
| 156 traced sheets | 0.3 to 1.2 cm2, 10 voxels | 12 to 16 | |
| PHerc1447 w058, published mesh | 15.4 cm2, 4 voxels | 15.6 | 2.1 GB |
| the two long windings above | 24.3 and 28.5 cm2, 10 voxels | 15 and 13 | 2.5 GB (`--cache-mb 700`) |

About 3.5 of these seconds go into the flattened layers, the rest into the network. `--overlap 0.5` instead of the default 0.25 doubles the network part.

The page is read in blocks of 2048 pixels that are kept on disk, so memory grows slowly with its size, and a page that was stopped goes on at the next block. Tested on the page of the example: killed three times with `kill -9` and started again, it came out the same, pixel for pixel, as when it was never stopped. Flattening alone, which used to run out of memory on large or finely sampled meshes: 22 cm2 at step 4 (PHerc1447 w058, 2.3 million points) in 14 s with 0.7 GB, 48 cm2 at step 20 (PHerc0139 w055) in 8 s with 0.3 GB.

**The time depends on the processor.** The network runs in bfloat16 where the processor has AMX or AVX512-BF16, and in float32 elsewhere. The same page and the same tiles of 256 x 256 pixels (two pages, 78 and 47 tiles):

| Network file | Runtime | Processor s per tile | AUC w00 | AUC 1447 w058, a |
|---|---|---|---|---|
| `rectina-m6` | **this tool, bfloat16** (AMX) | 0.21, 0.22 | 0.909 | 0.857 |
| `rectina-m6` | this tool, float32 | 0.66, 0.67 | 0.909 | 0.857 |
| `rectina-m6` | this tool, float32, held to AVX2 as on a laptop | 0.87, 0.88 | 0.909 | 0.857 |
| `rectina-m6-int8.onnx` of vesuvius-lite | ONNX Runtime 1.32, INT8 | 3.44, 3.50 | 0.910 | 0.858 |

So on a processor with AVX2 only, such as most laptops, expect about four times the network cost above. The network is written directly in OpenVINO and reads the original checkpoints with numpy, without torch.

## Which model

All the open models below are the same network with other weights, so they cost the same per tile. AUC, each model with the tile its authors trained it on and 50% overlap:

| Model | Tile, overlap | 3 tuning pages | 4 pages of PHerc1447 | 2 pages of PHerc0841 | Licence |
|---|---|---|---|---|---|
| `argus-v3` (default) | 256, 50% | 0.912 | 0.819 | 0.888 | MIT |
| `rectina-m6` | 384, 50% | 0.910 | 0.824 | 0.885 | MIT |
| `reader-v3` | 384, 50% | 0.912 | 0.811 | 0.885 | MIT |
| `reader-v4` | 384, 50% | 0.896 | 0.780 | 0.847 | MIT |
| `ink-9um` (Vesuvius Challenge baseline) | 128, 50% | 0.842 | 0.677 | 0.734 | MIT |

The first three are equal within 0.003 on the tuning pages; Argus V3 is the default. `--model argus-v3 rectina-m6` averages several, for twice the cost. `--views 8` averages the 8 flips and quarter turns of each tile, for 8 times the cost (+0.004 AUC on three test pages).

## Other tools, and what is new here

- [vesuvius-lite](https://huggingface.co/archie-fox/vesuvius-lite-onnx) also reads ink without a GPU or torch, from a `tifxyz` and the open data bucket, with INT8 exports of eight models, and its card says that it chooses the reading direction by itself. Its code is on GitHub, which we could not reach from the machine used here, so we did not run the program itself. We ran its published network file on our layers (table above): the same AUC to 0.0005, at 4 times the processor time of our float32 held to AVX2 and 16 times that of bfloat16. That is on this one processor; it may do better on others.
- Reader V5 is a different, three-dimensional network, with weights under CC BY-NC. Its code was out of our reach too, so there is no comparison here. If you have a GPU, look at it.
- The models are not ours, and neither is the idea of reading ink on a processor. What this tool adds: it takes sheets as they come out of a tracer (not flat, in pieces, either side up); it decides the written side for groups of sheets and says when it cannot; it runs for a night over hundreds of sheets, can be killed at any moment and sorts the result; it reads control pages where the letters cannot be; and it uses bfloat16 where the processor has it.

## Good to know

- A page may come out upside down: which end of a scroll is up is not in the data. `--turn` turns it.
- `--hold-out Z0:Z1` blanks a range of the scan as it is read, for people who keep test data apart.
- The layers agree with the published surface volume of the same mesh (PHerc0841 w00, four windows of 512 x 512 pixels, 28 layers): mean r 0.98, and 0.03 to 0.29 with the order of the layers reversed.
- Every table can be made again with one command: [`eval/`](eval).
- `pip install pytest`, then `python -m pytest tests`: runs on a synthetic volume in half a minute. Tested with Python 3.13 on Linux.

Code: MIT. The pictures are made from Vesuvius Challenge data, CC BY-NC 4.0. Models belong to their authors: [Argus V3](https://huggingface.co/ruiconte/argus-v3), [Rectina](https://huggingface.co/evilaliv3/rectina), [Reader V3](https://huggingface.co/domenicor046/reader-v3), [Reader V4](https://huggingface.co/domenicor046/reader-v4), [ink_9um](https://huggingface.co/scrollprize/ink_9um); the INT8 file compared above is from [vesuvius-lite](https://huggingface.co/archie-fox/vesuvius-lite-onnx).
