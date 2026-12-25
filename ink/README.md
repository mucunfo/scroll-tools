# ink: from a traced sheet to an ink map, without a GPU

One command takes a `tifxyz` sheet, flat or not, and the OME-Zarr scan it came from. It flattens the sheet, works out which side is written, runs an open ink model on the processor and gives back the flattened layers and the ink map with a 1 cm bar. No GPU, no torch, no download of the scan: only the chunks the sheet touches are read. A second command does the same for a folder of hundreds of sheets, can be killed at any moment, and sorts the result by how much it looks like writing.
The ink models are not ours. The runner, the choice of side and the batch mode are.

![One traced sheet of three scrolls, read from the side that the tool does not pick, from the side that it picks, and the published label](img/two_sides.jpg)

*What the tool adds. Three sheets cut by [`../sheets`](../sheets), nobody drew them. Left: the side that the tool did not pick. Middle: the side that it picked, from the shape of the papyrus alone. Right: the published label. AUC against the label: 1 is perfect, 0.5 is chance. \* The model was not trained on this scroll.
We tried one place in each of four scrolls. In the fourth, PHerc0841, the tool said that it could not decide and read both sides; the sheet itself is poor there (AUC 0.65 and 0.57).*

![PHerc0306B](img/0306B.jpg)

*PHerc0306B, 8.64 um scan, published mesh, a scroll the model was not trained on. The winners of the October 2026 First Letters prize give the likely reading of this line as "τὸ δι᾽ αὑτὸ αἱρ̣ε̣τ̣όν̣" (dots: doubtful letters). In our map the start of the line is clear and the end is faint.*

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
| `NAME.tifxyz` | the sheet as it was read: flattened if it needed it, front = written side. [Opens in VC3D](#the-ink-in-vc3d) |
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

Four labelled pages of PHerc1447 read in both volumes give a mean AUC of 0.814 in the first and 0.818 in the new one, a difference of +0.004 [-0.009, +0.015]: no gain that we can show. With the mesh left as it was, 0.584. [`volumes/ready/`](../volumes/ready) has published meshes already moved.
The worst places, the limits and the z where the highest third of each scroll begins in the new volume are in [its README](../volumes/README.md).

## The ink in VC3D

```bash
python overlay.py out/w00 -o w00-ink.zarr          # or several folders, or the folder of a whole batch
```

This puts the ink map back into the scan: an OME-Zarr on the grid of the scan, with the ink in the voxels within 3 voxels of the sheet and nothing elsewhere. 3.3 cm² took 21 seconds, 23 MB on disk and 0.3 GB of memory; memory grows with the number of sheets that cross the same slices, not with the height of the roll (the largest batch we tried: 7 sheets, 7.7 cm²). In VC3D, with a project on the same scan ([steps](../README.md#open-the-results-in-vc3d)):

1. *File > Attach Volume...*, the `.zarr` folder.
2. *File > Stores > Import from Folder...*, `NAME.tifxyz`, as in the steps for sheets. Click it in *Volume Package*.
3. *Overlay*, in the bar at the bottom: choose the volume, tick *Intensity as alpha*, colour map *Red*.

![VC3D with an ink map as overlay: on the flat sheet on the left, and on the sheet in two slices on the right](img/vc3d.jpg)

*PHerc0814, segment 20250925222237, in VC3D 54e1f07 of 25 December 2026. The ink lies on the sheet and, on the right, on the same papyrus in the slices. The Vesuvius Challenge has published this segment with a map of the same model, Argus V3, which was trained on this scroll.*

Also tried with a 2.4 µm scan read with `--level 2`. The panel *Ink Detection* of VC3D is something else: it only shows the maps published in the catalog. When several sheets are given and two come closer than the 3 voxels, the larger value is kept, so ink can show on a neighbour; `--thick 1` should help (not tried in VC3D). Where the written side is not decided the map shows the first reading and says so; `--other-side` shows the other. Pages read with `--turn` before 26 December 2026 lie one grid cell off their `.tifxyz`: `overlay.py` refuses them, and `ink.py` reads them again.

## Does it read what is written?

Mean AUC against the published ink labels, on labelled points only. Settings and model were chosen on three other pages, then frozen.

| | pages | mean AUC | worst page |
|---|---|---|---|
| scrolls that the model was **not** trained on: PHerc1447, PHerc0841 | 6 | **0.836** | 0.767 |
| scrolls that it was trained on (this only shows that the tool runs the model correctly) | 9 | 0.925 | 0.829 |

One of the two PHerc0841 pages lies next to a tuning page, so take PHerc1447 (four pages, 0.77 to 0.88) as the clean test. A page has only 0.2 to 2.4 cm2 of labelled papyrus. [Every page](eval/DETAILS.md#agreement-with-the-published-labels-page-by-page).

![PHerc0343](img/0343.jpg)

*PHerc0343, not in the training set, no label. Upside down in the published mesh; turned with `--turn` it matches the published reading "πᾶν τὸ γινόμε[νον".*

![PHerc0841 w00](img/0841.jpg)

*The page of the example, PHerc0841 w00: AUC 0.911, and 0.536 when the same page is read from its other side. The model was not trained on this scroll.*

![PHerc1447 w058](img/1447.jpg)

*PHerc1447, w058, the labelled part: AUC 0.875. The model was not trained on this scroll. Mesh and label: YoussefMoNader, CC BY-NC 4.0.*

We compared shapes with the published readings. We are not papyrologists and do not propose new ones. More pages: [PHercParis4](img/P4.jpg), [PHerc0211](img/0211.png) (three rows of ink, no label, and we cannot name a letter in it).

**On sheets traced without a person.** In [the parts we set aside](../docs/HELDOUT.md), where a sheet from [`../sheets`](../sheets) exists (79% of the labelled papyrus), it gives AUC 0.92 against 0.96 for the published mesh at the same points: 22 comparisons, 17 within 0.05, the worst 0.16 lower. In [an earlier test](eval/DETAILS.md#traced-sheets-against-published-meshes-without-labels) half of the traced sheets showed the page nearly as the published mesh does, and one in ten did not.

![The same letters on a traced sheet, on the published mesh and in the label](../docs/heldout_letters_PHercParis4.jpg)

*PHercParis4. Two places where the letters are clear, chosen by us. The model was trained on this scroll.*

## Which side is written?

A `tifxyz` grid has a front and a back, and the file does not say which one carries the writing. The tool settles it for whole groups of sheets at once, from geometry and density: sheets that touch are turned the same way first; the papyrus lies behind the written surface; a scroll is rolled with the writing inside; and `--umbilicus` gives the axis when it is known. If the cues are weak or contradict each other, the side is **not decided**: both sides are read and saved, and the report says so.

| | right | wrong | not decided |
|---|---|---|---|
| sheets traced by our tool, two tests | 202 | 1 | 82 |
| random blocks of published windings, geometry only | 38 | 0 | 52 |
| single published meshes, no umbilicus | 2 | 0 | 44 |

So give it a group, or the axis. A sheet that you read again on its own keeps the side of its batch with `--face-from OUT`. For a published mesh use `--face front`: the front was the written side in every one we could check. [How it works, and each test](eval/DETAILS.md#which-side-is-written).

## Does it invent letters?

`--controls` reads the same page where its letters cannot be: the wrong side, shuffled papyrus, half a winding away, the next winding. On four pages with labels the letters of the page were gone on the wrong side and in shuffled papyrus. But **the amount of ink proves nothing**: shuffled papyrus still gets blobs. Look for strokes and rows.

- Half a winding away is not empty papyrus: in a tight scroll the network still sees this sheet or the next. The report measures how much each control repeats, marks it `mixed`, and leaves it out of the verdict `above_controls`.
- The controls look at one window of 13 mm: the one with most pieces of letter size outside flooded stretches, or yours with `--window Y0 Y1 X0 X1` (pixels of `NAME_ink.tif`).

[The controls, with their numbers](eval/DETAILS.md#does-it-invent-letters).

## Many sheets, one night

```bash
python ink.py batch folder_of_tifxyz SCAN.zarr -o out --hours 9
```

- Every sheet gets its folder as soon as it is done. Kill it at any moment and run the same command again: it goes on where it stopped. A sheet that fails leaves `error.txt` and does not stop the others. A finished sheet is read again when an option, the axis, the model or the sheet itself has changed.
- A sheet in several pieces is read whole: every piece over `--min-piece-cm2` (0.05) is put near its place on one page. `area_not_read` says what was left out.
- `ranking.html` and `ranking.csv` sort the sheets by how much they look like writing: strokes of pen width, pieces of letter size, rows along the fibres. **The score is a reading order, not a letter detector.** On windows of four scrolls that nobody tuned on, it gives about 15 false alarms per 100 cm2 when half of the known writing is kept, and 38 on badly traced sheets ([test](eval/RANKING.md)). In the parts set aside, 5 of 74 maps of the wrong side or of shuffled papyrus score as high as our weakest written page did, and 9 of 22 traced pages score lower.
- Speed: 112 to 197 cm2 per hour on 2 threads of a server processor shared with other jobs. For more, run several batches side by side with `--threads 1`: four of them read 15 tiles a second on 4 cores, one with 2 threads 7 to 10.

![one traced winding](img/winding.jpg)

*What comes out at the end of the chain: one winding of PHerc0139, 27 cm long, traced on a processor by [`../sheets`](../sheets) and read in one go. Cut into four strips; the end of a strip goes on in the next. Ink in red over the fibres. The model was trained on this scroll.*

## Cost

12 to 16 processor seconds per cm2 on a 2.1 GHz Xeon with AMX, and 1.8 to 2.5 GB of memory. The network runs in bfloat16 where the processor has it. On a processor with AVX2 only, such as most laptops, expect about four times the network cost. On the same tiles the published INT8 file of vesuvius-lite in ONNX Runtime took 16 times the processor time of our bfloat16 and 4 times that of our AVX2 run, for the same AUC. [Tables](eval/DETAILS.md#cost).

The default model is Argus V3. `--model` takes four others, or several to average: [comparison](eval/DETAILS.md#which-model).

## Other tools, and what is new here

- [vesuvius-lite](https://huggingface.co/archie-fox/vesuvius-lite-onnx) also reads ink without a GPU or torch, from a `tifxyz` and the open data bucket, with INT8 exports of eight models, and its card says that it chooses the reading direction by itself. Its code is on GitHub, which we could not reach from the machine used here, so we did not run the program itself. We ran its published network file on our layers ([table](eval/DETAILS.md#cost)): the same AUC to 0.0005, at 4 times the processor time of our float32 held to AVX2 and 16 times that of bfloat16. That is on this one processor; it may do better on others.
- Reader V5 is a different, three-dimensional network, with weights under CC BY-NC. Its code was out of our reach too, so there is no comparison here. If you have a GPU, look at it.
- The models are not ours, and neither is the idea of reading ink on a processor. What this tool adds: it takes sheets as they come out of a tracer (not flat, in pieces, either side up); it decides the written side for groups of sheets and says when it cannot; it runs for a night over hundreds of sheets, can be killed at any moment and sorts the result; it reads control pages where the letters cannot be; and it uses bfloat16 where the processor has it.

## Good to know

- A page may come out upside down: which end of a scroll is up is not in the data. `--turn` turns it, and its `.tifxyz` with it.
- `--hold-out Z0:Z1` blanks a range of the scan as it is read, for people who keep test data apart.
- The layers agree with the published surface volume of the same mesh (PHerc0841 w00, four windows of 512 x 512 pixels, 28 layers): mean r 0.98, and 0.03 to 0.29 with the order of the layers reversed.
- Every table can be made again with one command: [`eval/`](eval).
- `pip install pytest`, then `python -m pytest tests`: runs on a synthetic volume in half a minute. Tested with Python 3.13 on Linux.

Code: MIT. The pictures are made from Vesuvius Challenge data, CC BY-NC 4.0. Models belong to their authors: [Argus V3](https://huggingface.co/ruiconte/argus-v3), [Rectina](https://huggingface.co/evilaliv3/rectina), [Reader V3](https://huggingface.co/domenicor046/reader-v3), [Reader V4](https://huggingface.co/domenicor046/reader-v4), [ink_9um](https://huggingface.co/scrollprize/ink_9um); the INT8 file compared above is from [vesuvius-lite](https://huggingface.co/archie-fox/vesuvius-lite-onnx).
