# ink: read a sheet on a laptop processor

One command takes a flattened or unflattened `tifxyz` sheet and the OME-Zarr scan it came from, and gives back the flattened layer stack and the ink map, with a 1 cm scale bar. No GPU, no torch, no download of the scan: only the chunks the sheet touches are read.

![PHerc0306B](img/0306B.jpg)

*PHerc0306B, 8.64 um scan, published mesh, a scroll the model was not trained on. Ink over the papyrus fibres, and ink alone. The published reading of this line is "τὸ δι᾽ αὑτὸ αἱρετόν" (First Letters, October 2026).*

```bash
pip install -r requirements.txt

B=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com
python ink.py read \
  $B/PHerc0841/segments/20260220213127-w00/mesh/20260220213127-on-20250821151531-9.366um.tifxyz \
  $B/PHerc0841/volumes/20250821151531-9.366um-1.2m-113keV-masked.zarr \
  --cells 71:172 76:197 --face front -o out/w00
```

That is a page of 4.2 cm2 with published labels: 54 processor seconds on 2 threads, 1.9 GB read from the network, nothing kept but the results. The first run also downloads the model (Argus V3, MIT, 273 MB) to `~/.cache/scroll-ink`.

| Output | What it is |
|---|---|
| `NAME.png` | ink map with the scale bar |
| `NAME_fibres.jpg` | the same ink over the papyrus fibres |
| `NAME_ink.tif` | 8 bit ink probability at scan resolution; 0 = outside the sheet |
| `layers.zarr` | 33 flattened layers, OME-Zarr, surface at layer 16 |
| `NAME.tifxyz` | the sheet that was read (flattened if it needed it), opens in VC3D |
| `report.json` | area, cost, writing score, everything needed to repeat the run |

Scans of 7.9 to 9.6 um per voxel work directly. For a 2.4 um scan use `--level 2`. If the sheet coordinates are not in voxels of level 0, say which level with `--mesh-level`.

## Does it read what is written?

Agreement with the published ink labels, on supervised pixels only. Settings and model were chosen on three *other* segments (one each of PHercParis4, PHerc0841 and PHerc0139), then frozen.

| Segment | Model trained on this scroll? | AUC | Average precision | Ink share of the label |
|---|---|---|---|---|
| PHerc0841 w00 | **no** | 0.910 | 0.782 | 0.222 |
| PHerc0841 20260221022814 | **no** | 0.845 | 0.715 | 0.227 |
| PHerc0139 w044 | yes | 0.889 | 0.823 | 0.361 |
| PHerc0139 w035 | yes | 0.943 | 0.885 | 0.317 |
| PHercParis4 20231106155351 | yes | 0.978 | 0.957 | 0.319 |

![PHerc0841 w00](img/0841.jpg)

*The page of the example, PHerc0841 w00. The model was not trained on this scroll.*

Segment w00 was looked at once with another model (Reader V3) before the settings were frozen. A random map has AUC 0.5 and average precision equal to the ink share. The rows marked "yes" say that the tool runs the model correctly, not that the model generalises.

![PHercParis4 and PHerc0139](img/P4.jpg)

*PHercParis4, segment 20231106155351, 2.4 um scan read at level 2 (9.6 um). The model was trained on this scroll.*

![PHerc0139 w035](img/0139.jpg)

*PHerc0139, w035. The model was trained on this scroll.*

Three published scrolls without labels, none of them in the training set, whole published mesh each, read with the same settings:

| Scroll | cm2 | Processor s per cm2 | What comes out |
|---|---|---|---|
| PHerc0306B | 22.7 | 15.2 | one clear line (picture at the top), matching the published reading; the rest is faint |
| PHerc0343 | 7.4 | 16.9 | one clear line, upside down in the published mesh; turned with `--turn` it matches the published reading "πᾶν τὸ γινόμε[νον" |
| PHerc0211 | 7.7 | 11.6 | three rows of letters |

![PHerc0343](img/0343.jpg)
![PHerc0211](img/0211.png)

We compared shapes with the published readings; we are not papyrologists and do not propose new ones.

## Does it invent letters?

The same model, where the letters of the page cannot be. `--controls` makes this panel for any sheet.

![controls](img/controls_P4.png)

| | PHerc0841 w00 | PHerc0139 w044 | PHercParis4 155351 |
|---|---|---|---|
| **this sheet** | **0.910** | **0.889** | **0.978** |
| wrong face | 0.539 | 0.549 | 0.493 |
| 75 um further in | 0.768 | 0.840 | 0.816 |
| 75 um further out | 0.682 | 0.547 | 0.767 |
| shuffled papyrus (0.3 mm columns) | 0.445 | 0.457 | 0.508 |
| next winding in | 0.544 | 0.513 | 0.573 |
| next winding out | 0.448 | 0.455 | 0.530 |

*AUC against the label of the right sheet.* What this shows:

- The letters are gone on the wrong face, in shuffled papyrus and one winding away. The neighbouring windings show other strokes: their own.
- 75 um of depth error blurs the letters but does not remove them, so a legible page is not proof of a perfectly placed surface.
- **The amount of ink proves nothing.** On shuffled papyrus the model still marks 19 to 42% of the pixels, as blobs, against 26 to 39% on the real sheets. It does not follow the pieces either (correlation 0.16 to 0.26 with the page shuffled the same way). Look for strokes and rows, and run `--controls` before believing a page.

## Is a sheet traced on a processor good enough to read?

Test: sheets traced without a GPU by the prototype of [`../sheets`](../sheets) in two blocks, read with this tool, then compared pixel by pixel with the ink of the published surface at the same papyrus point, same model. The null is the same map slid at random; the ceiling is one published mesh (PHerc0841 w00) read twice with different tiles: 0.968.

| Block | PHerc0139, z 3575 to 4617 | PHercParis4, z 14848 to 15872 (level 2) |
|---|---|---|
| Compared with | published windings w023 to w059 | published spiral fit g19 |
| Sheets read (0.3 cm2 or more) | 50, 40.4 cm2 | 54, 24.9 cm2 |
| Lie on a published surface and can be compared | 33, 28.4 cm2 | 53, 20.2 cm2 |
| Correlation of the ink, sheets with 3% ink or more | median **0.89**, worst 0.70 (26 sheets) | median **0.90**, worst 0.45 (45 sheets) |
| Better than 95% of the slid maps | 33 of 33 | 52 of 53 |
| Next to the published surface but not on it | 3 sheets, 2.5 cm2 | 1 sheet, 0.4 cm2 |

So yes: where the sheet lies on the right papyrus, the ink is the same strokes in the same places. The four sheets that are next to a published surface but not on it could not be compared, and nothing in their ink map or score (0.3 to 1.1) warns that the sheet is wrong: checking the surface is a separate job. The model was trained on both scrolls. PHerc0139 was read with Reader V3, PHercParis4 with Argus V3. Most of the other sheets lie outside the published surfaces, so nothing can be said about them.

![published mesh above, sheet traced on a processor below](img/cpu_vs_published.png)

*PHerc0139: the first five comparable sheets of the ranking.*

![spread, PHerc0139](img/cpu_spread.png)
![spread, PHercParis4](img/cpu_spread_P4.png)

*Best, upper quarter, median, lower quarter and worst sheet of each block, among those with 3% ink or more.*

## Many sheets, one night

```bash
python ink.py batch folder_of_tifxyz SCAN.zarr -o out --umbilicus umbilicus.json --hours 9
```

- Every sheet gets its folder as soon as it is done. Kill it at any moment and run the same command again: it goes on where it stopped. `--hours` stops by itself. A sheet that fails leaves `error.txt` and does not stop the others.
- Sheets are visited in space order, so the chunks in memory are used again.
- `--umbilicus` tells which face is the written one. Without it the scroll axis is estimated from the sheets when they surround it (same face as with the published umbilicus on 341 of 341 pieces cut from the published PHerc0139 windings); when they do not, both faces are read, at twice the cost.
- `ranking.html` and `ranking.csv` sort the sheets by how much they look like writing: strokes of pen width, connected pieces of letter size, and above all rows that run along the horizontal fibres. The rows are compared with the same map after its vertical strips are slid at random (`row_z`).

Measured on the two blocks above, 2 threads, on a machine shared with many other jobs: 129 sheets, 52 to 67 cm2 per hour, no failures. One run was killed with SIGKILL after 18 finished sheets and went on with the other 56. At that rate a night of 9 hours reads about 500 cm2 (extrapolated).

How far to trust the ranking: in the PHerc0139 block, where most papyrus shows little ink, the score follows the ink of the published mesh (Spearman 0.70, 33 sheets) and the first ten are all written. In the PHercParis4 block nearly every sheet is written and small (0.46 cm2 on average), and there the score does not order them (Spearman 0.16). In some 1.7 cm2 control windows shuffled papyrus or the wrong face scored as high as the real page. It is a reading order, not a detector.

## Cost, and which model

Processor seconds, 2 threads of a 2.1 GHz Xeon with AMX, on a busy machine:

| Step | Processor s per cm2 |
|---|---|
| flattened layers, 33 deep | 3.3 to 3.8 |
| ink, 25% overlap (the default) | 8.5 |
| ink, 50% overlap | 16 to 18 |

One 256 x 256 tile of the same network (`rectina-m6`) by runtime:

| Runtime | Processor s |
|---|---|
| ONNX Runtime, INT8 file of vesuvius-lite | 3.9 |
| ONNX Runtime, float32 | 1.24 |
| OpenVINO, float32 | 0.72 |
| **OpenVINO, bfloat16 (used here when the processor has it)** | **0.25** |

On this processor the INT8 file is the slowest choice. Processors without AMX or AVX512-BF16 fall back to float32: expect about three times the ink cost above (estimated from the table, not measured on such a machine). The network is written directly in OpenVINO and reads the original checkpoints with numpy; it differs from the PyTorch network by at most 0.008 in probability in bfloat16 and 0.00003 in float32.

All the open models below are the same network with different weights, so they cost the same. AUC:

| Model | tuning segments (3) | test segments (5) | Licence |
|---|---|---|---|
| `argus-v3` (default) | **0.911** | 0.913 | MIT |
| `rectina-m6` | 0.906 | 0.903 | MIT |
| `reader-v3` | 0.905 | **0.917** | MIT |
| `reader-v4` | 0.889 | | MIT |
| `ink-9um` (Vesuvius Challenge baseline) | 0.846 | | MIT |

Argus was picked on the tuning segments; on the test segments Reader V3 is ahead by 0.004, which is a tie. `--model argus-v3 rectina-m6` averages several, for twice the cost and 0.004 more AUC on the tuning segments. All of them were trained on PHerc0139, PHerc0814, PHerc1667 and PHercParis4, and all but `ink-9um` also on PHerc0009B, PHerc0172, PHerc0343P and PHerc0500P2. Reader V5 has another architecture and CC BY-NC weights and is not supported.

## Good to know

- `--hold-out Z0:Z1` blanks a range of the scan as it is read, for people who keep test data apart.
- A page may come out upside down: which end of a scroll is up is not in the data. `--turn` turns it.
- Sheets are never mirrored. The written face is the one towards the scroll axis, as in the 10 published segments we checked (PHerc0139, PHerc0211, PHercParis4).
- The renderer agrees with the published surface volume of PHerc0841 w00 (correlation 0.989 over 28 layers).
- `python -m pytest tests` runs on a synthetic volume in a few seconds. Tested with Python 3.13 on Linux.

Code: MIT. The pictures are made from Vesuvius Challenge data, CC BY-NC 4.0. Models belong to their authors: [Argus V3](https://huggingface.co/ruiconte/argus-v3), [Rectina](https://huggingface.co/evilaliv3/rectina), [Reader V3](https://huggingface.co/domenicor046/reader-v3), [Reader V4](https://huggingface.co/domenicor046/reader-v4), [ink_9um](https://huggingface.co/scrollprize/ink_9um); the INT8 files compared above are from [vesuvius-lite](https://huggingface.co/archie-fox/vesuvius-lite-onnx).
