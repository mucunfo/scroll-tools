# The tests of `ink`, in full

What the [README](../README.md) sums up. The commands are in [README.md](README.md) of this folder.

## Agreement with the published labels, page by page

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
- **On parts set aside before any code was written** (15 pages, opened once, defaults) the mean AUC is 0.87 on PHerc1667, 0.97 on PHercParis4 and 0.88 on PHerc0139. The model was trained on all three, so this too says that the tool works, not that it reads a new scroll. Details: [HELDOUT.md](../../docs/HELDOUT.md).

## Which side is written?

A `tifxyz` grid has a front and a back, and the file does not say which one carries the writing. An earlier version of this tool read both and kept the one that looked more like writing. That was wrong for 8 of 36 traced sheets, and nothing in the output said so. Now the side comes from geometry and density, for whole groups of sheets at once:

1. Sheets that touch or follow each other are turned the same way first. Then a group has one question to answer, not one per sheet.
2. The papyrus lies *behind* the written surface and the gap between two windings in front of it.
3. A scroll is rolled with the writing inside. Going once around any winding, crushed or not, the papyrus turns by 360 degrees towards its inside.
4. `--umbilicus` gives the scroll axis, when it is known: the written side looks towards it.

If the cues are weak or contradict each other, the side is **not decided**: both sides are read and saved (`NAME.png`, `NAME_other_side.png`), and the picture, the report and the ranking say so. `NAME.png` is then the side the density leans to.

**Reading a sheet again.** A sheet read alone has fewer cues than in its batch. `--face-from OUT` (the output folder of the batch, of one sheet, or a `report.json`) keeps the side that was decided there. The `NAME.tifxyz` that this tool writes remembers its side by itself.

| Test | Right | Wrong | Not decided |
|---|---|---|---|
| 361 sheets traced by [`../sheets`](../../sheets) in 13 blocks, no umbilicus, each block decided together | 110 | **0** | 82 |
| sheets traced in the parts set aside, 93 comparisons with a published mesh | 92 | 1 | 0 |
| pieces of 9 mm of the published windings of PHerc0139, turned over at random, umbilicus only | 116 | **0** | 18 |
| all windings in 90 random blocks of PHerc0139 (10 to 29 mm), turned over at random, geometry only: blocks | 38 | **0** | 52 |
| 46 single published meshes of 11 scrolls, one window of 7.5 mm each, no umbilicus | 2 | 0 | 44 |

*Right means: the same side as the front of the published mesh (for PHercParis4, the side towards the published axis). In the first row 169 more sheets have no published mesh to compare with, and the 82 undecided ones are all in six blocks (PHercParis4, PHerc0500P2, PHerc0343P, PHerc0009B, PHerc0841, PHerc1447). There both sides are read, at twice the cost.*

A single sheet without `--umbilicus` is a weak case: mostly undecided (2 right, none wrong, 44 not decided of 46 published meshes). With five sheets or more we have seen one wrong side, in the second row.

Until December 2026 the density could decide for a single sheet when the local bend agreed. That was too bold. On 59 sheets decided that way 6 came out on the wrong side, 5 of them in one crushed block of PHerc1447, all with clear density and clear bend. Now a single sheet is decided by an axis or by a bend through half a circle, and
otherwise both sides are read. The better guess also changed: it used to be the front of the grid, right for 78% of 102 undecided sheets traced by [`../sheets`](../../sheets) in eight blocks; the side the density leans to is right for 91% (88% of 137 with four more blocks).

`--umbilicus` takes a published `umbilicus.json` or the `index.json` of [`../sheets`](../../sheets). The published files are written in voxels of the scan they were drawn on, often another one than you read (PHerc0139: 2.4 um against 9.4 um). The file says which, and the tool converts; a file that does not say is refused until you give `--umbilicus-um`.

The rule "the written side looks towards the axis" needs an axis. PHerc0500P2 is a flat fragment: there the published front reads well (AUC 0.90) and the geometry says nothing. For a published mesh, use `--face front`: the front was the written side in every one we could check.

## Does it invent letters?

The same model, on the same pages, where their letters cannot be:

![controls](../img/controls_P4.png)

| | PHerc1447 w058, a | PHerc0841 w00 | PHerc0139 w044 | PHercParis4 155351 |
|---|---|---|---|---|
| **this sheet** | **0.875** (24%) | **0.911** (26%) | **0.886** (36%) | **0.976** (39%) |
| wrong side | 0.411 (56%) | 0.536 (6%) | 0.541 (2%) | 0.473 (5%) |
| 75 um further in | 0.630 (11%) | 0.770 (26%) | 0.837 (30%) | 0.818 (37%) |
| 75 um further out | 0.737 (12%) | 0.684 (23%) | 0.545 (2%) | 0.763 (30%) |
| shuffled papyrus (0.3 mm columns) | 0.466 (15%) | 0.530 (22%) | 0.510 (24%) | 0.520 (46%) |
| half a winding in | 0.768 (16%) | 0.863 (26%) | 0.879 (33%) | 0.912 (40%) |
| half a winding out | 0.806 (21%) | 0.769 (23%) | 0.626 (10%) | 0.910 (37%) |
| next winding in | 0.471 (4%) | 0.656 (23%) | 0.614 (17%) | 0.670 (37%) |
| next winding out | 0.586 (3%) | 0.582 (22%) | 0.479 (1%) | 0.637 (25%) |

*AUC against the label of the right sheet. In brackets: share of the labelled points that the model calls ink.* What this shows:

- The letters are gone on the wrong side and in shuffled papyrus. One winding away mostly: 0.47 to 0.67. In a tight scroll the next sheet is only 100 to 130 um off, so a trace of this one is left between its own strokes.
- Half a winding away they are still there (0.63 to 0.91). That map is no empty control, see below.
- 75 um of depth error blurs the letters but does not remove them, so a legible page is not proof of a perfectly placed surface.
- **The amount of ink proves nothing.** On shuffled papyrus the model still marks 15 to 46% of the labelled points, as blobs, against 24 to 39% on the real pages. Look for strokes and rows.

`--controls` runs the same idea on any page of yours, without a label: wrong side, shuffled papyrus, half a winding above and below, next winding in and out, in one picture and with the correlation to the page in `report.json`. Run it before believing a page. It looks at one window of 13 mm: the one with most pieces of letter
size outside flooded papyrus, or the one you point at with `--window Y0 Y1 X0 X1`, in pixels of `NAME_ink.tif`. Where the written side is not decided, the controls are for the side that looks more like writing (`side` in the report).

**Half a winding away is not empty papyrus.** In a tight scroll it is about 60 um, and the network looks 75 um to each side. On pages of PHerc0139, PHerc0814 and PHerc0841 with letters drawn on neighbouring windings, such a map shows the letters of this winding in 88% of 48 comparisons and those of the next one in 57% of 44 (AUC over 0.65). The wrong side does in 2 of 24, both on one page where the ink shows through the papyrus.

So the report says how much of the real ink each control repeats (likeness: correlation after a small blur). Above 0.25 a control is marked `mixed` and does not count in `above_controls`, which says whether the page looks more like writing than every other control. The cut is the middle of the gap on PHerc0139 and PHerc0814. On PHerc0841, which had no part in it, every map half a winding away lies above (0.40 or more) and every wrong side below (0.07 at most here, 0.22 on the pages of an earlier trial). In a tight scroll the wrong side and shuffled papyrus are therefore often the only two that vote.

**Correction, December 2026.** The distance between windings used to come out about twice too large (within 25% of the true one on 6% of 80 windows). So "half a winding" landed on the next winding, and "next winding" two windings away. Measured again on 80 other pages, 20 in each scroll: within 25% on 65% (PHerc0139), 90% (PHerc0814), 100% (PHerc0841) and 90% (PHerc1451, which had no part in choosing the method). The table and the picture above are measured with the corrected distance.

`--controls` looks for the next winding only around its window. The offsets are the same to the last voxel as from the whole sheet on 19 pages (3 to 11 cm2), for a median of 67% of the processor time: 28% on the largest page, no gain on small ones.

## Traced sheets against published meshes, without labels

Sheets traced without a GPU by [`../sheets`](../../sheets) (commit 0f56477) in the blocks of its benchmark that nobody tuned anything on (`role: measure`), read with this tool, then compared point by point with the ink of the published surface, read the same way. A block is 1024 voxels wide, about 1 cm. Two more blocks, 0139-t1 and P4-t1, were used while this test was being written. The tracer was tuned on them, so they are not in the table.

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

![published mesh above, sheet traced on a processor below](../img/traced.png)

*Best, upper quarter, median, lower quarter and worst of the 69 sheets, by r over the whole sheet.*

## Flooded papyrus, and how far to trust the ranking

On some stretches the model calls nearly everything ink, on published meshes too. We do not know why. The winding below came out as the best sheet of all until we looked at it. Now stretches where more than 60% of a 4 mm square is ink are left out of the score, their share is given in the report and the ranking (`flooded`), and there is a warning above 10%. On the 18 pages with published labels above the share is 0 to 9%; on the 15 set-aside pages it is 0 to 13%, but 31% and 74% on two of PHerc1667.

![a flooded winding](../img/flooded.jpg)

*Another winding of the same scroll. Rows of letters on both sides, and in the middle a stretch that means nothing.*

How far to trust the ranking: not far. On the sheets that can be compared, the score follows the ink of the published mesh only weakly (Spearman 0.26 to 0.51 in the five blocks; -0.30 to 0.38 before flooded stretches were left out). On the four control pages above, shuffled papyrus and the wrong side score 0.2 to 2.0 and the real pages 2.6 to 5.8. **That gap did not hold on the parts set aside.** With 2.6 as the cut, 5 of 74 maps of the wrong side or of shuffled papyrus pass, 31 of 74 maps half a winding away pass, and 9 of 22 traced pages do not. The score is a reading order, not a detector. A harder test, with false alarms per 100 cm2 and a small letter network beside it: [RANKING.md](RANKING.md).

## Cost

Processor seconds on 2 threads of a 2.1 GHz Xeon with AMX, on a busy machine.

For many sheets, run several processes with `--threads 1`: four of them read 15.2 tiles a second on 4 cores (5.2 before December 2026, when all of them sat on the same core), one process with 2 threads 7 to 10.
| Page | Size, step of the mesh | Processor s per cm2 | Peak memory |
|---|---|---|---|
| the example of the README | 4.2 cm2, 20 voxels | 12.7 | 1.8 GB |
| 156 traced sheets | 0.3 to 1.2 cm2, 10 voxels | 12 to 16 | |
| PHerc1447 w058, published mesh | 15.4 cm2, 4 voxels | 15.6 | 2.1 GB |
| two long windings of PHerc0139 | 24.3 and 28.5 cm2, 10 voxels | 15 and 13 | 2.5 GB (`--cache-mb 700`) |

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
