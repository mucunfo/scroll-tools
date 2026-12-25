# Benchmark for sheet patches

Nine blocks of the published m7 surface prediction, 1024³ voxels (about 1 cm) each, from seven scrolls. Every method gets the same crop on the same processor and
returns patches. The published segments say which layer of papyrus a patch is on. Blocks were drawn by lot and the rules frozen in git **before** any method ran on them:
[PROTOCOL.md](PROTOCOL.md). How the rivals were set up and tuned: [RIVALS.md](RIVALS.md).

## Result

Mean over the nine blocks, each with the same weight, and the worst of the nine. Patches of 0.1 cm² or more.

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| **sheets** | 20.0 cm² | 97.4 %, 91.0 % | 35 of 220 | 19 % | 23 % | 68 %, 43 % | 63 s | 1145 cm² | 1.0 GB |
| official track graph, tracks twice as dense | 11.1 cm² | 96.8 %, 90.8 % | 84 of 417 | 25 % | 33 % | 45 %, 15 % | 471 s | 85 cm² | 0.6 GB |
| official track graph | 5.7 cm² | 97.4 %, 90.1 % | 69 of 215 | 19 % | 30 % | 19 %, 5 % | 384 s | 54 cm² | 0.6 GB |
| official GrowPatch | 12.2 cm² | 88.4 %, 59.0 % | 29 of 88 | 6 % | 36 % | 13 %, 2 % | 513 s | 86 cm² | 0.3 GB |

`python table.py sheets tracks_dense tracks growpatch --md`

*Area judged*: the share of the patch area that lies on trusted reference. Purity is known only there: 344 of the 564 sheets were not judged at all. *Off the layer*: the share of the area more than 4 voxels
(about 40 µm) from the layer the patch is on. Published meshes sit on one face of the papyrus and the prediction runs nearer the middle, so none of the methods gets near zero.

**What sheets does better:** it covers more of the reference than every rival on each of the nine blocks (on the [14 blocks set aside before any code](../../docs/HELDOUT.md) it loses one), 68 % against 45 % for the best of them, with less than a seventh of the processor time. A processor hour gives 13 times the area. Its pieces are larger: 8.1 cm² per block
in patches of 0.5 cm² or more, against 1.9 for GrowPatch and 0.8 for the track graph.

**Where it does not win:**

- **Purity is a draw with the track graph.** 97.4 % against 96.8 % on average. Block by block, sheets is purer on four and the dense track graph on five. In both PHercParis4 blocks the track graph is clearly better (96.4 against 91.0 %, 99.3 against 96.7 %). Fewer
  of our patches are mixed (16 % against 20 %), but 16 % is still one in six.
- **Its larger patches are less pure.** Of the patches of 0.5 cm² or more, 21 of 67 are mixed and purity is 94.7 % on average, 79.3 % in the worst block. The rivals make few of that size (14 and 7 judged patches), and those are mixed about half the time.
- **It was tuned too well.** On the four tuning blocks its purity is 99.4 % and it covers 78 %; here it is 97.4 % and 68 %.
- **On PHerc0841 it fails**, one of four extra blocks (below).
- **ATLAS-30K is purer** on the windows it covers (below).
- The rivals need less memory.
- **More time would bring the dense track graph closer.** It had seeds left on all nine blocks when its time was up:

| processor seconds per block | 150 | 250 | 350 | 450 |
|---|---|---|---|---|
| tracks_dense | 15 % | 28 % | 39 % | 44 % |
| tracks | 12 % | 16 % | 18 % | 19 % |
| growpatch | 2 % | 4 % | 9 % | 11 % |

`python curve.py --md tracks_dense tracks growpatch` (reference covered, mean of the nine blocks, after `curve.py BLOCK NAME WORK/out/BLOCK/NAME` for each). sheets needs 37 to 88 seconds per block and covers 68 %. The rivals got at least 4.7 times the
time of sheets on every block. The track graph with the usual tracks ran out of seeds on five blocks, so more time does not help it there.

### Block by block

Purity, mixed patches of judged patches, share of the trusted reference covered, area with repeats counted once (cm²).

| block | sheets: purity, mixed, covered, cm² | track graph, dense: purity, mixed, covered, cm² | track graph: purity, mixed, covered, cm² | GrowPatch: purity, mixed, covered, cm² |
|---|---|---|---|---|
| 0139-1 | 94.1 %, 16/39, 75 %, 40.0 | 93.0 %, 22/58, 37 %, 18.6 | 92.4 %, 51/109, 41 %, 19.7 | 95.6 %, 7/22, 19 %, 9.7 |
| 0139-2 | 98.2 %, 3/21, 75 %, 13.4 | 90.8 %, 31/70, 42 %, 11.2 | 90.1 %, 9/21, 14 %, 4.7 | 88.6 %, 2/4, 6 %, 15.0 |
| P4-1 | 91.0 %, 13/58, 69 %, 30.0 | 96.4 %, 12/65, 54 %, 16.4 | 97.7 %, 5/34, 20 %, 6.2 | 88.4 %, 11/23, 13 %, 13.5 |
| P4-2 | 96.7 %, 2/27, 82 %, 13.9 | 99.3 %, 4/57, 63 %, 8.2 | 99.9 %, 0/4, 5 %, 1.3 | 100.0 %, 0/3, 3 %, 13.7 |
| 0814-1 | 99.8 %, 0/20, 86 %, 23.4 | 99.9 %, 0/30, 55 %, 12.8 | 99.9 %, 0/9, 20 %, 3.7 | 100.0 %, 0/5, 12 %, 12.7 |
| 0500P2-1 | 99.4 %, 1/26, 48 %, 13.8 | 94.6 %, 13/63, 38 %, 11.0 | 96.8 %, 4/15, 9 %, 2.9 | 97.5 %, 2/17, 24 %, 10.1 |
| 0343P-1 | 98.6 %, 0/7, 43 %, 7.0 | 97.6 %, 2/12, 31 %, 4.0 | 99.9 %, 0/3, 9 %, 1.3 | 72.4 %, 4/6, 19 %, 12.8 |
| MANBp-1 | 99.5 %, 0/15, 84 %, 5.1 | 100.0 %, 0/59, 75 %, 3.9 | 100.0 %, 0/15, 33 %, 1.7 | 94.4 %, 2/7, 21 %, 13.7 |
| 1447-1 | 99.9 %, 0/7, 49 %, 33.5 | 100.0 %, 0/3, 15 %, 13.7 | 100.0 %, 0/5, 14 %, 10.2 | 59.0 %, 1/1, 2 %, 8.5 |

`python table.py sheets tracks_dense tracks growpatch --md --per-block`

0343P-1, MANBp-1 and 1447-1 are from scrolls without a tuning block. A purity that rests on one to five judged patches (last number after the slash) says little.

### Four more blocks

The main draw left out three scrolls that have published meshes on the m7 prediction, and no measured block holds the axis of its scroll. A review of this program, by a second AI agent, drew one block in each of the three, and one PHercParis4 block with the axis inside
(`draw_extra.py`, seed 20261225, always the first of the draw), after the program was finished. They do not enter the means above. Only the best rival ran on them.

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 31.2 cm² | 97.4 %, 91.2 % | 9 of 82 | 13 % | 25 % | 71 %, 43 % | 92 s | 1222 cm² | 1.0 GB |
| track graph, dense | 18.6 cm² | 98.7 %, 96.4 % | 10 of 133 | 14 % | 22 % | 50 %, 34 % | 726 s | 92 cm² | 0.6 GB |

| block | sheets: purity, mixed, covered, cm² | track graph, dense: purity, mixed, covered, cm² |
|---|---|---|
| 0009B-1 | 99.8 %, 0/21, 62 %, 19.3 | 99.9 %, 0/42, 52 %, 14.4 |
| 0800-1 | 99.1 %, 1/7, 90 %, 31.4 | 96.4 %, 4/22, 60 %, 19.2 |
| 0841-1 | 91.2 %, 6/11, 43 %, 32.6 | 99.5 %, 1/15, 34 %, 20.7 |
| P4-axis | 99.4 %, 2/43, 90 %, 41.5 | 98.9 %, 5/54, 53 %, 20.3 |

`python table.py sheets tracks_dense --role extra --md` (and `--per-block`). The reference is thin here: 2.7 cm² of ours judged in 0009B-1, 3.4 cm² of ours judged in 0800-1, 0.9 cm² of ours judged in 0841-1, 9.5 cm² of ours judged in P4-axis. **On PHerc0841 sheets is clearly worse than the track graph.** Purity 91.2 % with 6 of 11 judged sheets mixed, against 99.5 % and 1 of 15 for the track graph (only 0.9 cm² of ours could be judged). In the other three blocks it covers more (62 against 52 %, 90 against 60 %, 90 against 53 %) at about the same purity or better.
In P4-axis the core is inside the block, but the program takes it to be outside: its sheets are good there, its `handedness` is empty.

### With the published axis

The blocks are cut away from the core, so the program has to do without it. Given the published axis instead (`run_sheets.py --axis --name sheets_axis`):

| block | found by itself: purity, covered, cm² | with the published axis: purity, covered, cm² |
|---|---|---|
| 0139-1 | 94.1 %, 75 %, 40.0 | 94.3 %, 74 %, 36.5 |
| 0139-2 | 98.2 %, 75 %, 13.4 | 98.2 %, 75 %, 13.3 |
| P4-1 | 91.0 %, 69 %, 30.0 | 91.0 %, 68 %, 28.7 |
| P4-2 | 96.7 %, 82 %, 13.9 | 96.6 %, 79 %, 13.3 |
| P4-axis | 99.4 %, 90 %, 41.5 | 99.4 %, 91 %, 42.6 |

So the missing axis costs next to nothing now. Before the [correction](#correction-of-24-december-2026) sheets without an axis covered 56 % of 0139-1.

### The same numbers for smaller and larger patches

0.02 cm² or more (sheets writes nothing below 0.1 cm² with its defaults):

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 20.0 cm² | 97.4 %, 91.0 % | 35 of 220 | 19 % | 23 % | 68 %, 43 % | 63 s | 1145 cm² | 1.0 GB |
| track graph, dense | 13.2 cm² | 97.0 %, 91.4 % | 94 of 533 | 22 % | 35 % | 52 %, 15 % | 471 s | 101 cm² | 0.6 GB |
| track graph | 12.4 cm² | 97.4 %, 90.7 % | 107 of 634 | 17 % | 31 % | 44 %, 28 % | 384 s | 117 cm² | 0.6 GB |
| GrowPatch | 12.9 cm² | 91.3 %, 73.5 % | 33 of 114 | 7 % | 36 % | 15 %, 4 % | 513 s | 91 cm² | 0.3 GB |

0.5 cm² or more:

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 8.1 cm² | 94.7 %, 79.3 % | 21 of 67 | 23 % | 15 % | 25 %, 0 % | 63 s | 463 cm² | 1.0 GB |
| track graph, dense | 0.8 cm² | 81.8 %, 72.8 % | 7 of 14 | 18 % | 29 % | 1 %, 0 % | 471 s | 6 cm² | 0.6 GB |
| track graph | 0.0 cm² | -, - | 0 of 0 | - | - | 0 %, 0 % | 384 s | 0 cm² | 0.6 GB |
| GrowPatch | 1.9 cm² | 91.6 %, 83.3 % | 4 of 7 | 2 % | 32 % | 0 %, 0 % | 513 s | 13 cm² | 0.3 GB |

0.1 cm² or more, judged against the whole reference, also where it contradicts itself:

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 20.0 cm² | 95.3 %, 88.6 % | 52 of 228 | 24 % | - | 65 %, 40 % | 63 s | 1145 cm² | 1.0 GB |
| track graph, dense | 11.1 cm² | 94.5 %, 79.4 % | 128 of 436 | 30 % | - | 44 %, 18 % | 471 s | 85 cm² | 0.6 GB |
| track graph | 5.7 cm² | 94.7 %, 79.6 % | 96 of 232 | 24 % | - | 18 %, 5 % | 384 s | 54 cm² | 0.6 GB |
| GrowPatch | 12.2 cm² | 86.5 %, 59.0 % | 34 of 93 | 8 % | - | 12 %, 2 % | 513 s | 86 cm² | 0.3 GB |

`python table.py sheets tracks_dense tracks growpatch --area 0.02 --md`, `--area 0.5 --md`, `--ref all --md`

### Strips and whole scans

A block of 1 cm cannot show what happens when a sheet grows over many turns. `strip.py` judges boxes of any size, also with the axis inside: every point of a published mesh has a turning angle around the published axis that runs on from
wrap to wrap, every sheet has its own, and while a sheet stays on one winding the difference does not change. All sheets of 0.1 cm² or more:

| scan, slices | area | judged on trusted reference | purity, mixed | judged on all of it | purity, mixed | 4 cm² or more: purity, mixed | off the layer | reference covered: trusted, all |
|---|---|---|---|---|---|---|---|---|
| PHerc0139, 3456 to 4608 (**tuned here**) | 493 cm² | 135.9 cm² | 96.0 %, 43 of 110 | 196.1 cm² | 88.2 %, 77 of 120 | 96.7 %, 6 of 22 | 9 % | 82 %, 67 % |
| the same without wraps 40 to 45 | 493 cm² | 132.6 cm² | 97.1 %, 38 of 107 | 170.0 cm² | 93.4 %, 62 of 110 | 98.0 %, 4 of 21 | 11 % | 82 %, 71 % |
| PHerc0139, 1728 to 2880 | 293 cm² | 56.2 cm² | 91.5 %, 83 of 132 | 72.4 cm² | 86.6 %, 113 of 143 | 99.1 %, 1 of 2 | 16 % | 56 %, 47 % |
| PHerc0139, 7488 to 8640 | 477 cm² | 55.7 cm² | 90.7 %, 57 of 115 | 82.6 cm² | 83.0 %, 93 of 131 | 89.7 %, 4 of 8 | 16 % | 58 %, 46 % |
| PHerc0343P, the whole scan | 94 cm² | 15.3 cm² | 97.7 %, 6 of 37 | 17.0 cm² | 96.4 %, 7 of 38 | - | 14 % | 59 %, 55 % |

The three PHerc0139 slabs have 34 to 37 published windings. The first one is the tuning slab. The second was chosen by the reviewing agent. The third was drawn by lot (`numpy.random.default_rng(20261226)`) from the slabs of 1152 slices with 40 cm² or more of published windings that touch
neither the held-out slices nor the other two slabs; only two such slabs were left. Both were run once, with the finished program. **The unseen slabs are clearly worse than the tuning slab.**

- The reference is part of the problem: 17 % of its points in the tuning slab, 8 % in the second and 17 % in the third contradict each other or their neighbours. *Trusted* leaves those out, and everything within 16 voxels of them or with another winding within 8. So the trusted column is the kinder one, and it says nothing about pressed places.
- Wraps 40 to 45 of PHerc0139 fail this test most. Without them the tuning slab gains 1 point on the trusted reference and 5 on all of it.
- PHerc0343P is a fragment, and the program finds no core in it. Its eight published meshes are eight layers, and the layer takes the place of the winding.
- We looked at some of the worst places by eye. Some errors are ours and some are in the meshes, as below. We did not count how many are which.

![Where the meshes err](img/strip_mesh.jpg)
![Where the sheets err](img/strip_sheet.jpg)

*Two places where the published meshes contradict the tomography and two where our sheet does. Left: the tomography alone. Middle: published meshes with their wrap numbers. Right: the sheet in red, the others in blue.*

```bash
URL=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com
python ../sheets.py $URL/PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr out/0139b --z 7488:8640
python strip.py PHerc0139 out/0139b/sheets --z 7488:8640 --name 0139b                      # about 5 min, 2.5 GB of memory
python places.py PHerc0139 out/0139b/sheets places.jpg s00000 --strip $SHEETS_BENCH_WORK/results/strips/0139b.json

python strip.py PHerc0139 out/0139/sheets --z 3456:4608 --drop 40-45                       # the second row
python strip.py PHerc0343P out/0343P/sheets                                                # the last row
```

The other `sheets.py` commands are in [SLABS.md](SLABS.md#the-runs).

### ATLAS-30K

ATLAS-30K is a published set of patches, made by its author with a GPU, that covers chosen windows of each scroll. The nine blocks mostly fall between those windows, so one more block per scroll was
drawn where it has 5 cm² or more. These four blocks do not enter the means above.

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 31.7 cm² | 93.5 %, 80.8 % | 15 of 63 | 14 % | 21 % | 83 %, 64 % | 66 s | 1728 cm² | 0.9 GB |
| ATLAS-30K | 4.6 cm² | 99.1 %, 98.1 % | 3 of 38 | 21 % | 16 % | 23 %, 13 % | not known | - | - |

| block | sheets: purity, mixed, covered, cm² | ATLAS-30K: purity, mixed, covered, cm² |
|---|---|---|
| A0139 | 96.6 %, 6/25, 89 %, 42.0 | 98.5 %, 1/15, 15 %, 6.1 |
| AP4 | 96.7 %, 3/23, 89 %, 25.4 | 100.0 %, 0/14, 46 %, 7.5 |
| A0814 | 80.8 %, 6/12, 64 %, 19.3 | 98.1 %, 2/7, 18 %, 2.0 |
| A1447 | 100.0 %, 0/3, 89 %, 40.1 | 100.0 %, 0/2, 13 %, 2.7 |

`python table.py sheets atlas=ATLAS-30K --role atlas --md` (and `--per-block`). The data set does not aim to fill a block, so its coverage is a fact about the set and not about the method. Its purity is better than ours:
A0814 is a crushed place where half of our judged patches change layer.

### Is the patch on the predicted surface at all?

Needs no reference, so it also sees the patches that the tables above cannot judge. Share of the patch area with a predicted voxel within 3 voxels, and patches with less than 70 %:

| | patch area on the prediction | patches with less than 70 % of it there | area on the prediction, repeats counted once |
|---|---|---|---|
| sheets | 98.7 % | 0 of 564 | 19.8 cm² |
| tracks_dense | 97.1 % | 0 of 808 | 10.7 cm² |
| tracks | 96.5 % | 0 of 522 | 5.5 cm² |
| growpatch | 69.5 % | 181 of 404 | 8.1 cm² |

`python support.py sheets tracks_dense tracks growpatch`

About three tenths of the GrowPatch area does not lie on the prediction: from a random seed it often leaves the sheet and cuts across its neighbours. This measures the automatic
use. Seeds placed by a person, as the tool is meant to be used, were not tried.

### Tuning blocks

| block | sheets: purity, mixed, covered, cm² |
|---|---|
| 0814-t1 | 99.6 %, 1/31, 67 %, 8.5 |
| 0500P2-t1 | 98.6 %, 2/26, 58 %, 14.4 |
| 0139-t1 | 99.7 %, 1/35, 95 %, 44.0 |
| P4-t1 | 99.9 %, 0/34, 92 %, 41.1 |

`python table.py sheets --role tune --md --per-block`. Seen while the program was being made, so they are not a result.

## Correction of 24 December 2026

The reviewing agent found that `reference.py` used a wrong axis for PHerc0139. The published axis belongs to the 2.399 µm scan, and the program only scaled it to the 9.362 µm scan of the prediction. The two scans are turned by about
180 degrees against each other and shifted along z, so the axis was 727 to 1,181 voxels (7 to 11 mm) off. It is now carried over with a wrap that is published in both scans (`between_volumes`, off by 2.5 voxels in the median, held-out
slices left out).

- **What it changed in the tables:** little. The references of 0139-1, 0139-2, 0139-t1 and A0139 were built again and every method was scored again on them. For the rivals no purity moved by more than 0.8 points and no coverage by more than 1.
- **What it changed in the conclusions:** an earlier version of this page said that giving sheets the published axis of 0139-1 did not help (47 % covered instead of 58 %). That was the wrong axis. With the right one it covers 74 %. So the place of the axis was
  the reason why that block stayed half empty. The program was changed: it now notices that the core is not in the box and puts the axis outside. All `sheets` rows are from the changed program: on the nine blocks purity went from 97.6 to 97.4 %, coverage from 66 to 68 % and area from 18.1 to 20.0 cm² per block.
  The change was set on boxes cut from the tuning slab, and never on a measured block. But it was the review of two measured blocks that showed the need for it, so for the sheets rows the nine blocks are no longer strictly unseen.
- **A rule of the protocol is broken by 0139-1.** Section 2 of PROTOCOL.md keeps the axis 150 voxels away from every measured block. Checked with the right axis, the nearest point is 107 voxels away in 0139-1. In 0139-2 it is 781. The block was kept, because it was drawn and
  published before; its axis is outside the block, so the reason for the rule (one layer meeting itself after a full turn) does not arise. The draw itself also used the wrong axis to refuse candidates, so with the right one it might have come out differently.

The slabs and the two whole scans were run a few hours before the last change of the test for the core. We checked that the final program takes the same decision (the core is inside; outside for the fragment PHerc0343P),
and on the tuning slab that it gives the same winding numbers to the byte. The slab 1728 to 2880 was run by the reviewing agent with an earlier version, and its work files were gone, so it was not checked.

The same changes are listed in section 8 of [PROTOCOL.md](PROTOCOL.md). The two columns *area judged* and *off the layer* and the four extra blocks were added on the same day.

## Pictures

The first picture of the main README, the same 5 mm of papyrus on every mesh (`WORK/out/BLOCK` holds the patches of each method):

```bash
python same_place.py same_place.jpg 0139-1 0814-1 --sets "sheets=sheets" "official track graph=tracks_dense" "official GrowPatch=growpatch"
```

It shows one place per block. The numbers are in the tables above.

One slice through the middle of a block: reference, sheets, track graph (dense), GrowPatch. One colour per patch. 1447-1 is from a scroll nobody tuned for. In P4-1 our purity is worst, in 0139-1 second worst.

![1447-1](img/1447-1_cut.jpg)
![P4-1](img/P4-1_cut.jpg)
![0139-1](img/0139-1_cut.jpg)

The three largest patches of each method in 0139-1, flattened, with the tomography on them. Fibres should run without a break:

![largest patches](img/0139-1_surface.jpg)

`python figures.py 0139-1 img/0139-1.jpg "sheets=WORK/out/0139-1/sheets/tifxyz:local" "track graph=WORK/out/0139-1/tracks_dense/tifxyz:local" "GrowPatch=WORK/out/0139-1/growpatch/tifxyz:local"`

## Run it

```bash
pip install numpy scipy numcodecs tifffile urllib3 pillow pyarrow     # pyarrow only for ATLAS-30K
export SHEETS_BENCH_WORK=/data/sheets-bench                           # downloads and results, about 3 GB for everything

python reference.py 0139-1 0139-2 P4-1 P4-2 0814-1 0500P2-1 0343P-1 MANBp-1 1447-1      # references, from the published meshes (about 1 min and 2 GB of memory each)
python run_sheets.py                                                                    # the sheets rows: crop, run, cost, score (about 1 min of processor time per block)
python run_sheets.py --role extra; python run_sheets.py 0139-1 0139-2 P4-1 P4-2 --axis --name sheets_axis
VILLA=... VILLA_PY=... VC_BIN=... rivals/run_all.sh 0139-1 0139-2 ...                     # the rival rows (see the head of the script)
python test_bench.py                                                                    # checks of the ruler on made-up surfaces
```

Your own tool, on one block:

```bash
python crop.py 0139-1                       # the input every method gets: WORK/input/0139-1/pred.zarr
your_tool ... -o out/0139-1                 # one tifxyz folder per patch
python score.py 0139-1 mytool out/0139-1    # --local if the coordinates are block voxels, --cost cost.json for the cost
python table.py sheets mytool --per-block
```

`python cost.py cost.json step -- command...` runs a command and records processor time and peak memory of its process tree.

| File | What it does |
|---|---|
| `blocks.json`, `draw_blocks.py`, `draw_atlas.py`, `draw_extra.py` | the drawn blocks and how they were drawn |
| `reference.py`, `references.json` | layer ids and trusted area from published meshes |
| `run_sheets.py` | runs and scores `../sheets.py` on every block |
| `score.py`, `table.py`, `curve.py`, `support.py` | one block, all blocks, coverage against processor time, share of area on the prediction |
| `strip.py`, `places.py` | a box of any size up to a whole scroll, and pictures of the places where sheet and meshes disagree |
| `figures.py` | one XY slice per method, and the largest patches flattened with their fibres |
| `rivals/` | the official track graph, the official GrowPatch and ATLAS-30K, run on the same blocks |

Only `role: tune` blocks may be used to set parameters.
