# Benchmark for sheet patches

Nine blocks of the published m7 surface prediction, 1024³ voxels (about 1 cm) each, from seven scrolls. Every method gets the same crop on the same processor and
returns patches. The published segments say which layer of papyrus a patch is on. Blocks were drawn by lot and the rules frozen in git **before** any method ran on them:
[PROTOCOL.md](PROTOCOL.md). How the rivals were set up and tuned: [RIVALS.md](RIVALS.md).

## Result

Mean over the nine blocks, each with the same weight, and the worst of the nine. Patches of 0.1 cm² or more.

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| **sheets** | 22.7 cm² | 97.2 %, 91.7 % | 41 of 231 | 18 % | 23 % | 72 %, 51 % | 55 s | 1472 cm² | 1.0 GB |
| sheets as of 24 December | 20.0 cm² | 97.4 %, 91.0 % | 35 of 220 | 19 % | 23 % | 68 %, 43 % | 53 s | 1371 cm² | 1.0 GB |
| official track graph, tracks twice as dense | 11.1 cm² | 96.8 %, 90.8 % | 84 of 417 | 25 % | 33 % | 45 %, 15 % | 471 s | 85 cm² | 0.6 GB |
| official track graph | 5.7 cm² | 97.4 %, 90.1 % | 69 of 215 | 19 % | 30 % | 19 %, 5 % | 384 s | 54 cm² | 0.6 GB |
| official GrowPatch | 12.2 cm² | 88.4 %, 59.0 % | 29 of 88 | 6 % | 36 % | 13 %, 2 % | 513 s | 86 cm² | 0.3 GB |

`python table.py sheets tracks_dense tracks growpatch --md`

The program was changed on 25 December 2026 ([what changed](#second-round-25-december-2026)). The first row is the changed program, run once on the nine blocks with its code frozen in a commit. The second row is the program before that, run again on the same day and the same machine:
it gave the same sheets as before, in 53 seconds instead of the 63 of the first time. So the seconds of the rivals, measured on that first day, may be a fifth too high too.

*Area judged*: the share of the patch area that lies on trusted reference. Purity is known only there: 403 of the 634 sheets were not judged at all. *Off the layer*: the share of the area more than 4 voxels
(about 40 µm) from the layer the patch is on. Published meshes sit on one face of the papyrus and the prediction runs nearer the middle, so none of the methods gets near zero.

**What sheets does better:** it covers more of the reference than every rival on each of the nine blocks (on the [14 blocks set aside before any code](../../docs/HELDOUT.md), run with the program of 24 December, it loses one), 72 % against 45 % for the best of them, with about a seventh of the processor time. A processor hour gives more than ten times the area. Its pieces are larger: 9.5 cm² per block
in patches of 0.5 cm² or more, against 1.9 for GrowPatch and 0.8 for the track graph.

**Where it does not win:**

- **Purity is a draw with the track graph.** 97.2 % against 96.8 % on average. Block by block, sheets is purer on three and the dense track graph on six (before the change it was four and five). In both PHercParis4 blocks the track graph is clearly better (96.4 against 91.7 %, 99.3 against 96.7 %). Fewer
  of our patches are mixed (18 % against 20 %), but that is still one in six.
- **The last change bought coverage with a little purity.** The mean went down by 0.2 points and more sheets are mixed (41 of 231, before 35 of 220). In 0343P-1 purity fell from 98.6 to 96.3 %, on eight judged sheets.
- **Its larger patches are less pure.** Of the patches of 0.5 cm² or more, 25 of 72 are mixed and purity is 95.3 % on average, 83.5 % in the worst block. The rivals make few of that size (14 and 7 judged patches), and those are mixed about half the time.
- **It was tuned too well.** On the four tuning blocks its purity is 99.4 % and it covers 82 %; here it is 97.2 % and 72 %.
- **On PHerc0841 it fails**, one of four extra blocks (below).
- **ATLAS-30K is purer** on the windows it covers (below).
- The rivals need less memory.
- **More time would bring the dense track graph closer.** It had seeds left on all nine blocks when its time was up:

| processor seconds per block | 150 | 250 | 350 | 450 |
|---|---|---|---|---|
| tracks_dense | 15 % | 28 % | 39 % | 44 % |
| tracks | 12 % | 16 % | 18 % | 19 % |
| growpatch | 2 % | 4 % | 9 % | 11 % |

`python curve.py --md tracks_dense tracks growpatch` (reference covered, mean of the nine blocks, after `curve.py BLOCK NAME WORK/out/BLOCK/NAME` for each). sheets needs 34 to 77 seconds per block and covers 72 %. The rivals got more than four times the
time of sheets on every block. The track graph with the usual tracks ran out of seeds on five blocks, so more time does not help it there.

### Block by block

Purity, mixed patches of judged patches, share of the trusted reference covered, area with repeats counted once (cm²).

| block | sheets: purity, mixed, covered, cm² | track graph, dense: purity, mixed, covered, cm² | track graph: purity, mixed, covered, cm² | GrowPatch: purity, mixed, covered, cm² |
|---|---|---|---|---|
| 0139-1 | 93.9 %, 18/40, 78 %, 43.8 | 93.0 %, 22/58, 37 %, 18.6 | 92.4 %, 51/109, 41 %, 19.7 | 95.6 %, 7/22, 19 %, 9.7 |
| 0139-2 | 98.1 %, 4/24, 79 %, 14.2 | 90.8 %, 31/70, 42 %, 11.2 | 90.1 %, 9/21, 14 %, 4.7 | 88.6 %, 2/4, 6 %, 15.0 |
| P4-1 | 91.7 %, 14/62, 75 %, 38.5 | 96.4 %, 12/65, 54 %, 16.4 | 97.7 %, 5/34, 20 %, 6.2 | 88.4 %, 11/23, 13 %, 13.5 |
| P4-2 | 96.7 %, 2/26, 83 %, 14.9 | 99.3 %, 4/57, 63 %, 8.2 | 99.9 %, 0/4, 5 %, 1.3 | 100.0 %, 0/3, 3 %, 13.7 |
| 0814-1 | 99.8 %, 0/21, 89 %, 27.0 | 99.9 %, 0/30, 55 %, 12.8 | 99.9 %, 0/9, 20 %, 3.7 | 100.0 %, 0/5, 12 %, 12.7 |
| 0500P2-1 | 99.4 %, 1/28, 51 %, 14.8 | 94.6 %, 13/63, 38 %, 11.0 | 96.8 %, 4/15, 9 %, 2.9 | 97.5 %, 2/17, 24 %, 10.1 |
| 0343P-1 | 96.3 %, 2/8, 53 %, 9.4 | 97.6 %, 2/12, 31 %, 4.0 | 99.9 %, 0/3, 9 %, 1.3 | 72.4 %, 4/6, 19 %, 12.8 |
| MANBp-1 | 99.5 %, 0/15, 91 %, 5.6 | 100.0 %, 0/59, 75 %, 3.9 | 100.0 %, 0/15, 33 %, 1.7 | 94.4 %, 2/7, 21 %, 13.7 |
| 1447-1 | 99.8 %, 0/7, 51 %, 35.9 | 100.0 %, 0/3, 15 %, 13.7 | 100.0 %, 0/5, 14 %, 10.2 | 59.0 %, 1/1, 2 %, 8.5 |

`python table.py sheets tracks_dense tracks growpatch --md --per-block`

0343P-1, MANBp-1 and 1447-1 are from scrolls without a tuning block. A purity that rests on one to five judged patches (last number after the slash) says little.

### Four more blocks

The main draw left out three scrolls that have published meshes on the m7 prediction, and no measured block holds the axis of its scroll. A review of this program, by a second AI agent, drew one block in each of the three, and one PHercParis4 block with the axis inside
(`draw_extra.py`, seed 20261225, always the first of the draw), after the program was finished. They do not enter the means above. Only the best rival ran on them.

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 35.4 cm² | 96.7 %, 88.7 % | 13 of 90 | 12 % | 26 % | 75 %, 50 % | 83 s | 1529 cm² | 0.7 GB |
| sheets as of 24 December | 31.2 cm² | 97.4 %, 91.2 % | 9 of 82 | 13 % | 25 % | 71 %, 43 % | 83 s | 1355 cm² | 0.7 GB |
| track graph, dense | 18.6 cm² | 98.7 %, 96.4 % | 10 of 133 | 14 % | 22 % | 50 %, 34 % | 726 s | 92 cm² | 0.6 GB |

| block | sheets: purity, mixed, covered, cm² | track graph, dense: purity, mixed, covered, cm² |
|---|---|---|
| 0009B-1 | 99.8 %, 0/25, 66 %, 21.6 | 99.9 %, 0/42, 52 %, 14.4 |
| 0800-1 | 99.1 %, 1/7, 93 %, 34.3 | 96.4 %, 4/22, 60 %, 19.2 |
| 0841-1 | 88.7 %, 8/13, 50 %, 39.2 | 99.5 %, 1/15, 34 %, 20.7 |
| P4-axis | 99.3 %, 4/45, 93 %, 46.3 | 98.9 %, 5/54, 53 %, 20.3 |

`python table.py sheets tracks_dense --role extra --md` (and `--per-block`). The reference is thin here: 3.0 cm² of ours judged in 0009B-1, 3.5 in 0800-1, 1.1 in 0841-1 and 9.7 in P4-axis. sheets ran with 1 thread here. **On PHerc0841 sheets is clearly worse than the track graph.** Purity 88.7 % with 8 of 13 judged sheets mixed, against 99.5 % and 1 of 15 for the track graph (only 1.1 cm² of ours could be judged), and the last change made it worse. We looked for a sign that would tell such a place in advance and found none: 40 % of its published papyrus has another winding within 8 voxels, but in 0139-2 it is 39 %, and there sheets is the purer one (98.1 against 90.8 %). In the other three blocks it covers more (66 against 52 %, 93 against 60 %, 93 against 53 %) at about the same purity or better.
In P4-axis the core is inside the block, but the program takes it to be outside: its sheets are good there, its `handedness` is empty.

### With the published axis

The blocks are cut away from the core, so the program has to do without it. Given the published axis instead (`run_sheets.py --axis --name sheets_axis`):

| block | found by itself: purity, covered, cm² | with the published axis: purity, covered, cm² |
|---|---|---|
| 0139-1 | 93.9 %, 78 %, 43.8 | 93.9 %, 78 %, 43.4 |
| 0139-2 | 98.1 %, 79 %, 14.2 | 98.1 %, 79 %, 14.1 |
| P4-1 | 91.7 %, 75 %, 38.5 | 91.6 %, 73 %, 37.9 |
| P4-2 | 96.7 %, 83 %, 14.9 | 96.7 %, 83 %, 14.8 |
| P4-axis | 99.3 %, 93 %, 46.3 | 99.3 %, 93 %, 46.5 |

So the missing axis costs next to nothing now. Before the [correction](#correction-of-24-december-2026) sheets without an axis covered 56 % of 0139-1.

### The same numbers for smaller and larger patches

0.02 cm² or more (sheets writes nothing below 0.1 cm² with its defaults):

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 22.7 cm² | 97.2 %, 91.7 % | 41 of 231 | 18 % | 23 % | 72 %, 51 % | 55 s | 1472 cm² | 1.0 GB |
| track graph, dense | 13.2 cm² | 97.0 %, 91.4 % | 94 of 533 | 22 % | 35 % | 52 %, 15 % | 471 s | 101 cm² | 0.6 GB |
| track graph | 12.4 cm² | 97.4 %, 90.7 % | 107 of 634 | 17 % | 31 % | 44 %, 28 % | 384 s | 117 cm² | 0.6 GB |
| GrowPatch | 12.9 cm² | 91.3 %, 73.5 % | 33 of 114 | 7 % | 36 % | 15 %, 4 % | 513 s | 91 cm² | 0.3 GB |

0.5 cm² or more:

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 9.5 cm² | 95.3 %, 83.5 % | 25 of 72 | 20 % | 18 % | 25 %, 0 % | 55 s | 619 cm² | 1.0 GB |
| sheets as of 24 December | 8.1 cm² | 94.7 %, 79.3 % | 21 of 67 | 23 % | 15 % | 25 %, 0 % | 53 s | 555 cm² | 1.0 GB |
| track graph, dense | 0.8 cm² | 81.8 %, 72.8 % | 7 of 14 | 18 % | 29 % | 1 %, 0 % | 471 s | 6 cm² | 0.6 GB |
| track graph | 0.0 cm² | -, - | 0 of 0 | - | - | 0 %, 0 % | 384 s | 0 cm² | 0.6 GB |
| GrowPatch | 1.9 cm² | 91.6 %, 83.3 % | 4 of 7 | 2 % | 32 % | 0 %, 0 % | 513 s | 13 cm² | 0.3 GB |

0.1 cm² or more, judged against the whole reference, also where it contradicts itself:

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 22.7 cm² | 95.1 %, 88.2 % | 60 of 244 | 23 % | - | 69 %, 49 % | 55 s | 1472 cm² | 1.0 GB |
| sheets as of 24 December | 20.0 cm² | 95.3 %, 88.6 % | 52 of 228 | 24 % | - | 65 %, 40 % | 53 s | 1371 cm² | 1.0 GB |
| track graph, dense | 11.1 cm² | 94.5 %, 79.4 % | 128 of 436 | 30 % | - | 44 %, 18 % | 471 s | 85 cm² | 0.6 GB |
| track graph | 5.7 cm² | 94.7 %, 79.6 % | 96 of 232 | 24 % | - | 18 %, 5 % | 384 s | 54 cm² | 0.6 GB |
| GrowPatch | 12.2 cm² | 86.5 %, 59.0 % | 34 of 93 | 8 % | - | 12 %, 2 % | 513 s | 86 cm² | 0.3 GB |

`python table.py sheets tracks_dense tracks growpatch --area 0.02 --md`, `--area 0.5 --md`, `--ref all --md`

### Strips and whole scans

A block of 1 cm cannot show what happens when a sheet grows over many turns. `strip.py` judges boxes of any size, also with the axis inside: every point of a published mesh has a turning angle around the published axis that runs on from
wrap to wrap, every sheet has its own, and while a sheet stays on one winding the difference does not change. All sheets of 0.1 cm² or more, from the program of 25 December 2026 run once on each; what the program gave before is in the second table:

| scan, slices | area | judged on trusted reference | purity, mixed | judged on all of it | purity, mixed | 4 cm² or more: purity, mixed | off the layer | reference covered: trusted, all |
|---|---|---|---|---|---|---|---|---|
| PHerc0139, 3456 to 4608 (**tuned here**) | 529 cm² | 138.8 cm² | 95.5 %, 44 of 113 | 202.8 cm² | 87.3 %, 81 of 121 | 96.1 %, 5 of 23 | 10 % | 83 %, 68 % |
| the same without wraps 40 to 45 | 529 cm² | 135.6 cm² | 96.5 %, 40 of 107 | 176.2 cm² | 92.4 %, 70 of 111 | 97.4 %, 4 of 22 | 11 % | 84 %, 73 % |
| PHerc0139, 1728 to 2880 | 388 cm² | 73.2 cm² | 90.9 %, 97 of 155 | 94.8 cm² | 86.0 %, 128 of 162 | 96.6 %, 2 of 12 | 16 % | 71 %, 60 % |
| PHerc0139, 7488 to 8640 | 610 cm² | 65.4 cm² | 89.7 %, 68 of 124 | 98.5 cm² | 81.4 %, 110 of 143 | 89.8 %, 9 of 15 | 18 % | 66 %, 53 % |
| PHerc0343P, the whole scan | 112 cm² | 17.5 cm² | 97.7 %, 7 of 43 | 19.4 cm² | 96.3 %, 8 of 43 | - | 17 % | 67 %, 63 % |

| before and now | area | purity on trusted reference | trusted reference covered | area in sheets of 4 cm² or more |
|---|---|---|---|---|
| PHerc0139, 3456 to 4608 (**tuned here**) | 493, now 529 cm² | 96.0, now 95.5 % | 82, now 83 % | 225, now 241 cm² |
| PHerc0139, 1728 to 2880 | 293, now 388 cm² | 91.5, now 90.9 % | 56, now 71 % | 16, now 74 cm² |
| PHerc0139, 7488 to 8640 | 477, now 610 cm² | 90.7, now 89.7 % | 58, now 66 % | 66, now 115 cm² |
| PHerc0343P, the whole scan | 94, now 112 cm² | 97.7, now 97.7 % | 59, now 67 % | none |
| PHercMAN5, the whole scroll | 403, now 506 cm² | not known | not known | 71, now 80 cm² |
| PHerc0813, 12096 to 13248 | 317, now 472 cm² | not known | not known | 14, now 25 cm² |
| PHerc0826, 8064 to 10368 | 353, now 617 cm² | not known | not known | none, now 5 cm² |

In the unseen slabs the gain is much larger than in the tuning slab, and it costs up to 1 point of purity. The old row of 1728 to 2880 was made by an earlier version than the others, so a part of its gain may be older than this round.

The three PHerc0139 slabs have 34 to 37 published windings. The first one is the tuning slab. The second was chosen by the reviewing agent. The third was drawn by lot (`numpy.random.default_rng(20261226)`) from the slabs of 1152 slices with 40 cm² or more of published windings that touch
neither the held-out slices nor the other two slabs; only two such slabs were left. Both were run once with the finished program of 24 December and once with the present one, and tuned neither. **The unseen slabs are clearly worse than the tuning slab.**

- The reference is part of the problem: 17 % of its points in the tuning slab, 8 % in the second and 17 % in the third contradict each other or their neighbours. *Trusted* leaves those out, and everything within 16 voxels of them or with another winding within 8. So the trusted column is the kinder one, and it says nothing about pressed places.
- Wraps 40 to 45 of PHerc0139 fail this test most. Without them the tuning slab gains 1 point on the trusted reference and 5 on all of it.
- PHerc0343P is a fragment, and the program finds no core in it. Its eight published meshes are eight layers, and the layer takes the place of the winding.
- We looked at some of the worst places by eye. Some errors are ours and some are in the meshes, as below. We did not count how many are which.

![Where the meshes err](img/strip_mesh.jpg)
![Where the sheets err](img/strip_sheet.jpg)

*Two places where the published meshes contradict the tomography and two where our sheet does. Left: the tomography alone. Middle: published meshes with their wrap numbers. Right: the sheet in red, the others in blue. Ours are the third and the fourth largest errors of the slab 1728 to 2880; at the two largest, two published windings run so close together that the place does not show who errs.*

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
drawn where it has 5 cm² or more. These four blocks do not enter the means above. The last row puts the patches of both sets together and scores them as one: a point of the reference is covered if a patch of either covers it, and area that both have counts once.

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| sheets | 33.4 cm² | 93.4 %, 81.0 % | 14 of 62 | 13 % | 22 % | 84 %, 66 % | 63 s | 1912 cm² | 0.7 GB |
| sheets as of 24 December | 31.7 cm² | 93.5 %, 80.8 % | 15 of 63 | 14 % | 21 % | 83 %, 64 % | 62 s | 1827 cm² | 0.7 GB |
| ATLAS-30K | 4.6 cm² | 99.1 %, 98.1 % | 3 of 38 | 21 % | 16 % | 23 %, 13 % | not known | - | - |
| **sheets and ATLAS-30K together** | 34.0 cm² | 94.6 %, 84.1 % | 17 of 100 | 14 % | 20 % | 85 %, 67 % | - | - | - |

| block | sheets: purity, mixed, covered, cm² | ATLAS-30K: purity, mixed, covered, cm² | together: purity, mixed, covered, cm² |
|---|---|---|---|
| A0139 | 96.0 %, 5/23, 88 %, 42.8 | 98.5 %, 1/15, 15 %, 6.1 | 96.4 %, 6/38, 89 %, 43.3 |
| AP4 | 96.8 %, 3/24, 90 %, 27.2 | 100.0 %, 0/14, 46 %, 7.5 | 97.8 %, 3/38, 93 %, 28.5 |
| A0814 | 81.0 %, 6/12, 66 %, 23.2 | 98.1 %, 2/7, 18 %, 2.0 | 84.1 %, 8/19, 67 %, 23.5 |
| A1447 | 100.0 %, 0/3, 90 %, 40.6 | 100.0 %, 0/2, 13 %, 2.7 | 100.0 %, 0/5, 91 %, 40.8 |

`python table.py sheets atlas=ATLAS-30K both --role atlas --md` (and `--per-block`); `both` is `python score.py BLOCK both FOLDER_1 FOLDER_2 --local`. The data set does not aim to fill a block, so its coverage is a fact about the set and not about the method.

- **Its purity is better than ours.** A0814 is a crushed place where half of our judged patches change layer. Whoever needs surfaces to train on should take ATLAS-30K.
- **sheets fills what lies between and around its patches:** 84 % of the reference against 23 %, seven times the area, in pieces of up to 1.4 cm² per block against 0.25. That is what a page to read needs.
- **Together they cover 85 %**, only 1 point more than sheets alone: where ATLAS-30K has a patch, sheets nearly always has one too. In PHercParis4 it adds most (90 to 93 %).
- On the nine main blocks the two together cover what sheets covers alone, because ATLAS-30K has next to nothing there.

### Is the patch on the predicted surface at all?

Needs no reference, so it also sees the patches that the tables above cannot judge. Share of the patch area with a predicted voxel within 3 voxels, and patches with less than 70 %:

| | patch area on the prediction | patches with less than 70 % of it there | area on the prediction, repeats counted once |
|---|---|---|---|
| sheets | 98.5 % | 0 of 634 | 22.4 cm² |
| sheets as of 24 December | 98.7 % | 0 of 564 | 19.8 cm² |
| tracks_dense | 97.1 % | 0 of 808 | 10.7 cm² |
| tracks | 96.5 % | 0 of 522 | 5.5 cm² |
| growpatch | 69.5 % | 181 of 404 | 8.1 cm² |

`python support.py sheets tracks_dense tracks growpatch`

About three tenths of the GrowPatch area does not lie on the prediction: from a random seed it often leaves the sheet and cuts across its neighbours. This measures the automatic
use. Seeds placed by a person, as the tool is meant to be used, were not tried.

### Tuning blocks

| block | sheets: purity, mixed, covered, cm² |
|---|---|
| 0814-t1 | 99.5 %, 1/30, 80 %, 11.0 |
| 0500P2-t1 | 98.4 %, 3/27, 57 %, 14.4 |
| 0139-t1 | 99.7 %, 1/35, 95 %, 44.2 |
| P4-t1 | 99.9 %, 0/37, 94 %, 42.9 |

`python table.py sheets --role tune --md --per-block`. Seen while the program was being made, so they are not a result.

## Second round, 25 December 2026

On a line of text of PHerc0306B the prediction was there and the sheets were not: of the inked points of the line 99.8 % had predicted papyrus within 4 voxels, and 87 % had a sheet of 0.5 cm² or more. On the whole published mesh around it 93 % of the points got the right winding number, and 55 % got a sheet.
We looked for the stage where it was lost and changed three things. The rules were written into [PROTOCOL.md](PROTOCOL.md), section 8, before the runs.

| on the mesh of PHerc0306B (**tuned here**) | letters of the line | the whole mesh |
|---|---|---|
| before | 87 % | 55 % |
| 1. what is predicted outside the scroll, where the masked CT is 0, is dropped (`--ct`) | 97 % | 58 % |
| 2. the flattening drops a point only when the discs there spread *off* the sheet; until now a slip *along* the sheet left a hole too | 99 % | 60 % |
| 3. a sheet is cut where two of the six reruns disagree with the answer, not one (`doubt=2`) | 99.6 % | 66 % |

Of the sheet that holds the line, 0.7 % of the area there lies 4 to 8 voxels off the mesh and nothing farther. Around the line it is less good: some smaller sheets of the same slab have a quarter to two thirds of their judged area 8 voxels or more off the mesh, on a neighbour.

**On data that tuned nothing:**

- *Eight blocks* (`role: extra` and `atlas`), one change at a time. The rule was: a change stays if mean coverage goes up and mean purity goes down by 0.5 points at most.

| eight blocks | covered | purity | area per block |
|---|---|---|---|
| before | 76.9 % | 95.4 % | 31.4 cm² |
| with 2 | 78.4 % | 95.2 % | 32.8 cm² |
| with 2 and 3 | 79.4 % | 95.1 % | 34.4 cm² |

  Both stay. The price is in the crushed blocks: in 0841-1 purity fell from 91.2 to 88.7 %, and its largest losses come from change 2. The crops hold no void, so change 1 cannot be judged here.
- *A second text*, PHercParis4, segment 20231031143852 with its published label, chosen before it was looked at: sheets of 0.5 cm² or more cover 90.9 % of the inked points, before 88.7 %; the whole mesh 91.6 %, before 87.3 %. **But the page used to be one sheet and is now three.**
- *The slabs* are [above](#strips-and-whole-scans).

**What did not win and is not in the program:** a looser rule for two pieces that lie face to face (it covered 79 % of the mesh of PHerc0306B, and cost 1.2 points of purity in the tuning slab); asking for more touching votes before joining (purer, but less area); a cut at three reruns
(no better than two); other values of the confidence limit (no effect).

## Correction of 24 December 2026

The reviewing agent found that `reference.py` used a wrong axis for PHerc0139. The published axis belongs to the 2.399 µm scan, and the program only scaled it to the 9.362 µm scan of the prediction. The two scans are turned by about
180 degrees against each other and shifted along z, so the axis was 727 to 1,181 voxels (7 to 11 mm) off. It is now carried over with a wrap that is published in both scans (`between_volumes`, off by 2.5 voxels in the median, held-out
slices left out).

- **What it changed in the tables:** little. The references of 0139-1, 0139-2, 0139-t1 and A0139 were built again and every method was scored again on them. For the rivals no purity moved by more than 0.8 points and no coverage by more than 1.
- **What it changed in the conclusions:** an earlier version of this page said that giving sheets the published axis of 0139-1 did not help (47 % covered instead of 58 %). That was the wrong axis. With the right one it covers 74 %. So the place of the axis was
  the reason why that block stayed half empty. The program was changed: it now notices that the core is not in the box and puts the axis outside. The `sheets` rows of that day were from the changed program: on the nine blocks purity went from 97.6 to 97.4 %, coverage from 66 to 68 % and area from 18.1 to 20.0 cm² per block.
  The change was set on boxes cut from the tuning slab, and never on a measured block. But it was the review of two measured blocks that showed the need for it, so for the sheets rows the nine blocks are no longer strictly unseen.
- **A rule of the protocol is broken by 0139-1.** Section 2 of PROTOCOL.md keeps the axis 150 voxels away from every measured block. Checked with the right axis, the nearest point is 107 voxels away in 0139-1. In 0139-2 it is 781. The block was kept, because it was drawn and
  published before; its axis is outside the block, so the reason for the rule (one layer meeting itself after a full turn) does not arise. The draw itself also used the wrong axis to refuse candidates, so with the right one it might have come out differently.

The slabs and the two whole scans of that day were run a few hours before the last change of the test for the core. We checked that the final program takes the same decision (the core is inside; outside for the fragment PHerc0343P),
and on the tuning slab that it gives the same winding numbers to the byte. The slab 1728 to 2880 was run by the reviewing agent with an earlier version, and its work files were gone, so it was not checked.

The same changes are listed in section 8 of [PROTOCOL.md](PROTOCOL.md). The two columns *area judged* and *off the layer* and the four extra blocks were added on the same day.

## Pictures

The sheets in the pictures are from the present program. The panels of the reference and of the official tools were not drawn again: they are cut from the earlier pictures of the same places. The first picture of the main README, the same 5 mm of papyrus on every mesh (`WORK/out/BLOCK` holds the patches of each method):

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
