# Benchmark for sheet patches

Nine blocks of the published m7 surface prediction, 1024³ voxels (about 1 cm) each, from seven scrolls. Every method gets the same crop on the same processor and
returns patches. The published segments say which layer of papyrus a patch is on. Blocks were drawn by lot and the rules frozen in git **before** any method ran on them:
[PROTOCOL.md](PROTOCOL.md). How the rivals were set up and tuned: [RIVALS.md](RIVALS.md).

## Result

Mean over the nine blocks, each with the same weight, and the worst of the nine. Patches of 0.1 cm² or more.

| | area, repeats counted once | purity: mean, worst block | mixed patches | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|
| **sheets** | 18.1 cm² | 97.6 %, 92.4 % | 32 of 215 | 66 %, 43 % | 61 s | 1069 cm² | 1.0 GB |
| official track graph, tracks twice as dense | 11.1 cm² | 96.9 %, 90.8 % | 84 of 416 | 46 %, 15 % | 471 s | 85 cm² | 0.6 GB |
| official track graph | 5.7 cm² | 97.5 %, 90.1 % | 68 of 215 | 19 %, 5 % | 384 s | 54 cm² | 0.6 GB |
| official GrowPatch | 12.2 cm² | 88.4 %, 59.0 % | 29 of 88 | 13 %, 2 % | 513 s | 86 cm² | 0.3 GB |

`python table.py sheets tracks_dense tracks growpatch --md`

**What sheets does better:** it covers more of the reference than every rival on every block, 66 % against 46 % for the best of them, with about an eighth of the processor time. A processor hour gives 12 times the area. Its pieces are larger: 6.4 cm² per block
in patches of 0.5 cm² or more, against 1.9 for GrowPatch and 0.8 for the track graph.

**Where it does not win:**

- **Purity is a draw with the track graph.** 97.6 % against 96.9 % on average. Block by block, sheets is purer on four and the dense track graph on five. In both PHercParis4 blocks the track graph is clearly better (96.4 against 92.4 %, 99.3 against 96.6 %). Fewer
  of our patches are mixed (15 % against 20 %), but 15 % is still one in seven.
- **Its larger patches are less pure.** Of the patches of 0.5 cm² or more, 17 of 57 are mixed and purity is 94.7 % on average, 81.8 % in the worst block. The rivals make few of that size (14 and 7 judged patches), and those are mixed about half the time.
- **It leaves clear papyrus empty.** In the upper half of block 0139-1 (picture below) whole layers that stand free in air get no sheet. We do not know why yet. Giving it the published axis of the scroll did not help (47 % covered instead of 58 %).
- **It was tuned too well.** On the four tuning blocks its purity is 99.4 % and it covers 78 %; here it is 97.6 % and 66 %.
- **ATLAS-30K is purer** on the windows it covers (below).
- **An early prototype of ours does as well on these blocks** (97.5 % pure, 65 % covered, 73 s, 3.2 GB, before any tuning). What was added since shows on whole strips of a scroll, where sheets grow past 20 cm² (`../README.md`), and in memory. A block of 1 cm cannot show it.
- The rivals need less memory.

- **More time would bring the dense track graph closer.** It had seeds left on all nine blocks when its time was up:

| processor seconds per block | 150 | 250 | 350 | 450 |
|---|---|---|---|---|
| tracks_dense | 15 % | 28 % | 39 % | 44 % |
| tracks | 12 % | 17 % | 18 % | 19 % |
| growpatch | 2 % | 4 % | 9 % | 11 % |

`python curve.py --md tracks_dense tracks growpatch` (reference covered, mean of the nine blocks, after `curve.py BLOCK NAME WORK/out/BLOCK/NAME` for each). sheets needs 35 to 93 seconds per block and covers 66 %. The rivals got at least 4.8 times the
time of sheets on every block. The track graph with the usual tracks ran out of seeds on five blocks, so more time does not help it there.

### Block by block

Purity, mixed patches of judged patches, share of the trusted reference covered, area with repeats counted once (cm²).

| block | sheets: purity, mixed, covered, cm² | track graph, dense: purity, mixed, covered, cm² | track graph: purity, mixed, covered, cm² | GrowPatch: purity, mixed, covered, cm² |
|---|---|---|---|---|
| 0139-1 | 93.6 %, 12/36, 58 %, 28.3 | 93.1 %, 22/57, 38 %, 18.6 | 93.1 %, 50/109, 42 %, 19.7 | 95.6 %, 7/22, 19 %, 9.7 |
| 0139-2 | 98.2 %, 3/21, 75 %, 13.3 | 90.8 %, 31/70, 42 %, 11.2 | 90.1 %, 9/21, 14 %, 4.7 | 88.6 %, 2/4, 6 %, 15.0 |
| P4-1 | 92.4 %, 13/57, 67 %, 27.7 | 96.4 %, 12/65, 54 %, 16.4 | 97.7 %, 5/34, 20 %, 6.2 | 88.4 %, 11/23, 13 %, 13.5 |
| P4-2 | 96.6 %, 2/27, 82 %, 13.9 | 99.3 %, 4/57, 63 %, 8.2 | 99.9 %, 0/4, 5 %, 1.3 | 100.0 %, 0/3, 3 %, 13.7 |
| 0814-1 | 99.9 %, 0/19, 86 %, 24.0 | 99.9 %, 0/30, 55 %, 12.8 | 99.9 %, 0/9, 20 %, 3.7 | 100.0 %, 0/5, 12 %, 12.7 |
| 0500P2-1 | 99.3 %, 2/26, 48 %, 13.8 | 94.6 %, 13/63, 38 %, 11.0 | 96.8 %, 4/15, 9 %, 2.9 | 97.5 %, 2/17, 24 %, 10.1 |
| 0343P-1 | 98.6 %, 0/7, 43 %, 7.0 | 97.6 %, 2/12, 31 %, 4.0 | 99.9 %, 0/3, 9 %, 1.3 | 72.4 %, 4/6, 19 %, 12.8 |
| MANBp-1 | 99.4 %, 0/15, 83 %, 5.1 | 100.0 %, 0/59, 75 %, 3.9 | 100.0 %, 0/15, 33 %, 1.7 | 94.4 %, 2/7, 21 %, 13.7 |
| 1447-1 | 99.9 %, 0/7, 48 %, 29.9 | 100.0 %, 0/3, 15 %, 13.7 | 100.0 %, 0/5, 14 %, 10.2 | 59.0 %, 1/1, 2 %, 8.5 |

`python table.py sheets tracks_dense tracks growpatch --md --per-block`

0343P-1, MANBp-1 and 1447-1 are from scrolls without a tuning block. A purity that rests on one to five judged patches (last number after the slash) says little.

### The same numbers for smaller and larger patches

0.02 cm² or more (sheets writes nothing below 0.1 cm² with its defaults):

| | area, repeats counted once | purity: mean, worst block | mixed patches | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|
| sheets | 18.1 cm² | 97.6 %, 92.4 % | 32 of 215 | 66 %, 43 % | 61 s | 1069 cm² | 1.0 GB |
| track graph, dense | 13.2 cm² | 97.0 %, 91.4 % | 94 of 532 | 52 %, 15 % | 471 s | 101 cm² | 0.6 GB |
| track graph | 12.4 cm² | 97.4 %, 90.7 % | 106 of 634 | 44 %, 28 % | 384 s | 117 cm² | 0.6 GB |
| GrowPatch | 12.9 cm² | 91.3 %, 73.5 % | 33 of 113 | 15 %, 4 % | 513 s | 91 cm² | 0.3 GB |

0.5 cm² or more:

| | area, repeats counted once | purity: mean, worst block | mixed patches | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|
| sheets | 6.4 cm² | 94.7 %, 81.8 % | 17 of 57 | 22 %, 0 % | 61 s | 379 cm² | 1.0 GB |
| track graph, dense | 0.8 cm² | 81.9 %, 72.8 % | 7 of 14 | 1 %, 0 % | 471 s | 6 cm² | 0.6 GB |
| track graph | 0.0 cm² | -, - | 0 of 0 | 0 %, 0 % | 384 s | 0 cm² | 0.6 GB |
| GrowPatch | 1.9 cm² | 91.6 %, 83.3 % | 4 of 7 | 0 %, 0 % | 513 s | 13 cm² | 0.3 GB |

0.1 cm² or more, judged against the whole reference, also where it contradicts itself:

| | area, repeats counted once | purity: mean, worst block | mixed patches | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|
| sheets | 18.1 cm² | 95.4 %, 87.4 % | 48 of 225 | 63 %, 40 % | 61 s | 1069 cm² | 1.0 GB |
| track graph, dense | 11.1 cm² | 94.5 %, 79.4 % | 128 of 436 | 44 %, 18 % | 471 s | 85 cm² | 0.6 GB |
| track graph | 5.7 cm² | 94.7 %, 79.6 % | 96 of 232 | 18 %, 5 % | 384 s | 54 cm² | 0.6 GB |
| GrowPatch | 12.2 cm² | 86.5 %, 59.0 % | 34 of 93 | 12 %, 2 % | 513 s | 86 cm² | 0.3 GB |

`python table.py sheets tracks_dense tracks growpatch --area 0.02 --md`, `--area 0.5 --md`, `--ref all --md`

### ATLAS-30K

ATLAS-30K is a published set of patches, made by its author with a GPU, that covers chosen windows of each scroll. The nine blocks mostly fall between those windows, so one more block per scroll was
drawn where it has 5 cm² or more. These four blocks do not enter the means above.

| | area, repeats counted once | purity: mean, worst block | mixed patches | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|
| sheets | 27.5 cm² | 93.9 %, 82.4 % | 15 of 62 | 75 %, 57 % | 74 s | 1340 cm² | 1.0 GB |
| ATLAS-30K | 4.6 cm² | 99.1 %, 98.1 % | 3 of 38 | 23 %, 13 % | not known | - | - |

| block | sheets: purity, mixed, covered, cm² | ATLAS-30K: purity, mixed, covered, cm² |
|---|---|---|
| A0139 | 96.5 %, 6/24, 88 %, 41.6 | 98.5 %, 1/15, 15 %, 6.1 |
| AP4 | 96.7 %, 3/23, 89 %, 25.5 | 100.0 %, 0/14, 46 %, 7.5 |
| A0814 | 82.4 %, 6/12, 57 %, 15.7 | 98.1 %, 2/7, 18 %, 2.0 |
| A1447 | 100.0 %, 0/3, 66 %, 27.5 | 100.0 %, 0/2, 13 %, 2.7 |

`python table.py sheets atlas=ATLAS-30K --role atlas --md` (and `--per-block`). The data set does not aim to fill a block, so its coverage is a fact about the set and not about the method. Its purity is better than ours:
A0814 is a crushed place where half of our judged patches change layer.

### Is the patch on the predicted surface at all?

Needs no reference, so it also sees the patches that the tables above cannot judge. Share of the patch area with a predicted voxel within 3 voxels, and patches with less than 70 %:

| | patch area on the prediction | patches with less than 70 % of it there | area on the prediction, repeats counted once |
|---|---|---|---|
| sheets | 98.8 % | 0 of 549 | 17.9 cm² |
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

## Pictures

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
| `blocks.json`, `draw_blocks.py`, `draw_atlas.py` | the drawn blocks and how they were drawn |
| `reference.py`, `references.json` | layer ids and trusted area from published meshes |
| `run_sheets.py` | runs and scores `../sheets.py` on every block |
| `score.py`, `table.py`, `curve.py`, `support.py` | one block, all blocks, coverage against processor time, share of area on the prediction |
| `figures.py` | one XY slice per method, and the largest patches flattened with their fibres |
| `rivals/` | the official track graph, the official GrowPatch and ATLAS-30K, run on the same blocks |

Only `role: tune` blocks may be used to set parameters.
