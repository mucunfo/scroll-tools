# sheets: a whole scroll, separated into sheets, on a CPU

One command reads the published surface prediction of a scroll (`surface-m7`) and writes the papyrus as separate sheets, one
`tifxyz` folder each, with an index: area, confidence, winding number, and which sheet lies on which.

![A slice of PHerc0139 with every sheet in its own colour](img/section_0139.jpg)

*PHerc0139, slice 4000. Left: the sheets of one run, on the CT. A colour that goes round and round is one sheet of several turns. Right: the white box, before
and after. In the crushed rim the sheets are short, and some papyrus gets none.*

![The largest sheet of the run, in the scroll and opened](img/opened_0139.jpg)

*The largest sheet of the same run, still rolled (red) and opened. Nobody drew, clicked or corrected anything. Where published
windings exist (12.7 of its 28.4 cm²), 99.5 % of it follows them.*

```bash
pip install numpy numcodecs urllib3      # plus g++ and zlib; the C++ part builds itself on the first run
python sheets.py https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0826/representations/predictions/surfaces/20250821151701-surface-20260413222639-surface-m7-L0-th0.2.zarr out/0826
```

- **No GPU, no annotation, no seed.** The input is the prediction, over https or from a local folder. Nothing else is needed.
- **Stop it whenever you like.** The same command goes on from the last finished block, or from the last finished rerun of the solve.
- **Same result every time:** the files are identical with 1 or with 4 threads, and after a run that was killed.
- `--z 3456:4608` does part of a scroll. `--threads`, `--min-area`, `--step` and the rest: `python sheets.py --help`.

## Results

Unless it says otherwise, everything below was measured with the code as it is here, on 2 threads of a shared 4-core machine, from the published `surface-m7` predictions at 8.6 to 9.6 µm, with the values that are
the defaults now. They were set on the four tuning blocks of `bench/PROTOCOL.md` and on the PHerc0139 strip, never on the measured blocks of the bench.

**Against the official tools**, on nine blocks of 1024³ voxels (about 1 cm) from seven scrolls. The blocks were drawn by lot and the rules frozen before any method ran. Same input and same processor for all, sheets of 0.1 cm² or more, mean of
the nine blocks and the worst of them:

| | area, repeats counted once | purity: mean, worst block | mixed patches | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|
| **sheets** | 18.1 cm² | 97.6 %, 92.4 % | 32 of 215 | 66 %, 43 % | 61 s | 1069 cm² | 1.0 GB |
| official track graph, tracks twice as dense | 11.1 cm² | 96.9 %, 90.8 % | 84 of 416 | 46 %, 15 % | 471 s | 85 cm² | 0.6 GB |
| official track graph | 5.7 cm² | 97.5 %, 90.1 % | 68 of 215 | 19 %, 5 % | 384 s | 54 cm² | 0.6 GB |
| official GrowPatch | 12.2 cm² | 88.4 %, 59.0 % | 29 of 88 | 13 %, 2 % | 513 s | 86 cm² | 0.3 GB |

So sheets finds more papyrus than either tool, 66 % of the reference against 46 %, for an eighth of the processor time (the dense track graph was still gaining when its time was up). Its purity is no better than that of the track graph: ahead on four blocks, behind on five. In patches of 0.5 cm² or more
its purity falls to 94.7 %, and on four extra blocks the published patches of ATLAS-30K are purer than ours (99.1 against 93.9 %), with 23 % of the reference covered against 75 %. Every block, the settings of the rivals, ATLAS-30K, pictures and the command behind each table are in [bench/](bench/README.md).

![One block with the reference, sheets, the track graph and GrowPatch](bench/img/1447-1_cut.jpg)

*A block of PHerc1447, a scroll that none of the tools was tuned for. From the left: published reference, sheets, track graph (dense), GrowPatch. The two blocks where our purity is worst are shown in [bench/](bench/README.md#pictures).*

**Tuning blocks** (same size, seen while the program was made, so this is what it can do when tuned for the place and not a result):

| block | sheets | purity | mixed sheets | reference surface covered |
|---|---|---|---|---|
| PHerc0139 | 43.9 cm² | 99.7 % | 1 of 35 | 95 % |
| PHercParis4 | 41.1 cm² | 99.9 % | 0 of 34 | 92 % |
| PHerc0814 | 8.5 cm² | 99.6 % | 1 of 31 | 67 % |
| PHerc0500P2 | 14.4 cm² | 98.6 % | 2 of 26 | 58 % |

"Mixed" means that another winding holds 5 % or more of the sheet. As in the protocol, both tables count only the reference that agrees with itself.
Against all of it, purity on the nine blocks is 95.4 %, and on the tuning blocks 96.0, 99.7, 99.5 and 97.1 %.

**Strips across a whole scroll** (every x and y):

| scroll, slices | sheets of 0.1 cm² or more | 4 cm² or more | largest | purity |
|---|---|---|---|---|
| PHerc0139, 3456 to 4608 | 493 cm² in 534 | 225 cm² in 27 | 28.4 cm², 27 cm along the papyrus | 95.7 % (97.2 %) |
| PHerc0826, 8064 to 10368 | 353 cm² in 1232 | none | 2.9 cm² | no reference |
| PHerc0813, 12096 to 13248 | 317 cm² in 1094 | 14 cm² in 3 | 5.7 cm² | no reference |

The purity of the strip is against the 37 published windings of PHerc0139, by the rules of the bench. They cover about a quarter of our area (134 cm²); the rest is not
judged. In brackets: without windings 40 to 45, most of which fail the bench's own consistency test. Sheets of 4 cm² or more have 96.5 % (98.5 %), and 6 of the 22 judged
ones are mixed (2 of 20). Four of those six have less than 60 % of their judged part on one winding. **This is below the 99.4 % of the tuning blocks and the 97.6 % of the nine blocks.** Part of the difference is ours and part is in the reference: at one place we followed
in the CT, one unbroken layer changes its published number. How much of the difference is whose is not measured. One constant ties our winding numbers to 93 % of the area of
all published windings.

PHerc0826 and PHerc0813 are crushed and have no published segments, so **their purity is not known**. The checks there are the look of the layers in the CT and the
axis, which the program finds by itself. In PHerc0813 it lies 19 to 102 voxels (0.2 to 1 mm) from the hand-made umbilicus. In PHerc0826 it lies 484 to 728 voxels (5 to 7 mm)
from it, in a core that is pressed flat. In both, the two possible senses of the spiral explain the evidence equally well (less than 0.1 % apart), so the
**handedness is not settled there**, and the winding numbers may run the other way.

What made the sheets larger, on the PHerc0139 strip (sheets of 4 cm² or more, purity without windings 40 to 45):

| | area | largest | purity |
|---|---|---|---|
| one winding number per piece, six reruns | 114 cm² | 16 cm² | 90.2 % |
| + a gap is worth "at least one winding", not "exactly one" | 324 cm² | 84 cm² | 96.8 % |
| + no sheet may face itself, weak contacts do not join | 235 cm² | 29 cm² | 98.5 % |

(areas here before flattening, 3 to 5 % more than on the grid; the first two rows are from earlier versions; every row was tried on this strip, so its purity is not that of an unseen one). `--set face=8` gives larger sheets (one of 49 cm² here) at 98.0 %.

**Time and memory**, 2 threads, download included, while other work kept the four cores busy:

| | slices | time | read | peak memory |
|---|---|---|---|---|
| PHerc0139 strip, from nothing, killed and resumed four times | 1152 | 46 min (29 min of processor time) | 1.0 GB | 1.8 GB |
| PHerc0813 strip, crushed | 1152 | 47 min | 2.1 GB | 2.0 GB |

A **whole scroll** was not run. From the strips we estimate 14 h for PHerc0139 (20,974 slices, 9 h of processor time) and 10 h for PHerc0813 (about 15,000 slices with papyrus),
and up to 15 GB of disk for the work folder. Time grows in proportion to the length and falls with more threads. Memory: the blocks need 1.8 to 2.1 GB with 2 threads, whatever the length. The solve keeps
a few numbers for every piece of the scroll. We tested that part with 16,128 slices (31 million pieces, the PHerc0826 strip stacked seven times, with ready winding numbers): 1.3 GB. Finding
the numbers works on two layers of blocks at a time and took 0.7 GB at most on the strips. So we expect a whole scroll to stay near 2 GB with 2 threads.

## Output

```
out/sheets/s00000/{x,y,z}.tif, meta.json   tifxyz, grid step 10 voxels, coordinates in voxels of the prediction
out/sheets/s00000/confidence.tif           0 to 1 per grid point: share of the evidence around it that agrees with the answer
out/index.csv, out/index.json              one row per sheet, largest first
```

`index.json` has for every sheet its area in cm², mean confidence, winding number, box, stretch of the flattening, and the sheets
directly `outside` and `inside` it, each with the overlap in cm² and the share of votes that agree on the order. Rows of the grid run
up the scroll and columns run around it; the normal points away from the axis, as in the published segments.

## How it works

The hard part is not finding papyrus. It is never joining two neighbouring turns: one wrong bridge in a scroll of hundreds of
square centimetres turns a large sheet into a mix of two.

1. **Surfels and atoms** (`src/block.cpp`, blocks of 576³ voxels). The prediction is covered with small discs, about 8 voxels apart.
   Discs that touch and lie in one plane are joined, surest first, and never two discs that see each other across a gap. The
   pieces stay small on purpose (100 discs at most), so a mistake stays small too.
2. **Evidence** between pieces: "they touch and line up" says *same sheet*; "b is the next surface along the normal of a" says
   *one winding further out*. Blocks overlap, and evidence crosses their faces.
3. **Sides and axis** are found from the data. The two sides of the papyrus are carried along the sheets, around folds, and then from sheet to
   sheet. Seen from the core of a scroll every sheet turns its back, so the axis is the place that the sheets look away from in every direction, one
   place per 400 slices. It works on crushed scrolls, where the middle of the outline is not the core. `--umbilicus` gives an axis by hand.
4. **One winding number for every piece of the scroll** (`src/graph.cpp`). A vote says how many windings lie between two pieces, corrected by
   the angle around the axis. Going against "touching" costs the same in both directions. "Next surface outwards" is one-sided: at least one winding is certain, exactly one is
   not, because the prediction misses sheets. The answer is the set of whole numbers that contradicts the least evidence. It starts from a greedy
   solution and goes down by minimum cuts, each of which moves the best set of pieces by one winding, until no set gives a gain.
   So two large areas are joined because hundreds of places agree, not because one bridge exists. Votes from places that contradict
   themselves (each block is first solved alone) weigh less, so that a break falls in the mess and not in clean sheets.
5. **When in doubt, do not join.** The solve is repeated six times with the evidence disturbed (each 256-voxel cube and each kind of vote gets
   a random weight). Where the answer moves by a winding in any rerun, the sheet is cut. And two pieces that lie face to face with the same
   winding number are never put in one sheet: no sheet passes in front of itself without its number having moved on.
6. **Flattening** (`src/export.cpp`). The discs of a sheet are laid flat as nearly isometric as possible and sampled on a regular grid.

Memory stays bounded because blocks are read one at a time and the winding numbers are solved two layers of blocks at a time, going up the scroll, with
everything below held fixed.

## Limits

- It separates what the prediction shows. Where the model fused two layers or left a hole, the sheet ends.
- The prediction decides where the surface lies in the papyrus; use `restack/` or `snap/` to move it onto the ink.
- Winding numbers count from an arbitrary zero and may differ by a constant between parts of a scroll that nothing connects.
- In a small box that does not hold the scroll axis, and in some crushed scrolls, the handedness cannot be told from the data. The winding numbers may then run the other way. `--set spin=1` or `--set spin=-1` fixes it by hand.

## Pictures

```bash
python view.py out/0139 4000 cut.png                                          # quick look: a slice, every sheet in a colour
python figures.py section out/0139 CT_ZARR 4000 section.jpg --zoom 1900:2660 1500:2500      # the pictures above; needs Pillow
python figures.py opened out/0139 CT_ZARR s00000 opened.jpg
```

## Tests

`python tests/test_sheets.py` makes a small scroll with a known answer (one spiral with holes and with lumps that glue turns together) and checks that no sheet
changes turn, that 1 and 4 threads give the same bytes, and that a run killed twice ends with the same bytes. The same was checked on the PHerc0139 tuning block: 1 thread, 4 threads,
2 threads killed twice between blocks, and 2 threads killed inside a rerun of the solve gave the same bytes.

MIT licence.
