# sheets: papyrus from a surface prediction, separated into sheets, on a CPU

One command reads the published surface prediction of a scroll (`surface-m7`) and writes the papyrus as separate sheets, one
`tifxyz` folder each, with an index: area, confidence, winding number, and which sheet lies on which. It works on a block, on a slab through the scroll or on a whole scan.
The largest run so far is PHerc0175A, a scroll of 11 cm, in six slabs: 5,072 cm² in 10,116 sheets, 4.2 hours on a desktop computer.

![A slice of PHerc0139 with every sheet in its own colour](img/section_0139.jpg)

*PHerc0139, slice 4000. Left: the sheets of one run, on the CT. A colour that goes round and round is one sheet of several turns. Right: the white box, before
and after. In the crushed rim the sheets are short, and some papyrus gets none. This is the slab on which the program was tuned; slabs that it had not seen look like [this](#slabs-it-had-not-seen).*

```bash
pip install numpy numcodecs urllib3      # plus g++ and zlib; the C++ part builds itself on the first run
URL=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com
M7_0139=$URL/PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr

python sheets.py $M7_0139 out/first --z 3456:4032 --y 2880:4032 --x 2304:3456      # 57 sheets, 24.7 cm2, in 0.5 to 1.5 minutes
```

- **No GPU, no annotation, no seed.** The input is the prediction, over https or from a local folder. Nothing else is needed.
- **Stop it whenever you like.** The same command goes on from the last finished block, or from the last finished rerun of the solve.
- **Same result every time:** the files are identical with 1, 2 or 4 threads, and after a run that was killed.
- `--z 3456:4608` takes a slab of the scroll, and without `--z`, `--y` and `--x` it takes the whole scan. `--threads`, `--min-area`, `--step` and the rest: `python sheets.py --help`.

## Results

Unless it says otherwise, everything below was measured with the code as it is here, on 2 threads of a shared 4-core machine, from the published `surface-m7` predictions at 8.6 to 9.6 µm, with the values that are
the defaults now. They were set on the four tuning blocks of `bench/PROTOCOL.md` and on one slab of PHerc0139 (slices 3456 to 4608), never on the measured blocks of the bench. (The last change, the test for the core, was prompted by a review of two of these blocks; see the [correction](bench/README.md#correction-of-24-december-2026).)

**Against the official tools**, on nine blocks of 1024³ voxels (about 1 cm) from seven scrolls. The blocks were drawn by lot and the rules frozen before any method ran. Same input and same processor for all, sheets of 0.1 cm² or more, mean of
the nine blocks and the worst of them:

| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |
|---|---|---|---|---|---|---|---|---|---|
| **sheets** | 20.0 cm² | 97.4 %, 91.0 % | 35 of 220 | 19 % | 23 % | 68 %, 43 % | 63 s | 1145 cm² | 1.0 GB |
| official track graph, tracks twice as dense | 11.1 cm² | 96.8 %, 90.8 % | 84 of 417 | 25 % | 33 % | 45 %, 15 % | 471 s | 85 cm² | 0.6 GB |
| official track graph | 5.7 cm² | 97.4 %, 90.1 % | 69 of 215 | 19 % | 30 % | 19 %, 5 % | 384 s | 54 cm² | 0.6 GB |
| official GrowPatch | 12.2 cm² | 88.4 %, 59.0 % | 29 of 88 | 6 % | 36 % | 13 %, 2 % | 513 s | 86 cm² | 0.3 GB |

- *Purity* is the share of a sheet that stays on one winding. It is known only where published meshes exist: *area judged*. The other four fifths of our area are not checked by anybody.
- *Off the layer* is the share of the area more than 4 voxels (about 40 µm) from the layer that the sheet is on.
- sheets covers more than every rival on each of these nine blocks, for about a seventh of the processor time. The dense track graph was still gaining when its time was up.
- **Its purity is no better than that of the track graph**: ahead on four blocks, behind on five.
- **Larger sheets are less pure.** In patches of 0.5 cm² or more it is 94.7 % on average and 79.3 % in the worst block, and 21 of 67 are mixed.
- **On PHerc0841 it fails.** Purity 91.2 % with 6 of 11 judged sheets mixed, against 99.5 % and 1 of 15 for the track graph (only 0.9 cm² of ours could be judged). That is one of four [extra blocks](bench/README.md#four-more-blocks) from outside the main draw.
- On four other blocks the published patches of ATLAS-30K are purer than ours (99.1 % against 93.5 %, with 23 % of the reference covered against 83 %).

Every block, the settings of the rivals, pictures and the command behind each table are in [bench/](bench/README.md).

**On papyrus set aside before we wrote any code**, 14 blocks of PHerc1667, PHercParis4 and PHerc0139, opened once: 81 % of the reference covered with 99.2 % purity in 46 s, against 57 %, 98.4 % and 451 s for the dense track graph and 31 %, 94.9 % and 494 s for GrowPatch.
It covers more than both on 13 of the 14 blocks and less than both on one. All blocks: [HELDOUT.md](../docs/HELDOUT.md).

### Can the sheets be read?

![The same letters on a traced sheet, on the published mesh and in the published label](../docs/heldout_letters_PHercParis4.jpg)

*PHercParis4, set-aside part, same ink model on both. Three places where the letters are clear, chosen by us. The model was trained on this scroll.*

At the same labelled points of the set-aside parts, our sheets give a mean ink AUC of 0.92 and the published meshes 0.96. 17 of 22 comparisons are within 0.05, the worst is 0.16 lower, and 21 % of the labelled papyrus got no sheet.

**It can lose the very place with the writing.** At the published letters of PHerc0306B (slices 9216 to 9921) the prediction has 97 % of the points and our sheets have 51 %. The line that can be read on the published mesh cannot be read on ours.

![One block with the reference, sheets, the track graph and GrowPatch](bench/img/1447-1_cut.jpg)

*A block of PHerc1447, a scroll that none of the tools was tuned for. From the left: published reference, sheets, track graph (dense), GrowPatch. The two blocks where our purity is worst are shown in [bench/](bench/README.md#pictures).*

### Slabs across a scroll and whole scans

Every x and y of the slices given, sheets of 0.1 cm² or more. Purity is given twice: against the published windings where they agree with each other, and against all of them.

| scroll, slices | seen while tuning | all sheets | sheets of 4 cm² or more | largest | purity: where the reference agrees with itself, against all of it | mixed sheets | area judged |
|---|---|---|---|---|---|---|---|
| PHerc0139, 3456 to 4608 | **yes, the best case** | 493 cm² in 534 | 225 cm² in 27 | 28.4 cm² | **96.0 %**, 88.2 % | 43 of 110 | 136 cm² (28 %) |
| PHerc0139, 1728 to 2880 | no | 293 cm² in 517 | 16 cm² in 3 | 6.3 cm² | **91.5 %**, 86.6 % | 83 of 132 | 56 cm² (19 %) |
| PHerc0139, 7488 to 8640 | no | 477 cm² in 808 | 66 cm² in 8 | 12.3 cm² | **90.7 %**, 83.0 % | 57 of 115 | 56 cm² (12 %) |
| PHerc0343P, **the whole scan**, a fragment | no | 94 cm² in 198 | none | 2.4 cm² | **97.7 %**, 96.4 % | 6 of 37 | 15 cm² (16 %) |
| PHerc0175A, **the whole scroll in six slabs** | no | 5,072 cm² in 10,116 | 155 sheets | 19.0 cm² | no reference | - | - |
| PHercMAN5, **the whole scroll** | no | 403 cm² in 999 | 71 cm² in 12 | 9.5 cm² | no reference | - | - |
| PHerc0826, 8064 to 10368 | yes, by eye | 353 cm² in 1232 | none | 2.9 cm² | no reference | - | - |
| PHerc0813, 12096 to 13248 | yes, by eye | 317 cm² in 1094 | 14 cm² in 3 | 5.7 cm² | no reference | - | - |

The first PHerc0139 row is the **best case**: the program was tuned on it. The other two slabs of that scroll were chosen after the program was finished, one by a second AI agent that reviewed it and one by lot, and they are clearly worse: about 91 % purity instead of
96 %, and about half or more of the judged sheets mixed instead of 39 %. Of the largest sheet of the last slab (12.3 cm²) only 0.6 cm² could be judged, and less than half of that lies on one winding.
A sheet counts as mixed when 5 % of its judged area is on another winding. Half of the mixed sheets have about 80 % or more of it on one winding; in the three slabs, one in four to one in seven has less than 60 %.

PHerc0175A: 12,748 slices of 8.64 µm in slabs of 2,304 (the last has 1,228). 1,014 sheets have 1 cm² or more. No sheet crosses from one slab to the next. A small part is not papyrus: in the last slab two sheets of 18 cm² each lie in the empty space around the scan.

PHerc0826 and PHerc0813 are crushed and have no published segments, so **their purity is not known**. The checks there are the look of the layers in the CT and the
axis, which the program finds by itself. In PHerc0813 it lies 19 to 102 voxels (0.2 to 1 mm) from the hand-made umbilicus. In PHerc0826 it lies 484 to 728 voxels (5 to 7 mm)
from it, in a core that is pressed flat. In both, the two possible senses of the spiral explain the evidence equally well (less than 0.1 % apart), so the
**handedness is not settled there**, and the winding numbers may run the other way.

Commands (URLs are the `surface-m7` folders of the bucket above):

```bash
python sheets.py $M7_0139 out/0139  --z 3456:4608        # tuned here
python sheets.py $M7_0139 out/0139a --z 1728:2880
python sheets.py $M7_0139 out/0139b --z 7488:8640
python sheets.py $URL/PHerc0826/representations/predictions/surfaces/20250821151701-surface-20260413222639-surface-m7-L0-th0.2.zarr out/0826 --z 8064:10368
python sheets.py $URL/PHerc0813/representations/predictions/surfaces/20250821151723-surface-20260413222639-surface-m7-L0-th0.2.zarr out/0813 --z 12096:13248
python sheets.py $URL/PHerc0343P/representations/predictions/surfaces/20260304131111-surface-20260413222639-surface-m7-L2-th0.2.zarr out/0343P        # the whole scan
python sheets.py $URL/PHercMAN5/representations/predictions/surfaces/20260311104824-surface-20260413222639-surface-m7-L2-th0.2.zarr out/MAN5          # the whole scroll
python bench/strip.py PHerc0139 out/0139b/sheets --z 7488:8640      # the purity columns
```

### The best case

![The largest sheet of the run, in the scroll and opened](img/opened_0139.jpg)

*The largest sheet of the tuning slab, still rolled (red) and opened: 28.4 cm², 27 cm along the papyrus. Nobody drew, clicked or corrected anything. Where published
windings exist and can be trusted (13.1 of its 28.4 cm²), 99.7 % of it follows them. It is purer than most.*

### Slabs it had not seen

![Slices of two slabs that the program had not seen](img/unseen_0139.jpg)

*PHerc0139, slice 2300 (above) and slice 8064 (below). Every sheet in its own colour, on the CT. Papyrus without colour got no sheet of 0.1 cm² or more: at the right and the bottom of the first slice, and in two pressed places beside the core of the second.*

![Where the sheets err](bench/img/strip_sheet.jpg)

*Two places where our sheet (red) leaves its layer. There are also places where the published mesh is the one that errs, see [bench/](bench/README.md#strips-and-whole-scans). How much of the missing purity is whose is not measured.*

In the white box of the second slice the prediction itself is broken: it draws pieces across the layers. Of the predicted area in 200 slices of that place, 29 % ends in a sheet of 0.1 cm² or more. In the rest of the slab it is 74 %.

### A whole scroll

![A slice of PHercMAN5 with every sheet in its own colour](img/section_MAN5.jpg)

*PHercMAN5, slice 4000 of 7910, from a run over the whole scroll. It has no published segments, so the purity is not known. Not every line is papyrus: the prediction also marks the skin of the mud and the walls of some holes (the orange ring at the upper left), and sheets cannot tell the difference.*

### Time and memory

2 threads, download included, while other work kept the four cores busy:

| | time | of the processor | read | peak memory | |
|---|---|---|---|---|---|
| PHerc0139, 3456 to 4608 | 46 min | 29 min | 1.0 GB | 1.8 GB | killed and resumed four times |
| PHerc0139, 7488 to 8640 | 63 min | 38 min | 1.4 GB | 1.6 GB | 7 starts |
| PHerc0813, 12096 to 13248, crushed | 47 min | not kept | 2.1 GB | 2.0 GB | |
| PHerc0343P, whole scan (5179 x 3289 x 3289) | 46 min | 30 min | 0.6 GB | 1.7 GB | 6 starts |
| PHercMAN5, whole scroll (7910 x 4374 x 4374) | 90 min | 71 min | 2.0 GB | 1.9 GB | 10 starts |
| PHerc0175A, six slabs, on a desktop (Ryzen 7 5700X) | 4.2 h | 9.9 h | not kept | 3.1 GB | other work ran in between |

- **Memory by threads**, on a block of 1024³ voxels (0139-t1): 0.54 GB with 1 thread, 0.81 with 2, 1.35 with 4. A slab across a scroll takes more, see the table; with 4 threads we measured only blocks.
- The time grows in proportion to the volume that holds papyrus. The solve keeps a few numbers for every piece of the scroll. We tested that part with 16,128 slices (31 million pieces, the PHerc0826 slab stacked seven times, with ready winding numbers): 1.3 GB.
- `out/cost.json` adds up all starts of a run (seconds, processor seconds, bytes read, peak memory, `starts`), also the ones that were killed.

## Output

```
out/sheets/s00000/{x,y,z}.tif, meta.json   tifxyz, grid step 10 voxels of the prediction
out/sheets/s00000/confidence.tif           0 to 1 per grid point: share of the evidence around it that agrees with the answer
out/index.csv, out/index.json              one row per sheet, roughly largest first
```

`index.json` has for every sheet its area in cm², mean confidence, winding number, box, stretch of the flattening, and the sheets
directly `outside` and `inside` it, each with the overlap in cm² and the share of votes that agree on the order. Rows of the grid run
up the scroll and columns run around it; the normal points away from the axis, as in the published segments.

**Coordinates.** Some predictions were made on a smaller copy of the volume: `m7-L2` in the name means that one voxel of the prediction is 4 voxels of the volume. The sheets are written in voxels of the **full volume (level 0)**, which is what VC3D and the official
command line tools expect; `--coords prediction` gives voxels of the prediction instead. `meta.json` and `index.json` say which volume, which level, the voxel size and which of the two was written. With an `L0` prediction both are the same.

Checked on PHerc0343P, whose prediction is `L2`: the official renderer reads a sheet as it is, against the full volume, and shows its fibres.

```bash
vc_render_tifxyz -v $URL/PHerc0343P/volumes/20260304131111-2.215um-0.4m-111keV-masked.zarr -s out/0343P/sheets/s00000 -g 2 --scale 1 --strict-scale --tif-output s00000
```

![A sheet of PHerc0343P, drawn by the official renderer](img/render_0343P.jpg)

*The largest sheet of the whole PHerc0343P scan (2.4 cm²), drawn by `vc_render_tifxyz`. Black stripes are gaps of the papyrus; holes with straight edges are places where the sheet has no grid.*

In VC3D, open a project on the volume named in `meta.json` and import `out/sheets` as surfaces with a scale of 1. We follow its documentation here: VC3D itself was not opened with these files.

**If the core of the scroll is outside the box,** the program says so, looks for the axis outside and puts it at least 150 voxels away. The sheets are cut as usual, but which way the winding numbers run cannot be seen from there:
`handedness` is null and `axis_from` is "outside the box". Give the axis with `--umbilicus` if you know it. On boxes cut from the tuning slab the test was right every time (21 that hold the core at least 200 voxels from their rim, 171 that do not hold it). It is not always right elsewhere:
on the PHercParis4 block P4-axis the core is inside and the program puts it outside (its sheets are fine there, 99.4 % pure with 90 % of the reference covered; with the published axis 99.4 % and 91 %).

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
   place per 400 slices. It works on crushed scrolls, where the middle of the outline is not the core. If the papyrus around the best place does not turn its back on it from every side, the core is taken to be outside the box, at the distance that the
   bend of the sheets gives. `--umbilicus` gives an axis by hand.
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

## How it differs from other tools

- **[ThaumatoAnakalyptor](https://github.com/ScrollPrize/villa/tree/main/deprecated/thaumato-anakalyptor)** also cuts a scroll into pieces and solves for their winding numbers on a graph. It makes its own surface points from the CT. Its README asks for an RTX 4090 with 24 GB, 196 GB of memory, 32 threads and an umbilicus drawn by hand, and
  its folder in the official repository is now under `deprecated/`. sheets starts from the published prediction, finds the axis itself and needs about 2 GB and no GPU. It leaves a sheet cut where the evidence is unsure and does not stitch the scroll into one surface.
- **The official [spiral fit](https://github.com/ScrollPrize/villa/tree/main/spiral-fitting)** bends one spiral until it passes through patches, points, fibres and tracks, so it gives one continuous surface, also where nothing is seen. It needs those inputs and an umbilicus. sheets comes one step earlier: its sheets could be such patches. We did not
  try that.
- **The official track graph and GrowPatch** do the same job as sheets, and the table above compares them.

Neither ThaumatoAnakalyptor nor the spiral fit was run here, so this is what their documentation says and not a measured comparison.

## Limits

- It separates what the prediction shows. Where the model fused two layers or left a hole, the sheet ends.
- In pressed places it leaves large areas without a sheet, and its sheets there slip to the neighbour more often (see the unseen slabs).
- It needs room. In cubes of 384 voxels it covered 58 % of the reference, and once nothing; GrowPatch covers more there if small pieces count. Give it 640 voxels or more.
- Where the prediction marks something in the empty space around the scan, it makes sheets of that too.
- The prediction decides where the surface lies in the papyrus; use `restack/` or `snap/` to move it onto the ink.
- Winding numbers count from an arbitrary zero and may differ by a constant between parts of a scroll that nothing connects.
- The winding sense is decided anew in every run and can disagree between slabs of one scroll. In a box without the axis, and in some crushed scrolls, it cannot be told from the data at all. The winding numbers may then run the other way. If you know the sense, `--set spin=1` or `--set spin=-1` fixes it.

## Pictures

```bash
python view.py out/0139 4000 cut.png                                          # quick look: a slice, every sheet in a colour
python figures.py section out/0139 CT_ZARR 4000 section.jpg --zoom 1900:2660 1500:2500      # the pictures above; needs Pillow
python figures.py opened out/0139 CT_ZARR s00000 opened.jpg
```

`CT_ZARR` is the volume that `index.json` names.

## Tests

`python tests/test_sheets.py` makes a small scroll with a known answer (one spiral with holes and with lumps that glue turns together) and checks that no sheet
changes turn, that 1 and 4 threads give the same bytes, that a run killed twice ends with the same bytes and the summed cost, that a box without the core is noticed, and that a prediction of level 2 gives coordinates of level 0. On the PHerc0139 tuning block, 1, 2 and 4 threads
gave the same bytes.

## Licence

The program is MIT. **The sheets and the pictures are not:** the scans and the surface predictions are Vesuvius Challenge open data, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), not for commercial use, and what sheets makes from them stays under those terms.
If you pass sheets on, name the Vesuvius Challenge, say that this program made them from its prediction, and keep the licence.
