# sheets: papyrus from a surface prediction, separated into sheets, on a CPU

One command reads the published surface prediction of a scroll (`surface-m7`) and writes the papyrus as separate sheets, one
`tifxyz` folder each, with an index: area, confidence, winding number, and which sheet lies on which. It works on a block, on a slab through the scroll or on a whole scan.
No GPU, no annotation, no seed points.

![The same place on the published mesh, on sheets, on the official track graph and on the official GrowPatch: fibres and cut, two scrolls](img/same_place.jpg)

*The same 5 mm of papyrus in two scrolls, on two blocks drawn by lot. Above: the fibres on the surface that each program made. Black: no patch of 0.1 cm² or more there. Below: a cut through the scroll; white is the sheet shown above, every other patch has its own colour.
The place was picked from the published mesh alone, where it is most complete. The published sheets of PHerc0814 were grown automatically. Commands: [bench/](bench/README.md#pictures).*

**Ready to open:** 450 sheets, 656 cm², of PHerc0139, PHercMAN5 and PHerc0343P are in [`ready/`](ready) (CC BY-NC 4.0).

## Use it

```bash
pip install numpy numcodecs urllib3      # plus g++ and zlib; the C++ part builds itself on the first run
URL=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com
M7_0139=$URL/PHerc0139/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr

python sheets.py $M7_0139 out/first --z 3456:4032 --y 2880:4032 --x 2304:3456      # 57 sheets, 24.7 cm2, in 0.5 to 1.5 minutes
```

- **Input:** the prediction, over https or from a local folder. `--z 3456:4608` takes a slab of the scroll; without `--z`, `--y` and `--x` it takes the whole scan. `--threads`, `--min-area`, `--step` and the rest: `python sheets.py --help`.
- **Stop it whenever you like.** The same command goes on from the last finished block. The files are identical with 1, 2 or 4 threads, and after a run that was killed.

## Results

*Purity* is the share of a sheet that stays on one winding. It can be checked only where published meshes exist: 19 % of our area on the nine blocks. *Covered* is the share of those meshes that got a sheet. Sheets of 0.1 cm² or more count. The official tools were stopped at about 440 processor seconds; the track graph was still gaining.

| | covered: mean, worst block | purity: mean, worst block | mixed patches | processor time |
|---|---|---|---|---|
| *Nine blocks of 1024³ voxels (about 1 cm) from seven scrolls, drawn by lot, rules frozen before any method ran* | | | | |
| **sheets** | **68 %**, 43 % | 97.4 %, 91.0 % | 35 of 220 | 63 s |
| official track graph (`grow_track_graph.py`), tracks twice as dense | 45 %, 15 % | 96.8 %, 90.8 % | 84 of 417 | 471 s |
| official GrowPatch (`vc_grow_seg_from_seed`) | 13 %, 2 % | 88.4 %, 59.0 % | 29 of 88 | 513 s |
| *14 blocks of three scrolls, [set aside](../docs/HELDOUT.md) before we wrote any code, opened once* | | | | |
| **sheets** | **81 %**, 62 % | 99.2 %, 97.3 % | 38 of 474 | 46 s |
| official track graph, tracks twice as dense | 57 %, 35 % | 98.4 %, 96.4 % | 68 of 879 | 451 s |
| official GrowPatch | 31 %, 8 % | 94.9 %, 73.7 % | 74 of 305 | 494 s |

**Where it does not win**

- **Purity is a draw with the track graph**, and larger sheets are less pure: in patches of 0.5 cm² or more it is 94.7 % on average, and 21 of 67 are mixed.
- It covers more than both rivals on every one of the nine blocks and on 13 of the 14; on the other one it covers less than both.
- **On PHerc0841 it fails:** 6 of 11 judged sheets are mixed, against 1 of 15 for the track graph.
- The published patches of ATLAS-30K are purer (99.1 % against 93.5 % on four blocks) and cover less (23 % against 83 %).

Every block, the rivals' settings, one [correction](bench/README.md#correction-of-24-december-2026) and the command behind each table: [bench/](bench/README.md).

### Can the sheets be read?

![The same letters on a traced sheet, on the published mesh and in the published label](../docs/heldout_letters_PHercParis4.jpg)

*PHercParis4, set-aside part, same ink model on both. Two places where the letters are clear, chosen by us. The model was trained on this scroll.*

Where a sheet exists, 79 % of the labelled papyrus of the set-aside parts, the mean ink AUC at the same points is 0.92 on our sheets and 0.96 on the published meshes. 17 of 22 comparisons are within 0.05, the worst is 0.16 lower.

**It can lose the very place with the writing.** At the published letters of PHerc0306B (slices 9216 to 9921) the prediction has 97 % of the points and our sheets have 51 %. The line that can be read on the published mesh cannot be read on ours.

### Slabs and whole scans

| scroll, slices | area | sheets of 1 cm² or more | largest | purity | mixed sheets | area judged |
|---|---|---|---|---|---|---|
| PHerc0139, 3456 to 4608, **tuned here** | 493 cm² | 100 | 28.4 cm² | 96.0 % | 43 of 110 | 28 % |
| PHerc0139, 1728 to 2880, not seen before | 293 cm² | 81 | 6.3 cm² | **91.5 %** | 83 of 132 | 19 % |
| PHerc0139, 7488 to 8640, not seen before | 477 cm² | 119 | 12.3 cm² | **90.7 %** | 57 of 115 | 12 % |
| PHerc0343P, the whole scan of a fragment | 94 cm² | 25 | 2.4 cm² | 97.7 % | 6 of 37 | 16 % |
| PHercMAN5, the whole scroll | 403 cm² | 64 | 9.5 cm² | not known | - | - |
| PHerc0175A, the whole scroll, 11 cm, in six slabs | 5,072 cm² | 1,014 | 19.0 cm² | not known | - | - |

PHerc0175A took 4.2 hours and 3.1 GB of memory on a desktop computer. No sheet crosses from one slab to the next, most of its 10,116 sheets are small, and two of the largest, 18 cm² each, are not papyrus: they lie in the empty space around the scan.
Two crushed scrolls, the pictures, the places where the sheets err, time and memory: [bench/SLABS.md](bench/SLABS.md).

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

### Open the sheets in VC3D

![VC3D with 245 sheets of PHercMAN5: the largest drawn from the scan on the left, the lines of all sheets on two slices on the right](img/vc3d.jpg)

*245 sheets of a block of PHercMAN5 (`--z 3456:4608 --y 1152:3456 --x 1152:3456`, less than two minutes on 3 threads) in VC3D 54e1f07 of 25 December 2026. Left: the largest, 2.6 cm², drawn from the public 2.4 µm scan. Right: slices XY and YZ at the blue circle, each sheet a line (the thin straight one at the rim is a published mesh). Lines thickened in* Viewer Controls.

The steps are in the [main README](../README.md#open-the-results-in-vc3d): a project on the volume named in `meta.json`, then import `out/sheets` as tifxyz surfaces with a scale of 1. All 245 came in, and VC3D measures the same area (2.58 cm² for the largest, 2.56 here). The 28 sheets of a block of PHerc0343P, on its 2.2 µm scan, came in too: each is drawn from the papyrus, and the line of the largest follows its layer on both slices.
Press *New* for the UUID namespace at every import: the names `s00000`, `s00001` ... come back in every run. Sheets written before 25 December 2026 are refused; the same command on the same folder writes them again in seconds, if its `work` folder is still there (`--clean` removes it; then it solves again).

## Limits

- It separates what the prediction shows. Where the model fused two layers or left a hole, the sheet ends. The prediction also decides where the surface lies in the papyrus; use `restack/` or `snap/` to move it onto the ink.
- In pressed places it leaves large areas without a sheet, and its sheets there slip to the neighbour more often.
- It needs room. In cubes of 384 voxels it covered 58 % of the reference, and once nothing; GrowPatch covers more there if small pieces count. Give it 640 voxels or more.
- Where the prediction marks something in the empty space around the scan, it makes sheets of that too.
- Winding numbers count from an arbitrary zero and may differ by a constant between parts of a scroll that nothing connects. The winding sense is decided anew in every run and can disagree between slabs of one scroll. If you know it, `--set spin=1` or `--set spin=-1` fixes it.
- If the core of the scroll is outside the box, the program says so, looks for the axis outside and leaves `handedness` null, because it cannot be seen from there. The sheets are cut as usual. `--umbilicus` gives the axis if you know it. The test for this can err: on the PHercParis4 block P4-axis the core is inside and the program puts it outside (its sheets are fine there).

How it works, and how it differs from ThaumatoAnakalyptor and the spiral fit: [METHOD.md](METHOD.md).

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
