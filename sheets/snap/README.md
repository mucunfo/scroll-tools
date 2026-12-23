# sheet-snap: seat a sheet on the papyrus

A surface that comes out of a prediction rides the papyrus only roughly. It cuts straight across folds and hangs in air there, and
the layers rendered from it show dark bands instead of fibres. This tool moves every point of a `tifxyz` sheet along its normal
onto the writing face it can see in the CT, fold by fold, and says how sure it is of each point. Where it finds no papyrus it
leaves a hole.

```bash
pip install numpy tifffile numcodecs        # plus g++; the C++ kernel builds itself on the first run (without g++ it runs in numpy)
python snap.py SHEET.tifxyz VOLUME.zarr OUT.tifxyz
```

`VOLUME.zarr` is the OME-Zarr of the CT: a folder, an `https://` address or `s3://`. Only the chunks around the sheet are read, at the
level closest to 9.4 µm. No GPU, no annotation, no neighbouring sheets needed.

![before, above; after, below](docs/before_after.jpg)

*Two sheets of PHerc0139 cut from the published surface prediction, 1 cm² each. Above: as they came. Below: after the snap, same
sampling, same grey scale. Black specks below are the holes it declared. The cube they come from contains a tuning block, so this is an
illustration, not a result.*

![cross-sections](docs/sections.jpg)

*The first sheet across the CT, at the four places (one per quarter of its height) where it moved most. Red: before. Green: after.*

## Output

| file | what |
|---|---|
| `x.tif y.tif z.tif`, `meta.json` | the sheet, step about 31 µm, in the coordinates of the input. Holes are -1. It lies 12 µm inside the face, in the middle of the writing layer (`--depth-um`) |
| `confidence.tif` | 0 to 255: how likely the point is within 19 µm of the writing layer. Fitted on hand-guided fibres; see below |
| `shift_um.tif` | how far each point moved, positive into the papyrus |
| `meta.json`, key `snap` | share kept, share in air before and after, median move, time |

`--hole 0` keeps every point and only marks it. `--hole 0.65` keeps fewer, better ones. `--reach-um` is the farthest move (113 µm).
`--sheet-level 2` if the input is written in voxels of level 2. The other options: `python snap.py --help`.

## What was measured

20 random cubes of 512 voxels (4.0 to 4.9 mm a side) from 7 scrolls, drawn where there is published data and measured with
frozen parameters. 17 were drawn before any tuning; the 3 of PHerc0172 during it, unopened until the freeze. In each cell: before → **after** (in brackets: the official snap, `snap_to_paper` of `villa/lasagna/offset_ct_snap.py`, default parameters, same vertices, same 9.4 µm scan).
The mean is over all blocks, the bad ones too.

**Sheets cut from the published m7 surface prediction** (PHerc0172 has no such prediction):

| scroll | blocks, cm² | in air | kept | on another sheet | writing layer within 19 µm |
|---|---|---|---|---|---|
| PHerc0139 | 4, 6.6 | 27.3 % → **11.7 %** (11.7 %) | 90 % (81 %) | 5 → **11** (323) of 59,577 | 46 % → **58 %** (62 %) |
| PHerc0500P2 | 2, 3.0 | 41.6 % → **21.7 %** (20.3 %) | 82 % (80 %) | 1 → **1** (133) of 15,176 | - |
| PHerc0814 | 2, 3.0 | 31.6 % → **14.4 %** (11.3 %) | 85 % (77 %) | 0 → **0** (16) of 32,659 | - |
| PHerc1447 | 2, 3.6 | 18.5 % → **8.3 %** (4.9 %) | 90 % (80 %) | 0 → **0** (2) of 7,355 | - |
| PHerc1451 | 3, 6.5 | 32.5 % → **14.3 %** (13.8 %) | 77 % (85 %) | - | 42 % → **53 %** (52 %) |
| PHercParis4 | 4, 5.8 | 18.7 % → **9.3 %** (9.0 %) | 87 % (76 %) | 8 → **1** (150) of 49,556 | 42 % → **46 %** (28 %) |
| **all** | 17, 28.5 | 27.4 % → **12.5 %** (11.5 %) | 85 % (80 %) | 14 → **13** (624) of 164,323 | 43 % → **53 %** (52 %) |

**Published meshes as input:**

| scroll | blocks, cm² | in air | kept | on another sheet | writing layer within 19 µm |
|---|---|---|---|---|---|
| PHerc0139 | 4, 7.7 | 34.6 % → **12.6 %** (11.5 %) | 82 % (77 %) | 0 → **0** (633) of 90,677 | 59 % → **64 %** (63 %) |
| PHerc0172 | 3, 4.5 | 48.6 % → **13.1 %** (6.9 %) | 73 % (78 %) | 0 → **2** (1108) of 80,679 | - |
| PHerc0500P2 | 2, 4.3 | 45.4 % → **22.1 %** (18.0 %) | 76 % (77 %) | 0 → **0** (389) of 33,941 | - |
| PHerc0814 | 2, 6.0 | 32.6 % → **12.6 %** (9.1 %) | 82 % (24 %) | 0 → **0** (34) of 104,265 | - |
| PHerc1447 | 2, 1.5 | 38.5 % → **10.6 %** (7.6 %) | 75 % (77 %) | 0 → **0** (2) of 23,666 | - |
| PHercParis4 | 4, 2.9 | 23.6 % → **8.1 %** (9.2 %) | 86 % (78 %) | 0 → **0** (111) of 42,781 | 65 % → **74 %** (53 %) |
| **all** | 17, 26.9 | 38.0 % → **13.5 %** (10.7 %) | 79 % (66 %) | 0 → **2** (2277) of 376,009 | 57 % → **65 %** (57 %) |

- *In air*: the 28 µm just inside the point are darker than papyrus. Share of the points that are delivered. If no hole is allowed
  (`--hole 0`) it is 18.7 % for the m7 sheets and 24.3 % for the meshes, so a little over half of the gain is points put right and the rest is holes.
- *On another sheet*: within 33 µm of the published mesh of another winding and far from its own, where the mesh can be trusted
  (it rides papyrus, no other sheet within 75 µm). One point in four is judged. PHerc1451 has no published mesh in these blocks.
- *Writing layer*: hand-guided horizontal fibres traced on the 2.4 µm scans, 28 pieces in 11 cubes, 4,727 points. A hole counts as a miss.

**Not better, or worse:**

- The distance to the point's own published mesh did not improve: median 11 → 13 µm for the m7 sheets. Those meshes are smooth and hang in
  air at 38 % of their points, so a sheet that follows a fold moves away from them. They cannot reward this tool, only catch it.
- The loose count went up: points nearer to another winding's mesh than to their own by 9 µm, 78 → 161 of 164,323 trusted, 487 → 1,110 of all
  (official: 1,717 and 7,104). We looked at the five largest clusters of PHercParis4 in the CT, one slice each: in four the sheet stays on the
  papyrus it was on, midway between two meshes; the fifth is too compressed to tell.
- By scroll, "on another sheet" rose in PHerc0139 (5 → 11) and PHerc0172 (0 → 2). It is not zero.
- The gain on fibres is smaller than on the tuning blocks (71 % → 89 % in those of PHerc0139), and 4 of the 14 cases with fibres (a cube and a kind of input) got worse.
- Points that start more than 47 µm from the fibre are not rescued (12 % before, 12 % after).

**The official snap at 2.4 µm**, the resolution it was made for, on 8 windows of 1.1 x 1.1 mm with fibres (PHercParis4 and PHerc1451; ours
still reads 9.6 µm, 1/64 of the voxels). Too few to rank them on wrong sheets:

| | kept | in air | writing layer within 19 µm |
|---|---|---|---|
| before | 100 % | 31.3 % | 52 % |
| official snap, 2.4 µm | 92 % | 24.5 % | 59 % |
| this tool, 9.6 µm | 85 % | **11.8 %** | 59 % |

Only the core of the official tool was run; `snap_offset_surface.py` adds steps that need a second, already fitted surface.

**Confidence.** On the test fibres, 65 % of the points it kept were within 19 µm of the writing layer, and 18 % of the points it made holes.

**Time.** 3.9 cm² of PHerc0139 over https: 59 s with 2 threads on a busy machine, of which 49 s were the download (1.9 GB). 8.6 s of CPU, 1.5 GB of memory.

## How it works

1. The CT is sampled along the normals of the sheet, which gives a small volume where the sheet is flat.
2. In it, every depth of every point gets a score: papyrus on the inner side, air on the outer side. Which side is which is read
   from the sheet itself (the prediction rides the writing face, so there is papyrus on one side only).
3. One depth per point is chosen for the whole sheet together (sequential tree-reweighted message passing): high score, and
   neighbours at similar depths. A fold is followed because its whole slope scores well; a stray fibre is not.
4. Three rules keep it on its own winding. Moves over 19 µm cost more the longer they are. Passing over another face of papyrus
   costs more than any score can win. And a point that did pass over one, even a faint one, becomes a hole.
5. The confidence is a logistic function of the score and of the margin over the best different answer, there and nearby.

The parameters were set on 8 blocks of PHerc0139, PHercParis4 and PHerc1451 and frozen before any test block was opened.
Every length is in micrometres inside, so they hold for other voxel sizes; the scans tested were 7.9 to 9.6 µm.

## Where it fails

- **Compressed regions**, where windings touch and there is no air between them: there is no face to find. It should become a hole; now
  and then it settles on the wrong layer.
- **Dim scans.** PHerc1451 loses 23 % of its points to holes, and PHerc0500P2 still has 22 % in air.
- **Delaminated sheets.** When the writing layer has come off its support there are two faces. The tool prefers the outer one, by a small
  margin, and is sometimes wrong.
- **A sheet that is already on the wrong winding stays there.** The tool seats it; it does not check the winding. Same for a sheet that
  crosses from one winding to another.
- **It needs a start within about 5 voxels.** Farther than that it seldom gets back.
- **The scan must be uint8 with dark air.** Which side is the writing face is decided once per sheet, from the sheet itself. An input
  that runs through the middle of the papyrus could be flipped: check that `shift_um` is small.

## Reproduce

```bash
python -m unittest discover -s tests                 # synthetic checks: folds, holes, orientation, numpy kernel = C++ kernel, command line
python bench/run.py BLOCK... --fibres ...            # every method on every block; raw counts to a JSON
python bench/table.py bench/results.json             # the tables above, from the raw counts in this folder
```

`bench/ruler.py` states both rulers in full, `bench/blocks.json` the blocks (drawn at random before tuning) and `bench/results.json` every
count. The official snap comes from a checkout of `ScrollPrize/villa` (`VILLA=/path/to/villa`).

MIT licence. The scans, surface predictions, meshes and fibre lines belong to the Vesuvius Challenge open data and keep their own terms.
