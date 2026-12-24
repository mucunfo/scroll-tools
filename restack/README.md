# restack: put every turn of a finished spiral fit on its own sheet of papyrus

A spiral fit gives the whole scroll at once, but in places its turns slide off the papyrus: they cut across sheets, or ride on the sheet
of the turn next door. Moving each point to the nearest predicted sheet does not repair that, because the nearest sheet is often the wrong
one. restack first decides **which turn every piece of papyrus belongs to**, for the full cross-section at once, and only then moves the mesh.

```bash
pip install numpy scipy numcodecs tifffile imagecodecs      # plus make and g++; the C++ part builds itself on the first run
python restack.py --fit FIT --pred SURFACE_PREDICTION.zarr --out OUT --z 4480 4864
```

- **In:** a folder of `tifxyz` (one per 360-degree turn, or the whole spiral in one grid plus `--umbilicus`) and the published surface
  prediction (`surface-m7`), from disk, `https://` or `s3://`.
- **Out:** the same `tifxyz` layout, repaired; a confidence map; a map and a table of what changed turn.
- CPU only, two threads, 1.1 GB of memory on PHerc0814, 1.5 GB on PHerc0841, 3.4 GB on the much larger PHercParis4 on the bands below. No training, no annotation. After a stop, `--work DIR` goes on from the finished blocks.

![PHercParis4, before and after](docs/PHercParis4.png)

*PHercParis4 in the window of median gain, not the best one. Top: one colour per turn. Bottom: the turn that moved most, flattened. The dark
patches and broken fibres of the fit are places where it leaves its sheet; the point-by-point snap adds jumps between sheets.*

## Results

Three scrolls, one band of 384 slices (3.6 mm) of the full cross-section each, options frozen before scoring. The ruler is hard: a point of
a published segment counts only if the mesh passes within 3 voxels (29 µm) of it **on the one turn its whole segment follows**; every point
stays in the denominator. *Chance* is the same score after pushing each segment 0 to 40 voxels away.

| scroll (slices) | | on its own turn | chance | on any turn | right before, still right | turns closer than 3 voxels |
|---|---|---|---|---|---|---|
| PHercParis4 (16640 to 17024) | spiral fit as published | 71.4% | 27.0% | 71.7% | | 7.0% |
| | snap | 80.1% | 26.1% | 81.4% | 97.3% | 12.4% |
| | snap + unstack | 80.0% | 26.4% | 81.6% | 97.2% | 6.8% |
| | restack `--mode local` | 86.2% | 27.3% | 87.2% | 94.9% | 6.2% |
| | **restack** | **86.0%** | 27.3% | 87.2% | 94.5% | 7.4% |
| PHerc0814 (4480 to 4864) | spiral fit as published | 13.3% | 8.4% | 24.3% | | 0.2% |
| | snap | 19.2% | 8.2% | 34.4% | 93.6% | 3.2% |
| | snap + unstack | 19.0% | 8.3% | 34.4% | 95.1% | 0.2% |
| | restack `--mode local` | 22.6% | 9.0% | 38.0% | 79.0% | 0.5% |
| | **restack** | **27.9%** | 10.8% | 37.5% | 76.0% | 1.0% |
| PHerc0841 (13824 to 14208) | spiral fit as published | 13.4% | 10.9% | 43.4% | | 0.0% |
| | snap | 14.5% | 11.1% | 46.4% | 76.0% | 3.3% |
| | snap + unstack | 14.7% | 11.1% | 47.3% | 78.6% | 0.0% |
| | restack `--mode local` | 18.2% | 13.0% | 46.2% | 28.7% | 0.7% |
| | **restack** | **24.4%** | 15.2% | 48.5% | 33.1% | 0.5% |

- Fits: PHercParis4 is the published `spiral-output-generation-19`; PHerc0814 (`b1`) and PHerc0841 are the full-winding meshes of
  [GreenTomato5](https://huggingface.co/datasets/GreenTomato5/herculaneum-winding-meshes).
- Reference points: 945,332 points in 1,655 pieces of the verified patches (PHercParis4); 49,461 points in 54 pieces of 19 published segments (PHerc0814); 13,983 points in 3 published segments (PHerc0841, so read that row with care). On PHercParis4 the verified patches were also an input of the fit, so its "before" is flattered.
- *snap*: every node alone to the nearest predicted sheet, 16 voxels at most, 5 x 5 median. *snap + unstack*: then turns that landed on one
  sheet are pushed apart (our reading of the usual stacking repair). Both in `bench/rivals.py`.
- Resampling the reference pieces, the gain over *snap* is 5.9 points on PHercParis4 (95% interval 3.9 to 8.2) and 8.7 on PHerc0814 (5.3 to 12.7).
- The prediction is the ceiling. It covers 97% of the reference points on PHercParis4, 65% on PHerc0814 and 62% on PHerc0841.
- PHerc0814 was drawn three times, because we changed options after scoring the first two bands. Those two, with the options of their time:
  21.6% -> 58.2% (slices 3712 to 4096) and 21.2% -> 36.3% (1408 to 1792). The table shows the last draw, the one with the lowest score of the three.
- With `--refine 2` (twice the nodes in each direction) the PHerc0814 row goes from 13.7% to 29.2%.

![PHerc0814, before and after](docs/PHerc0814.png)

*PHerc0814, also the median window. The left part of the turn is repaired, by the snap too; on the right restack brought in a dark patch the fit did not have.*

## When not to use it

- **The fit is no better than chance to begin with.** On PHerc0841 the fit scores 13.4% and chance is 10.9%. restack brings it to 24.4%, still
  mostly wrong, and only 33% of the points that were right stay right. All three reference segments ended on another turn than before. Most of
  those points were right by accident: only 4% of the segment points lie in places where the fit really follows the sheet, and a segment pushed to a
  wrong place keeps 28% in the same way. A scroll like this needs a new fit, not a repair.
  Without reference segments, read the first lines of the log: on PHercParis4 the fit rides on 38% of the papyrus and keeps one number along 87% of the long pieces;
  on the two poor fits it was 19 to 22% and 62 to 70%.
- **You trust the fit and cannot lose any of it.** Even on PHercParis4 5% of the points that were right are lost (snap: 3%).
- **Something is tied to the turn numbers** (annotations, ink labels per winding). restack changes them; `turn_shift.tif` and `changes.csv` say where.
- **`--mode local` is not a safe mode.** It changes a turn by one at most and holds places in step with the papyrus, but it keeps no more of what
  was right (95%, 79% and 29%, against 95%, 76% and 33%) and gains less on the two poor fits. On a good fit it is the better
  choice: on PHercParis4 it scores the same and renumbers 10% of the mesh instead of 26%. What it cannot do is protect a poor fit. Only `--skip-z` leaves slices as they were.

## What it does not solve: one numbering for the whole scroll

We wanted 95% agreement between solves that share only part of the papyrus. We did not get there.

| same number given to the same papyrus | PHercParis4 | PHerc0814 |
|---|---|---|
| neighbouring crops of 448 voxels, each solved alone (mean of 11 and 12 pairs) | 77% | 72% |
| lower and upper part of one band | 88% | 59% |
| two sectors of 234 degrees | 97% | 75% |
| next band, solved alone / with the numbers handed over by the band below | not measured | 35% / 59% |

So the tool improves where each turn lies inside a band. It does **not** give a numbering you can follow over a whole scroll, and on a poor fit the numbers
drift from band to band. On PHercParis4 the published relative-winding notes in the band agree with 96.8% of 685 pairs before and 100% after.

## Try it

```bash
bash examples/run_0814.sh        # downloads the fit, the reference and the prediction; repairs the PHerc0814 band above; prints the score before and after
```

It took 13 minutes on two threads of a busy machine (about 500 processor seconds) and 1.1 GB of memory, after the download. It ends with 13.3% before and 27.7%
after; the table (13.3% and 27.9%) was made with the development version of the ruler, which also drops sharply creased nodes of the reference.

A one-grid fit works the same way: the command run on 96 slices of PHercParis4 (16640 to 16736, those rows cut out of the published grid) took 8 minutes and 2.2 GB, went from
71.9% to 84.4%, and left every node outside the band exactly where it was. A whole scroll in one go has not been run.

## Output

| file | what it holds |
|---|---|
| `x.tif y.tif z.tif meta.json` | the repaired mesh, same layout as the input, with more nodes when the step is above 16 voxels (`--refine N` sets it, `--refine 1` keeps the input grid) |
| `confidence.tif` | 0 no mesh; 1 to 255: how often the turn number came back in four re-solves, where the mesh lies on papyrus; at most half where it was interpolated; 38 (0.15) where no papyrus of that turn was found |
| `turn_shift.tif` | how many turns away from the input fit the node now lies; 0 = same turn |
| `state.tif` | 3 on papyrus, 2 interpolated between papyrus of the same turn, 1 carried along by the turns around it |
| `changes.csv` | every region that changed turn: turn, by how many, area in cm², confidence, place in the grid and in the volume |
| `report.json` | time, energy before and after for every band, options |

`--skip-z A B` leaves slices unread and unchanged. `--scale 0.25` is for a fit in 2.4 µm voxels and a 9.6 µm prediction.

## How it works

1. **Pure pieces of papyrus** (`src/sheets.cpp`). The prediction is covered with small discs. Discs that touch and lie in one plane belong together;
   discs that see each other across a gap never do. Merging goes from the surest contact to the weakest and refuses every merge that would put two stacked discs in one piece.
2. **One whole number per piece.** The number is the turn. Relations between pieces say *same turn* (they touch, or are one piece cut by a tile border) or *next turn out*
   (first surface met along the normal; a wide gap may hide a sheet). The angle around the scroll axis is part of every relation, so a piece followed through 360 degrees comes back as the next turn.
   The fit votes too, weakly in general and strongly where it already rides on a sheet and keeps one number along it.
3. **Exact solve** (`src/winding.cpp`). The cost is convex in the differences between numbers, so moving the best set of pieces up or down by one turn is one minimum cut, and when no
   cut helps, the answer is the optimum of that cost. A test compares it with every possible assignment on small random problems.
4. **Moving the mesh.** Each turn moves along its own normals onto the papyrus with its number. Turns keep their order. Where there is no papyrus the mesh follows its neighbours.
5. **Bands.** A taller range is solved in bands of 384 slices that share 128; a band hands its numbers to the next one through the papyrus both have seen.

## Tests and benchmark

`python -m unittest discover -s tests` checks the solver against brute force, that a good fit is left alone, that wrong turns are renumbered, and that bands agree (invented data, to find defects).

`bench/score.py` is the ruler, `bench/fetch_segments.py` gets the reference, `bench/rivals.py` makes the two rivals, `bench/figure.py` draws the pictures. MIT licence.
