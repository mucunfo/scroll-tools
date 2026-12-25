# restack: put every turn of a finished spiral fit back on its own sheet of papyrus

A spiral fit unrolls a whole scroll at once. In places its turns slip: they leave their sheet and run on the one next door, and the letters on that page break.
**restack takes the finished fit, works out which turn every piece of papyrus belongs to, and moves each turn back onto its own sheet.** No training, no annotation, no graphics card.

![The same page of PHercParis4 on the spiral fit, after the point-by-point snap, after restack, and on a mesh traced by people: the letter is broken on the first two and whole on the last two](docs/reading.jpg)

*The same page on four meshes. Top: papyrus fibres. Middle: the ink a published model sees there, with the published label as an orange line. This is the labelled band where the fit is worst, and in it the page of median gain, not the best one.
Bottom row: the typical page, where the fit was already good and nothing changes.*

| | spiral fit | each point to the nearest sheet (*snap*, [our own version](#what-we-compared-with)) | **restack** |
|---|---|---|---|
| **Does the page read better?** 59 pages of three scrolls, ink against published labels, mean AUC | 0.918 | 0.922 | **0.958** |
| **Is the mesh on the right sheet?** The whole published fit of PHerc0814, 82 turns, 1,167 cm², share of 1.3 million reference points on their own turn ([a tuned result](#a-whole-published-fit)) | 20.6% | 33.9% | **46.3%** |

**Where it does not win**

- On most pages nothing changes: 23 of the 59 read better, 2 read worse, 34 stay the same. One band of PHercParis4, the one in the picture, gives most of the gain.
- Without that band the pages still read better than on the fit, but an advantage over the snap is not proven. On the two other scrolls the four pages go both ways.
- Some points that were right end up wrong: 6% to 15% on PHercParis4, 26% on PHerc0814, about half or more on the two other scrolls. A fit no better than chance needs a new fit, not this.

**Ready to download:** the repaired mesh of PHerc0814, 82 turns as `tifxyz`, is `restack-PHerc0814.zip` (111 MB, CC BY-NC 4.0) on the [releases page](https://github.com/mucunfo/scroll-tools/releases).
It is better than the fit, not finished: more than half of the reference points are still off their turn, and the one page we read on this scroll is still far from readable (AUC 0.66 before, 0.73 after, 0.95 on the published segment).

## Use it

```bash
git clone https://github.com/mucunfo/scroll-tools && cd scroll-tools/restack
pip install numpy scipy numcodecs tifffile imagecodecs      # plus make and g++; the C++ part builds itself on the first run
python restack.py --fit FIT --pred SURFACE_PREDICTION.zarr --out OUT --work WORK                  # the whole fit
python restack.py --fit FIT --pred SURFACE_PREDICTION.zarr --out OUT --work WORK --z 4480 4864    # some slices
```

- **In:** a folder of `tifxyz` (one per 360-degree turn, or the whole spiral in one grid plus `--umbilicus`) and the published surface
  prediction (`surface-m7`), from disk, `https://` or `s3://`.
- **Out:** the same `tifxyz` layout, repaired; how stable each decision was; a map and a table of what changed turn. The official renderer, `vc_render_tifxyz`, drew a whole turn of PHerc0814 from it as it is; we have not opened it in the window of VC3D.
- Two threads of a processor. With `--work DIR` a stopped run goes on from the finished blocks and bands. A first run that downloads its own data is under [Try it](#try-it); read [Before you run it](#before-you-run-it) for your own fit.
- **Cost, measured on a shared 4-core machine:** PHerc0814, 384 slices: 12 minutes from nothing, downloads included, 1.7 GB of memory. PHercParis4, 384 slices with its 113,825 columns: 30 minutes once the blocks are read, 3.1 GB. Peak memory depends on the
  cross-section, not on the height. `--work` takes 0.1 GB of disk per band on PHerc0814 and about 0.7 GB on PHercParis4; without it the same space is used inside `--out` until the run ends.

## Does the page read better?

The same pages were rendered on every mesh, read by the same ink model and compared with the published ink labels, on the same points. Mean AUC, 1 = ink and bare papyrus told apart, 0.5 = chance:

| pages | number | spiral fit | snap | **restack** | restack - fit (95%) | restack - snap (95%) | better / worse / same than the fit |
|---|---|---|---|---|---|---|---|
| **all**, 15.1 cm² | 59 | 0.918 | 0.922 | **0.958** | +0.040 (+0.012 to +0.073) | +0.035 (+0.008 to +0.070) | 23 / 2 / 34 |
| where the fit held less than half of the page ¹ | 17 | 0.822 | 0.823 | **0.939** | +0.117 (+0.050 to +0.166) | +0.116 (+0.048 to +0.167) | 14 / 1 / 2 |
| where it held half or more ¹ | 42 | 0.957 | 0.963 | **0.965** | +0.008 (-0.006 to +0.025) | +0.003 (-0.010 to +0.014) | 9 / 1 / 32 |
| all but the band in the picture ¹ | 51 | 0.937 | 0.940 | **0.954** | +0.017 (+0.002 to +0.034) | +0.014 (-0.001 to +0.030) | 16 / 2 / 33 |

¹ We thought of these splits after seeing the scores. They explain the result; the test is the first row.

- The published segments on which the labels were drawn, the ceiling, score 0.972. A second ink model gives the same picture (+0.037 over the fit, +0.032 over the snap).
- The rules were committed before any ink map was made, and every page is reported. The first 45 pages came from bands drawn by lot or with the most labels. The other 14 come from the next two bands where the fit is weakest, chosen on purpose and declared before they were read.
  So **+0.040 is not the gain to expect over a whole scroll**: the median page gains 0.002.
- The ink models were trained on PHercParis4 and PHerc0814. That flatters the level of the AUC on every mesh; only the difference between meshes is a result.

Protocol, every page with its interval, and the command that repeats a band: [bench/INK.md](bench/INK.md).

## Is the mesh on the right sheet?

![PHercParis4, before and after](docs/PHercParis4.png)

*PHercParis4 in the window of median gain, not the best one. Top: one colour per turn. Bottom: the turn that moved most, flattened. The dark
patches and broken fibres of the fit are places where it leaves its sheet; the point-by-point snap adds jumps between sheets.*

The ruler is hard: a point of the reference counts only if the mesh passes within 3 voxels (28 to 29 µm) of it **on the one turn its whole piece
follows**; every point stays in the denominator. *Chance* is the same score after pushing each piece 0 to 40 voxels away. *Gain* is against the fit, with
the 95% interval when whole reference pieces are drawn again.

| scroll | slices | reference | spiral fit | snap | snap + unstack | restack `--mode local` | **restack** | gain of restack | chance, fit / restack | right before, still right: snap / local / restack |
|---|---|---|---|---|---|---|---|---|---|---|
| PHercParis4 | 16640 to 17024 | patches | 75.0% | 82.4% | 82.2% | 86.4% | **86.3%** | +11.3 (8.9 to 13.8) | 26% / 26% | 97% / 94% / 94% |
| PHercParis4 | 5056 to 5248 * | patches | 63.8% | 75.8% | 74.5% | 83.9% | **81.6%** | +17.8 (11.9 to 24.0) | 33% / 32% | 92% / 89% / 85% |
| PHerc0814 | 4480 to 4864 | segments | 13.7% | 20.1% | 20.0% | 22.7% | **28.2%** | +14.6 (10.1 to 19.6) | 8% / 11% | 92% / 81% / 76% |
| PHerc0814 | 1984 to 2368 * | segments | 13.8% | 23.3% | 23.1% | 29.8% | **32.8%** | +18.9 (16.2 to 21.7) | 10% / 12% | 94% / 83% / 79% |
| PHerc0841 | 13824 to 14208 | segments | 13.3% | 14.3% | 14.5% | 18.2% | **24.1%** | +10.9 (10.1 to 11.6) | 11% / 17% | 76% / 28% / 32% |
| PHerc1451 | 1122 to 1506 * | hand fibres | 31.4% | 27.4% | 27.6% | 23.8% | **27.3%** | -4.1 (-14.9 to 6.9) | 15% / 22% | 77% / 48% / 50% |
| PHerc1451 | 2688 to 3072 | hand fibres | 31.8% | 32.0% | 31.9% | 35.2% | **36.9%** | +5.0 (-0.6 to 10.6) | 20% / 24% | 75% / 56% / 53% |
| PHerc1451 | 5952 to 6336 | hand fibres | 27.9% | 32.1% | 32.0% | 32.7% | **32.4%** | +4.6 (1.4 to 7.2) | 21% / 20% | 77% / 64% / 39% |

- **Fits.** PHercParis4 is the published `spiral-output-generation-19`; the others are the full-winding meshes of
  [GreenTomato5](https://huggingface.co/datasets/GreenTomato5/herculaneum-winding-meshes) (PHerc0814 is `b1`).
- **References, and how far to trust them.** *PHercParis4*: verified patches; they were also an input of the fit, so its "before" is flattered.
  *PHerc0814*: published segments, 17 of the 19 grown automatically (`auto_grown`) and one traced automatically (`auto_trace`), so this row measures agreement with another machine, not with people; a few of them disagree even about the direction of the spiral.
  *PHerc0841*: 3 published segments, so read that row with care.
  *PHerc1451*: fibres traced by hand, the only reference here made by people and not used by the fit as far as we know. A hand-traced line wanders around its sheet: only
  51% and 64% (two bands checked) of its points lie within 3 voxels of *any* predicted sheet, and that is the ceiling of its rows. We registered the two scans of this scroll for the purpose (`examples/fetch_1451.py`, residual 5 µm).
- **Against the snap.** restack is ahead on seven of the eight rows. In the eighth, PHerc1451 1122 to 1506, every method ends up behind the untouched fit. On the hand-traced fibres (the three rows of PHerc1451 together, 26,233 points) the fit scores 29.6%, the snap 31.7% and restack 33.8%: +4.2 over the fit (1.0 to 6.9), +2.0 over the snap (-0.2 to 4.9), so there we
  cannot claim to beat it. PHercParis4 has hand-traced fibres too, 7,378 points in 16640 to 17024, also used by the fit: 42.9% before, 43.8% snap, 49.2% restack (+6.3, -2.2 to 13.9).
- The prediction is the ceiling: it covers 97% of the reference points on PHercParis4 (16640), 65% on PHerc0814 and 62% on PHerc0841.
- The slices of the first rows of PHercParis4, PHerc0814 and PHerc0841 were drawn before scoring. PHerc0814 was drawn three times, because we changed options after scoring the first two bands. Options have not changed since;
  the bands marked * were drawn in a separate review, by a second AI agent that had not written the tool and scored them with a ruler of its own (nobody outside this project has checked them). Every row here is a band solved alone.

### What we compared with

- *snap*: every node alone to the nearest predicted sheet, 16 voxels at most, 5 x 5 median. *snap + unstack*: then turns that landed on one sheet are pushed apart. **We wrote both** (`bench/rivals.py`), to have a simple repair that starts from the same fit and the same prediction as restack.
- **Not run here:** the official snap of villa, `snap_to_paper` (`lasagna/offset_ct_snap.py`), and [spiral-winding-audit](https://github.com/TAUIL-Abd-Elilah/spiral-winding-audit), which pulls stacked turns apart. Both place the mesh on the scan, not on the prediction. We do not know how restack compares with them. (The *official snap* in [`sheets/snap/`](../sheets/snap) is `snap_to_paper`, not the snap of this page.)

### What it costs: turns that touch

Share of mesh nodes less than 3 voxels from the next turn (`stacked` in `bench/score.py`). restack leaves more turns touching than the fit had, and fewer than the snap in every row. *snap + unstack* keeps them apart better in most rows:

| scroll | slices | spiral fit | snap | snap + unstack | restack `--mode local` | restack |
|---|---|---|---|---|---|---|
| PHercParis4 | 16640 to 17024 | 7.0% | 13.2% | 7.8% | 6.9% | 7.8% |
| PHercParis4 | 5056 to 5248 | 0.5% | 5.7% | 1.1% | 0.9% | 4.3% |
| PHerc0814 | 4480 to 4864 | 0.3% | 3.1% | 0.4% | 0.7% | 1.8% |
| PHerc0814 | 1984 to 2368 | 0.1% | 4.0% | 0.4% | 0.5% | 0.5% |
| PHerc0841 | 13824 to 14208 | 0.0% | 3.3% | 0.2% | 0.8% | 0.9% |
| PHerc1451 | 1122 to 1506 | 0.2% | 3.3% | 0.4% | 0.9% | 1.3% |
| PHerc1451 | 2688 to 3072 | 0.1% | 3.8% | 0.3% | 0.5% | 0.8% |
| PHerc1451 | 5952 to 6336 | 0.1% | 4.4% | 0.3% | 0.8% | 0.7% |
| PHerc0814 | whole fit, mean of 17 windows | 0.3% | 4.0% | - | 0.9% | 0.9% |

### What it costs: points that were right

Some points that were right end up wrong. How many depends on the slices: **6% to 15% on PHercParis4**, a fifth to two thirds on the poor fits (last column above).
The loss is not even. By distance from the axis, in quarters of the reference points:

| scroll (slices) | distance from the axis | spiral fit | snap | restack `--mode local` | restack | right before, still right: local / restack |
|---|---|---|---|---|---|---|
| PHercParis4 (5056 to 5248) | 0.5 to 6.6 mm | 80.9% | 82.1% | 84.2% | 76.4% | 89% / 81% |
|  | 6.6 to 11.1 mm | 67.0% | 76.9% | 85.8% | 84.9% | 90% / 87% |
|  | 11.1 to 17.8 mm | 66.1% | 75.1% | 78.9% | 78.7% | 87% / 85% |
|  | 17.8 to 30.8 mm | 41.1% | 69.3% | 86.6% | 86.2% | 90% / 90% |
| PHercParis4 (16640 to 17024) | 0.5 to 8.9 mm | 95.2% | 95.8% | 95.8% | 95.7% | 98% / 98% |
|  | 8.9 to 13.9 mm | 80.8% | 87.0% | 91.2% | 91.0% | 96% / 95% |
|  | 13.9 to 21.4 mm | 55.5% | 69.6% | 77.0% | 76.8% | 91% / 90% |
|  | 21.4 to 30.8 mm | 68.5% | 77.4% | 81.5% | 81.7% | 90% / 90% |
| PHerc0814 (4480 to 4864) | 0.0 to 6.2 mm | 9.3% | 19.4% | 21.3% | 24.7% | 71% / 63% |
|  | 6.2 to 7.5 mm | 8.8% | 15.3% | 18.7% | 20.8% | 86% / 72% |
|  | 7.5 to 9.0 mm | 20.7% | 24.9% | 29.7% | 35.5% | 89% / 79% |
|  | 9.0 to 15.7 mm | 15.9% | 20.9% | 20.9% | 31.8% | 74% / 81% |

On PHercParis4 5056 the innermost quarter gets worse, from 80.9% to 76.4%. `--mode local` avoids that (84.2%).

### Stability is not the chance of being right

`stability.tif` says how often a turn number came back when the solve was repeated with half of the evidence. On a good fit a stable place is usually right. On a poor one it is not:

| stability (0 to 1) | PHercParis4 (16640) | PHercParis4 (5056) | PHerc0814 (4480) | PHerc0814 (1984) | PHerc0841 |
|---|---|---|---|---|---|
| 0.00 to 0.20 | 87% right (6% of the points) | 53% right (5% of the points) | 2% right (11% of the points) | 2% right (15% of the points) | 25% right (3% of the points) |
| 0.20 to 0.50 | 58% right (2% of the points) | 67% right (12% of the points) | 11% right (7% of the points) | 20% right (12% of the points) | 27% right (12% of the points) |
| 0.50 to 0.80 | 64% right (3% of the points) | 57% right (5% of the points) | 28% right (9% of the points) | 36% right (5% of the points) | 5% right (2% of the points) |
| 0.80 to 0.95 | 51% right (3% of the points) | 64% right (3% of the points) | 23% right (4% of the points) | 23% right (3% of the points) | 14% right (4% of the points) |
| 0.95 to 1.00 | 89% right (86% of the points) | 88% right (74% of the points) | 34% right (69% of the points) | 42% right (65% of the points) | 25% right (79% of the points) |

We looked for a rule that would turn this into a real confidence, or tell the tool where to leave the fit alone, and did not find one that holds on both scrolls. Among points whose turn number changed, the *old* number was right for 92% and the new one for 67%
in one band of PHercParis4; on PHerc0814 it was 34% and 74%, and nothing we can measure without a reference told the two cases apart. Asking for stronger evidence before a region may change turn made no difference at any threshold;
sending unstable pieces back to the fit gained 1.4 points on PHercParis4 and lost 1.9 on PHerc0814.

## A whole published fit

PHerc0814, everything the published fit covers: slices 896 to 5496, 17 bands, 82 turns, 1,167 cm² of mesh in one run, 1.8 GB of memory. That is a quarter of the height of the scroll, whose papyrus goes on to about slice 19,300.
The solves and the mesh took 71 minutes, with the blocks already read and cut. An earlier run that also did that part took 3.2 hours, on a shared machine.
Against every published segment, 1,305,620 points, scored in windows of 256 slices:

| | spiral fit | snap | restack `--mode local` | restack |
|---|---|---|---|---|
| on its own turn | 20.6% | 33.9% | 42.3% | **46.3%** |
| right before, still right | | 91% | 80% | 74% |

![Turn 72 of PHerc0814, 129 mm wide: flattened on the fit and after restack, and in a slice of the scroll](docs/PHerc0814_turn.jpg)

*Turn 72, chosen because it is the largest of the fit. Top: the scan on the whole turn, before and after. Bottom: the turn in the middle slice, and the place where it moved most. **By eye the two pages look much alike:** both lie on papyrus almost everywhere, and what the
table counts is whether it is the papyrus of that turn. The dark patch in the middle of the fit is gone; some creases at the left are new. No snap here: we did not keep its mesh of the whole fit.*

restack is ahead of the fit in 16 of the 17 windows and of the snap in 15; in the lowest one, slices 896 to 1152, it is worse than the fit (0.8% against 2.7%). The two lowest and the three highest windows stay poor (1% to 27%): there the prediction itself covers little of the reference. The reference is the automatic one described above, and
we chose how bands hand over to each other by looking at this same scroll, so take the last column as a tuned result, not as a blind one. The rows of the first table are solved without any hand-over.

The hand-over matters. Alone, neighbouring bands agree on 54% of the papyrus they share, and the mesh would tear. Our first version carried the numbers of each band firmly into the next one: that agreed, but mistakes climbed with the numbers, and the same scroll scored 41.7%
(17.6% instead of 25.7% at 4480 to 4864). Going up, down and up with a growing pull gives 98% agreement and keeps most of the quality. At the 16 seams 2.7% of the shared mesh still lies on two different sheets and is marked; 1.7% of the mesh edges jump there, against 1.8% elsewhere and 1.0% in the input.

What this does **not** give is a numbering to be trusted over a whole scroll. Solves that share only part of the papyrus should agree on its numbers; we wanted 95% and got:

| same number given to the same papyrus | PHercParis4 | PHerc0814 |
|---|---|---|
| neighbouring crops of 448 voxels, each solved alone (mean of 11 and 12 pairs) | 77% | 72% |
| lower and upper part of one band | 88% | 59% |
| two sectors of 234 degrees | 97% | 75% |

On PHercParis4 the published relative-winding notes in the band 16640 to 17024 agree with 96.8% of 685 pairs before and 100% after.

## Before you run it

- **Which way does the spiral turn?** `--hand 1` if the angle atan2(y, x) grows while you follow a sheet away from the centre, `--hand -1` if it shrinks. The tool reads it from the fit when it can (a real spiral says so) and stops when it cannot:
  the GreenTomato5 turns are closed rings. PHerc0814 is -1 (96% of 20,482 pairs on published segments that go round more than once, `bench/hand.py`), PHerc1451 and PHercParis4 are +1. For PHerc0841 nothing we have decides it; the row above uses -1; with +1 it scores 24.0% instead of 24.1%, so the choice does not carry the result.
- **A fit no better than chance needs a new fit, not a repair.** On PHerc0841 the fit scores 13.3% where chance gives 10.6%; restack brings it to 24.1%, which is still not a mesh to read from. Without reference segments, read the first lines of the log: on PHercParis4 (16640) the fit rides on 38% of the papyrus and keeps one number along 87% of the long pieces;
  on the two poor fits it was 19 to 22% and 62 to 70%.
- **On a good fit try `--mode local`.** It changes a turn by one at most and holds places in step with the papyrus. On PHercParis4 it is as good or better than the full solve (86.4% against 86.3%, and 83.9% against 81.6%) and loses fewer points that were right. On the poor fits, where places are several turns off, it repairs less.
- **Something is tied to the turn numbers** (annotations, ink labels per winding)? restack changes them; `turn_shift.tif` and `changes.csv` say where. Only `--skip-z` leaves slices as they were.
- It moves mesh that exists. Where the fit has a hole, the hole stays: on PHerc0814 a third of the papyrus that got its right number has no mesh of that turn next to it.

![PHerc0814, before and after](docs/PHerc0814.png)

*PHerc0814, a poor fit, same choice of window (median gain, 19 windows) and of turn. The repair is partial: turns still pinch together, and one jumps (red, top).*

## Try it

```bash
bash examples/run_0814.sh        # PHerc0814, slices 4480 to 4864: download, repair, score before and after
bash examples/run_paris4.sh      # PHercParis4, the first rows of the table, with both rivals (0.9 GB of downloads)
bash examples/run_1451.sh        # PHerc1451 against hand-traced fibres, three bands
bash bench/reading.sh PHercParis4 17280      # the band in the first picture, from download to ink maps: 2 to 3 hours; also needs ../ink/requirements.txt
```

The first one took 12.5 minutes from a clean clone, with 1.65 GB of memory at the peak, and prints 13.7% for the fit and 28.2% for the repaired mesh. We timed only the solves of the other two: 30 minutes for PHercParis4, 11 minutes for each of the three bands of PHerc1451.

## Output

| file | what it holds |
|---|---|
| `x.tif y.tif z.tif meta.json` | the repaired mesh, same layout as the input, with more nodes when the step is above 16 voxels (`--refine N` sets it, `--refine 1` keeps the input grid) |
| `stability.tif` | 0 no mesh; 1 to 255: how often the turn number came back in four re-solves, where the mesh lies on papyrus; at most half where it was interpolated; 38 where no papyrus of that turn was found; 1 where two bands disagree. Not a probability, see above |
| `turn_shift.tif` | how many turns away from the input fit the node now lies; 0 = same turn |
| `state.tif` | 3 on papyrus, 2 interpolated between papyrus of the same turn, 1 carried along by the turns around it, 4 between two sheets at a seam |
| `changes.csv` | every region that changed turn: turn, by how many, area in cm², stability, place in the grid and in the volume |
| `report.json` | per band: time, energy before and after, how good the fit looked; for the run: seams, share of jumping mesh edges at the seams, elsewhere and in the input, peak memory, options |

`--skip-z A B` leaves slices unread and unchanged. `--scale 0.25` is for a fit in 2.4 µm voxels and a 9.6 µm prediction (the axis is then in fit voxels too). `--work` can be shared: blocks are filed under a digest of the mesh, axis, hand, scale and prediction, so another fit never picks them up.

## How it works

1. **Pure pieces of papyrus** (`src/sheets.cpp`). The prediction is covered with small discs. Discs that touch and lie in one plane belong together;
   discs that see each other across a gap never do. Merging goes from the surest contact to the weakest and refuses every merge that would put two stacked discs in one piece.
2. **One whole number per piece.** The number is the turn. Relations between pieces say *same turn* (they touch, or are one piece cut by a tile border) or *next turn out*
   (first surface met along the normal; a wide gap may hide a sheet). The angle around the scroll axis is part of every relation, so a piece followed through 360 degrees comes back as the next turn.
   The fit votes too, weakly in general and strongly where it already rides on a sheet and keeps one number along it.
3. **Exact solve** (`src/winding.cpp`). The cost is convex in the differences between numbers, so moving the best set of pieces up or down by one turn is one minimum cut, and when no
   cut helps, the answer is the optimum of that cost. A test compares it with every possible assignment on small random problems.
4. **Moving the mesh.** Each turn moves along its own normals onto the papyrus with its number. Turns keep their order. Where there is no papyrus the mesh follows its neighbours.
5. **Bands.** A taller range is solved in bands of 384 slices that share 128. Every band is solved alone first; then we go up, down and up again, and neighbours pull harder and harder at each other's numbers on the papyrus both have seen.
   Over the shared slices the mesh slides from one solution to the other, so it does not tear; where the two still put it on different sheets it is marked (`state` 4).

## Tests and benchmark

`python -m unittest discover -s tests` checks the solver against brute force, that a good fit is left alone, that wrong turns are renumbered, that bands agree, that a mistake in one band does not climb into the next, and that wrong input is refused with a reason (invented data, to find defects).

`bench/score.py` is the ruler, `bench/fetch_segments.py` gets published segments, `bench/hand.py` finds which way they wind, `bench/rivals.py` makes the two rivals, `bench/reading.py` is the reading test ([INK.md](bench/INK.md)), `bench/figure.py` and `bench/whole_turn.py` draw the before and after pictures (both need matplotlib).

## Licence

The program is MIT. **The meshes are not:** the published fits and the predictions are [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), not for commercial use, and a mesh that restack makes from them stays under those terms.
The repaired mesh of PHerc0814 is made from `PHerc0814_b1` of [GreenTomato5](https://huggingface.co/datasets/GreenTomato5/herculaneum-winding-meshes) and from Vesuvius Challenge open data, and is published under CC BY-NC 4.0. If you pass it on, name both, say that restack changed it, and keep the licence.
