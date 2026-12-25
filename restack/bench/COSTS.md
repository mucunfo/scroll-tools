# What a repair costs, in full

The tables behind [What it costs](../README.md#what-it-costs). Rows, references and rulers are those of the README.

## Windings that touch

Share of mesh nodes less than 3 voxels from the next winding (`stacked` in `bench/score.py`). restack leaves more windings touching than the fit had, and fewer than the nearest-sheet baseline in every row. *nearest sheet + unstack* keeps them apart better in most rows:

| scroll | slices | spiral fit | nearest sheet (ours) | nearest sheet + unstack | restack `--mode local` | restack |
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

## Points that were right

Some points that were right end up wrong. How many depends on the slices: **6% to 15% on PHercParis4**, a fifth to two thirds on the poor fits (last column above).
The loss is not even. By distance from the axis, in quarters of the reference points:

| scroll (slices) | distance from the axis | spiral fit | nearest sheet (ours) | restack `--mode local` | restack | right before, still right: local / restack |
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

## Stability is not the chance of being right

`stability.tif` says how often a winding number came back when the solve was repeated with half of the evidence. On a good fit a stable place is usually right. On a poor one it is not:

| stability (0 to 1) | PHercParis4 (16640) | PHercParis4 (5056) | PHerc0814 (4480) | PHerc0814 (1984) | PHerc0841 |
|---|---|---|---|---|---|
| 0.00 to 0.20 | 87% right (6% of the points) | 53% right (5% of the points) | 2% right (11% of the points) | 2% right (15% of the points) | 25% right (3% of the points) |
| 0.20 to 0.50 | 58% right (2% of the points) | 67% right (12% of the points) | 11% right (7% of the points) | 20% right (12% of the points) | 27% right (12% of the points) |
| 0.50 to 0.80 | 64% right (3% of the points) | 57% right (5% of the points) | 28% right (9% of the points) | 36% right (5% of the points) | 5% right (2% of the points) |
| 0.80 to 0.95 | 51% right (3% of the points) | 64% right (3% of the points) | 23% right (4% of the points) | 23% right (3% of the points) | 14% right (4% of the points) |
| 0.95 to 1.00 | 89% right (86% of the points) | 88% right (74% of the points) | 34% right (69% of the points) | 42% right (65% of the points) | 25% right (79% of the points) |

We looked for a rule that would turn this into a real confidence, or tell the tool where to leave the fit alone, and did not find one that holds on both scrolls. Among points whose winding number changed, the *old* number was right for 92% and the new one for 67%
in one band of PHercParis4; on PHerc0814 it was 34% and 74%, and nothing we can measure without a reference told the two cases apart. Asking for stronger evidence before a region may change winding made no difference at any threshold;
sending unstable pieces back to the fit gained 1.4 points on PHercParis4 and lost 1.9 on PHerc0814.
