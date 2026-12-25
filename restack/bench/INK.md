# Does the repaired mesh read better?

Protocol, written and committed on 25 December 2026, **before any ink map was made on any of these meshes**. Results are added below it; the protocol itself is not edited afterwards. Anything that had to change is listed at the end, with the reason.

## Question

restack puts more papyrus on the right turn (README). Does a page rendered from the repaired mesh agree better with published ink labels than the same page of the untouched fit, and than the point-by-point snap?

## Meshes

The same region of the same turn, three times, plus two for reference:

| name | what it is |
|---|---|
| `fit` | the published spiral fit, untouched |
| `snap` | every node alone to the nearest predicted sheet (`bench/rivals.py`, `snap`) |
| **`restack`** | `restack.py` with its defaults, one band of 384 slices solved alone, as in the first table of the README |
| `local` | the same with `--mode local`, which the README recommends on good fits (secondary) |
| `human` | the published segment the labels were drawn on: the ceiling |

The method and its options are those of commit 28a193d. For PHercParis4 the fit is first cut to the rows within 250 slices of the band, only to keep files small.

## Pages, chosen by rule

`python bench/reading.py pages` makes the list, `bench/reading_pages.json`. It looks only at the labels, the segments they were drawn on and the scroll axis, never at a repaired mesh or an ink map.

- **Labels:** `ink-labels/.../20260918`, `inklabels` where `supervision` is set, one point every 2 voxels. A label is drawn on a human segment; its place in space comes from the `tifxyz` of that segment. All 8 labelled segments of PHercParis4, the 3 of PHerc0841, the 1 of PHerc0814. PHerc1451 has no published label.
- **Bands** of 384 slices (3.7 mm). *PHercParis4*: bands on a grid of 384 with 2 cm2 of labelled papyrus or more; slices 11000 to 12500 are held out and never read; the band we developed on (8064 to 8448) is left out. That leaves 4 bands below the held-out slab and 11 above; one and three are drawn (seed 20261225): **9984, 13440, 15744, 17280**. *PHerc0841, PHerc0814*: the one band with most labelled papyrus, **14464** and **3584**.
- **Pages:** every stretch of 1536 voxels (14.7 mm) along the winding of a segment, inside a band, with 0.1 cm2 of labelled papyrus or more and 5% to 95% of it ink. Points closer than 32 slices to the end of a band are not used, because the network sees no papyrus beyond it. Papyrus labelled on two segments counts once, for the larger one.
- That gives **45 pages, 11.7 cm2 of labelled papyrus**: 41 of PHercParis4, 3 of PHerc0841, 1 of PHerc0814. All of them are read and all of them are reported.

## Reading

- **Which turn is the page?** For each mesh, the turn that passes nearest to most labelled points of the page. It is the rule of `bench/score.py`, the same for the three meshes. A repair may change turn numbers; how often it does is reported.
- That stretch of the turn is rendered from the scan (9.6, 9.366 and 9.362 um), 17 layers, one pixel per voxel, front towards the axis. Same rows, same columns, same spacing for the three meshes; no other flattening.
- **Argus V3** (main) and **Rectina M6** (second model), 50% overlap, as in `../ink`. Nothing is tuned.
- Every labelled point takes the ink value of the page at the place nearest to it, at most 48 voxels away along the normal of the page. Where the mesh has a hole there the value is 0. So **the same points, all of them, are scored on the three meshes**, also where a mesh runs on a neighbouring sheet: there it shows other papyrus, and that counts against it.

## What is counted

1. **AUC** of the ink value against the label, one number per page and mesh.
2. **Legible area:** the labelled papyrus is cut into cells of 128 voxels (1.2 mm). Among cells with 10% or more of both ink and bare papyrus, the share with an AUC of 0.8 or more inside the cell.
3. To explain 1 and 2: the share of labelled points within 3 voxels of the turn that is read.

**Main result:** the mean over all pages of AUC(`restack`) - AUC(`fit`), Argus V3, every page with the same weight. Its 95% interval comes from drawing groups again (a group = the pages of one segment in one band, because neighbouring pages share papyrus and mesh). The same for `restack` - `snap`.

- *"The repaired page reads better"* is claimed only if that interval lies above 0 **and** more pages gain than lose. A page gains or loses when its AUC moves by more than 0.02.
- If the interval holds 0, we say that no gain was shown. If it lies below 0, we say that the repair harms reading.

Also reported, whatever they say: median, worst page, pages better / worse / same, every page with its own interval (blocks of 64 voxels drawn again), each scroll alone, the second model, `local`, and the pages split by how much of the page the **untouched fit** already had within 3 voxels (90% or more, less). That split looks at the "before" only, so on the bad half some gain is to be expected by chance.

The figure shows the page with the **median** gain, not the best one.

## What this cannot show

- Argus V3 and Rectina M6 were trained on PHercParis4 and PHerc0814, perhaps with these labels. The level of the AUC there is flattered. Only the difference between meshes is a result.
- Labels sit where people already saw ink, on sheets people could trace. The hard parts of a scroll, where a repair matters most, have no label.
- The spiral fit of PHercParis4 was made with verified patches of the same scroll as input, so its "before" is flattered too.
- PHerc0841 and PHerc0814 have four pages together. They are shown, and prove little alone.

# Second round, declared on 25 December 2026 after the first one was scored

The first round met its own criterion (results below), but nearly all of the gain came from one band, 17280, which lies at the end of the published fit. We then measured, without ink and without any repaired mesh, how much of the labelled papyrus the **untouched fit** has within 3 voxels in all 15 bands with enough labels: 26% in band 17280, 52% to 81% in the other fourteen. So the draw had caught the only labelled band where the fit is badly off, and the mean of the first round is larger than the scroll as a whole would give.

To see what happens in between, the two bands not drawn where the fit is worst are read too: **7680** (52%) and **10368** (59%), 14 pages, same rules, same program, reported apart and also together with the first round. Written before their meshes and ink maps were made.

# Results

![before and after](../docs/reading.jpg)

**In short.** 59 pages of three scrolls, 15.1 cm2 of labelled papyrus, all of them reported. Mean AUC against the published labels: **0.918 on the untouched fit, 0.922 after the snap, 0.958 after restack**, 0.972 on the published segments the labels were drawn on. 23 pages read better after restack, 2 read worse, 34 stay within 0.02.

- **The gain is where the fit had left its sheet.** On the 17 pages where it held less than half of the labelled papyrus the mean goes from 0.822 to 0.939 (14 better, 1 worse). On the other 42 it goes from 0.957 to 0.965, and the interval holds 0. The median page gains 0.002.
- **One band, 17280, gives much of it.** Without that band the gain over the fit is +0.017 (+0.002 to +0.034), 16 better and 2 worse. The gain over the snap is then +0.014 (-0.001 to +0.030): **outside that band, an advantage over the snap is not shown.**
- **It is shown on PHercParis4 only.** The four pages of PHerc0841 and PHerc0814 go both ways.

## First round: 45 pages, 11.7 cm2

**By the rule written beforehand, the repaired pages read better: mean AUC 0.917 on the untouched fit, 0.918 after the snap, 0.954 after restack, 0.971 on the published segments the labels were drawn on.** 14 pages gain, 2 lose, 29 stay the same. **The gain is not spread over the scroll. Almost all of it comes from one band**, the one where the fit had left its sheets.

| Argus V3, all 45 pages | mean gain | 95% interval, groups drawn again | bands drawn again | median | worst page | best page | better / worse / same |
|---|---|---|---|---|---|---|---|
| **restack - fit** | **+0.037** | +0.004 to +0.082 | +0.003 to +0.115 | +0.001 | -0.142 | +0.321 | 14 / 2 / 29 |
| **restack - snap** | **+0.036** | +0.003 to +0.081 | +0.002 to +0.111 | +0.001 | -0.147 | +0.306 | 13 / 3 / 29 |
| snap - fit | +0.001 | -0.003 to +0.006 | | +0.000 | -0.052 | +0.066 | 2 / 3 / 40 |
| `local` - fit | +0.022 | +0.004 to +0.045 | | +0.001 | -0.059 | +0.224 | 12 / 1 / 32 |

Rectina M6 says the same: restack - fit +0.035 (+0.005 to +0.074), 13 / 3 / 29; restack - snap +0.034 (+0.002 to +0.078), 11 / 3 / 31.

| band | pages | within 3 voxels: fit, snap, restack | AUC: fit | snap | `local` | **restack** | published segment | legible cells: fit, snap, restack, published segment |
|---|---|---|---|---|---|---|---|---|
| PHercParis4 9984 | 7 | 70%, 77%, 80% | 0.969 | 0.974 | 0.980 | **0.980** | 0.983 | 97%, 96%, 99%, 99% |
| PHercParis4 13440 | 9 | 70%, 83%, 85% | 0.957 | 0.959 | 0.968 | **0.967** | 0.974 | 92%, 94%, 95%, 94% |
| PHercParis4 15744 | 17 | 81%, 87%, 86% | 0.982 | 0.981 | 0.982 | **0.982** | 0.982 | 96%, 95%, 96%, 98% |
| **PHercParis4 17280** | 8 | **26%, 41%, 75%** | **0.800** | **0.809** | 0.899 | **0.981** | 0.983 | **54%, 54%, 99%, 97%** |
| PHerc0841 14464 | 3 | 36%, 36%, 32% | 0.708 | 0.708 | 0.682 | **0.704** | 0.848 | 50%, 47%, 56%, 72% |
| PHerc0814 3584 | 1 | 22%, 33%, 51% | 0.655 | 0.603 | 0.728 | **0.727** | 0.947 | 47%, 47%, 58%, 95% |

- **Where the fit has left its sheet (17280), all 8 pages gain**, 7 of them more than 0.02, and end where the segments traced by people end. The snap does nothing for them: the nearest sheet is the wrong one.
- **Where the fit is right, nothing changes.** On the other 33 pages of PHercParis4 the mean gain is +0.005, with 5 pages better and none worse. The network forgives a surface a few voxels off, so there was little to win.
- **PHerc0841, a fit no better than chance: no gain.** One page gains 0.16, two lose 0.03 and 0.14. This is what the README says of that scroll: it needs a new fit, not a repair. The page of PHerc0814 gains 0.07 and is still far from readable.
- `--mode local`, which the README recommends on good fits, is as good where the fit is right and gives half of the gain in the band where it is not.

*Is it the choice of turn?* Not in the protocol, asked afterwards: in band 17280 the fit and the snap were also read one turn further in and one further out (`--shift`). Taking for every page the best of the three turns gives 0.806 for the fit and 0.809 for the snap, against 0.981 for restack.

## Second round: 14 pages, 3.4 cm2, in the two bands not drawn where the fit is worst

**The gain over the fit shows here too: +0.047 (+0.015 to +0.061), 9 pages better, none worse, 5 the same. Over the snap it is +0.033, but the interval touches 0 (-0.000 to +0.051)**: 3 pages better, none worse, 11 the same.

| band | pages | within 3 voxels: fit, snap, restack | AUC: fit | snap | `local` | **restack** | published segment | legible cells: fit, snap, restack, published segment |
|---|---|---|---|---|---|---|---|---|
| PHercParis4 7680 | 6 | 52%, 75%, 81% | 0.941 | 0.950 | 0.986 | **0.986** | 0.984 | 91%, 91%, 96%, 95% |
| PHercParis4 10368 | 8 | 59%, 71%, 76% | 0.907 | 0.924 | 0.951 | **0.955** | 0.967 | 84%, 84%, 89%, 95% |

Here the snap helps as well (+0.014, 6 better, 1 worse). What restack adds to it comes from three pages where the nearest sheet is the wrong one: +0.20, +0.17 and +0.07. `local` does as well as the default (+0.045 over the fit). Rectina M6: restack - fit +0.043 (+0.016 to +0.061), 6 / 0 / 8; restack - snap +0.025 (+0.002 to +0.038), 3 / 0 / 11.

## Both rounds: 59 pages

| | pages | mean AUC: fit, snap, restack | restack - fit | 95%, groups | better / worse / same | restack - snap | 95%, groups | better / worse / same |
|---|---|---|---|---|---|---|---|---|
| **all, Argus V3** | 59 | 0.918, 0.922, 0.958 | **+0.040** | +0.012 to +0.073 | 23 / 2 / 34 | **+0.035** | +0.008 to +0.070 | 16 / 3 / 40 |
| all, Rectina M6 | 59 | 0.922, 0.926, 0.958 | +0.037 | +0.012 to +0.067 | 19 / 3 / 37 | +0.032 | +0.007 to +0.065 | 14 / 3 / 42 |
| without band 17280 | 51 | 0.937, 0.940, 0.954 | +0.017 | +0.002 to +0.034 | 16 / 2 / 33 | +0.014 | -0.001 to +0.030 | 8 / 3 / 40 |
| fit holds less than half of the page | 17 | 0.822, 0.823, 0.939 | +0.117 | +0.050 to +0.166 | 14 / 1 / 2 | +0.116 | +0.048 to +0.167 | 14 / 1 / 2 |
| fit holds half or more | 42 | 0.957, 0.963, 0.965 | +0.008 | -0.006 to +0.025 | 9 / 1 / 32 | +0.003 | -0.010 to +0.014 | 2 / 2 / 38 |

Legible cells, all pages: 84% on the fit, 84% after the snap, **93% after restack**, 96% on the published segments. Worst page: -0.142 (PHerc0841). Worst page of PHercParis4: -0.016.

**Do not read +0.040 as the gain for a whole scroll.** The second round went to weak bands on purpose. In the nine labelled bands of PHercParis4 that were not read the fit holds 62% to 78% of the labelled papyrus, about as much as in bands 9984, 13440 and 15744 (70% to 81%), where the mean gain was +0.005.

## The rest of what the protocol promised

- **Pages split at 90%:** on the 5 pages where the fit held 90% or more, 0.986 before and 0.985 after, none better or worse; on the other 54, 0.912 before and 0.955 after.
- **Turn numbers:** after restack the page lies on another turn number than in the fit on 2 of 59 pages (one in band 17280, one of PHerc0841), with `local` on 1. The snap is written as one mesh per turn and counts from another start, so its numbers cannot be compared.
- **Holes:** counting only the points where fit, snap and restack all have a mesh, the first round gains +0.035 in place of +0.037. Filling holes is not where the gain comes from.
- **Every page, with its own interval**, from the worst to the best:

<details><summary>59 pages</summary>

| page | round | labelled cm² | fit on its sheet | AUC: fit | snap | restack | published segment | restack - fit, 95% | restack - snap, 95% |
|---|---|---|---|---|---|---|---|---|---|
| 0841 14464 20260220214732 1 | 1 | 0.18 | 54% | 0.717 | 0.721 | 0.574 | 0.826 | -0.142 (-0.26 to -0.04) | -0.147 (-0.27 to -0.05) |
| 0841 14464 20260220213127 2 | 1 | 0.21 | 41% | 0.788 | 0.793 | 0.755 | 0.861 | -0.032 (-0.09 to +0.01) | -0.038 (-0.09 to +0.00) |
| Paris4 13440 20231210121321 5 | 1 | 0.20 | 74% | 0.912 | 0.916 | 0.896 | 0.970 | -0.016 (-0.04 to +0.01) | -0.020 (-0.04 to -0.00) |
| Paris4 10368 20231012184424 2 | 2 | 0.25 | 69% | 0.990 | 0.988 | 0.986 | 0.993 | -0.004 (-0.01 to -0.00) | -0.002 (-0.01 to +0.00) |
| Paris4 10368 20231210121321 4 | 2 | 0.13 | 81% | 0.912 | 0.911 | 0.908 | 0.984 | -0.004 (-0.02 to +0.02) | -0.003 (-0.02 to +0.01) |
| Paris4 13440 20230702185753 3 | 1 | 0.12 | 76% | 0.993 | 0.991 | 0.989 | 0.996 | -0.004 (-0.01 to -0.00) | -0.002 (-0.01 to -0.00) |
| Paris4 13440 20231007101619 8 | 1 | 0.11 | 75% | 0.983 | 0.981 | 0.981 | 0.983 | -0.002 (-0.01 to +0.00) | -0.000 (-0.00 to +0.00) |
| Paris4 7680 20231031143852 3 | 2 | 0.11 | 51% | 0.982 | 0.981 | 0.980 | 0.978 | -0.002 (-0.01 to +0.01) | -0.001 (-0.00 to +0.00) |
| Paris4 15744 20231012184424 6 | 1 | 0.28 | 98% | 0.988 | 0.987 | 0.986 | 0.990 | -0.002 (-0.00 to -0.00) | -0.001 (-0.00 to +0.00) |
| Paris4 15744 20230929220926 8 | 1 | 0.17 | 62% | 0.970 | 0.976 | 0.969 | 0.973 | -0.001 (-0.02 to +0.02) | -0.007 (-0.02 to +0.00) |
| Paris4 15744 20231012184424 11 | 1 | 0.37 | 86% | 0.986 | 0.987 | 0.985 | 0.990 | -0.001 (-0.00 to +0.00) | -0.002 (-0.00 to +0.00) |
| Paris4 15744 20231012184424 8 | 1 | 0.47 | 89% | 0.984 | 0.985 | 0.983 | 0.988 | -0.001 (-0.00 to +0.00) | -0.002 (-0.00 to -0.00) |
| Paris4 9984 20231007101619 13 | 1 | 0.49 | 68% | 0.941 | 0.937 | 0.940 | 0.957 | -0.001 (-0.00 to +0.00) | +0.003 (-0.00 to +0.01) |
| Paris4 15744 20231007101619 13 | 1 | 0.20 | 60% | 0.962 | 0.961 | 0.962 | 0.976 | -0.001 (-0.00 to +0.00) | +0.001 (-0.00 to +0.00) |
| Paris4 15744 20231012184424 7 | 1 | 0.17 | 99% | 0.996 | 0.996 | 0.996 | 0.996 | -0.000 (-0.00 to +0.00) | +0.000 (-0.00 to +0.00) |
| Paris4 15744 20231012184424 9 | 1 | 0.47 | 94% | 0.962 | 0.953 | 0.962 | 0.955 | -0.000 (-0.01 to +0.00) | +0.008 (-0.00 to +0.02) |
| Paris4 7680 20230702185753 1 | 2 | 0.13 | 51% | 0.998 | 0.998 | 0.997 | 0.996 | -0.000 (-0.00 to +0.00) | -0.000 (-0.00 to +0.00) |
| Paris4 15744 20231210121321 2 | 1 | 0.14 | 83% | 0.990 | 0.991 | 0.990 | 0.989 | -0.000 (-0.00 to +0.00) | -0.001 (-0.00 to +0.00) |
| Paris4 9984 20231012184424 2 | 1 | 0.45 | 83% | 0.994 | 0.994 | 0.994 | 0.993 | +0.000 (-0.00 to +0.00) | +0.000 (-0.00 to +0.00) |
| Paris4 15744 20230929220926 9 | 1 | 0.11 | 78% | 0.997 | 0.997 | 0.998 | 0.998 | +0.000 (-0.00 to +0.00) | +0.000 (-0.00 to +0.00) |
| Paris4 15744 20231016151002 4 | 1 | 0.14 | 66% | 0.995 | 0.995 | 0.995 | 0.993 | +0.000 (-0.00 to +0.00) | -0.000 (-0.00 to +0.00) |
| Paris4 15744 20231016151002 2 | 1 | 0.12 | 49% | 0.995 | 0.995 | 0.995 | 0.994 | +0.000 (-0.00 to +0.00) | +0.000 (-0.00 to +0.00) |
| Paris4 13440 20231012184424 2 | 1 | 0.39 | 81% | 0.989 | 0.989 | 0.989 | 0.982 | +0.001 (-0.00 to +0.00) | -0.000 (-0.00 to +0.00) |
| Paris4 15744 20231012184424 4 | 1 | 0.12 | 93% | 0.992 | 0.992 | 0.992 | 0.992 | +0.001 (+0.00 to +0.00) | +0.000 (-0.00 to +0.00) |
| Paris4 15744 20231012184424 5 | 1 | 0.43 | 89% | 0.987 | 0.988 | 0.987 | 0.989 | +0.001 (-0.00 to +0.00) | -0.001 (-0.00 to +0.00) |
| Paris4 15744 20231016151002 5 | 1 | 0.14 | 74% | 0.994 | 0.990 | 0.995 | 0.994 | +0.001 (-0.00 to +0.00) | +0.005 (+0.00 to +0.01) |
| Paris4 15744 20230702185753 4 | 1 | 0.17 | 84% | 0.969 | 0.962 | 0.970 | 0.970 | +0.001 (-0.00 to +0.00) | +0.008 (-0.00 to +0.02) |
| Paris4 9984 20231210121321 4 | 1 | 0.28 | 91% | 0.989 | 0.991 | 0.991 | 0.991 | +0.002 (-0.00 to +0.00) | +0.000 (-0.00 to +0.00) |
| Paris4 15744 20230702185753 2 | 1 | 0.22 | 87% | 0.976 | 0.975 | 0.978 | 0.969 | +0.002 (-0.00 to +0.00) | +0.003 (-0.00 to +0.01) |
| Paris4 13440 20231007101619 9 | 1 | 0.25 | 71% | 0.955 | 0.956 | 0.957 | 0.936 | +0.002 (-0.00 to +0.01) | +0.001 (-0.00 to +0.01) |
| Paris4 13440 20231210121321 4 | 1 | 0.12 | 81% | 0.985 | 0.979 | 0.988 | 0.996 | +0.003 (-0.01 to +0.01) | +0.009 (+0.00 to +0.02) |
| Paris4 15744 20231012184424 10 | 1 | 0.48 | 87% | 0.946 | 0.947 | 0.948 | 0.943 | +0.003 (-0.00 to +0.01) | +0.001 (-0.00 to +0.01) |
| Paris4 13440 20231210121321 2 | 1 | 0.37 | 69% | 0.950 | 0.954 | 0.954 | 0.963 | +0.004 (-0.01 to +0.02) | -0.000 (-0.01 to +0.01) |
| Paris4 9984 20231007101619 9 | 1 | 0.24 | 73% | 0.970 | 0.966 | 0.976 | 0.979 | +0.006 (+0.00 to +0.01) | +0.010 (+0.00 to +0.02) |
| Paris4 7680 20231031143852 1 | 2 | 0.26 | 59% | 0.981 | 0.989 | 0.993 | 0.991 | +0.012 (+0.00 to +0.02) | +0.004 (+0.00 to +0.01) |
| Paris4 17280 20230702185753 2 | 1 | 0.18 | 24% | 0.974 | 0.960 | 0.988 | 0.991 | +0.013 (+0.00 to +0.03) | +0.027 (+0.00 to +0.08) |
| Paris4 9984 20231106155351 5 | 1 | 0.21 | 56% | 0.966 | 0.984 | 0.986 | 0.994 | +0.020 (+0.01 to +0.04) | +0.002 (+0.00 to +0.01) |
| Paris4 9984 20231012184424 3 | 1 | 0.46 | 66% | 0.966 | 0.978 | 0.986 | 0.981 | +0.021 (+0.01 to +0.04) | +0.008 (+0.00 to +0.01) |
| Paris4 10368 20231007101619 9 | 2 | 0.22 | 53% | 0.927 | 0.950 | 0.948 | 0.944 | +0.022 (+0.00 to +0.05) | -0.002 (-0.01 to +0.00) |
| Paris4 10368 20231007101619 3 | 2 | 0.20 | 38% | 0.938 | 0.964 | 0.962 | 0.973 | +0.024 (+0.01 to +0.04) | -0.002 (-0.01 to +0.00) |
| Paris4 10368 20231012184424 3 | 2 | 0.43 | 65% | 0.955 | 0.971 | 0.980 | 0.982 | +0.025 (+0.01 to +0.05) | +0.009 (-0.00 to +0.02) |
| Paris4 7680 20231210121321 3 | 2 | 0.28 | 56% | 0.944 | 0.965 | 0.971 | 0.970 | +0.026 (+0.01 to +0.05) | +0.005 (+0.00 to +0.01) |
| Paris4 9984 20231012184424 4 | 1 | 0.35 | 50% | 0.957 | 0.967 | 0.987 | 0.985 | +0.029 (+0.01 to +0.05) | +0.020 (+0.01 to +0.04) |
| Paris4 10368 20231012184424 7 | 2 | 0.20 | 71% | 0.936 | 0.964 | 0.976 | 0.948 | +0.040 (-0.00 to +0.13) | +0.012 (-0.02 to +0.07) |
| Paris4 10368 20231012184424 4 | 2 | 0.36 | 41% | 0.875 | 0.847 | 0.916 | 0.974 | +0.041 (+0.02 to +0.07) | +0.069 (+0.03 to +0.11) |
| Paris4 7680 20231012184424 10 | 2 | 0.32 | 65% | 0.942 | 0.978 | 0.984 | 0.973 | +0.043 (+0.01 to +0.08) | +0.006 (-0.00 to +0.01) |
| Paris4 13440 20230702185753 0 | 1 | 0.17 | 50% | 0.942 | 0.945 | 0.994 | 0.998 | +0.051 (+0.01 to +0.11) | +0.049 (+0.00 to +0.11) |
| Paris4 13440 20231012184424 3 | 1 | 0.37 | 56% | 0.903 | 0.917 | 0.958 | 0.944 | +0.055 (+0.02 to +0.12) | +0.041 (+0.00 to +0.09) |
| 0814 3584 20260226000000 0 | 1 | 0.30 | 22% | 0.655 | 0.603 | 0.727 | 0.947 | +0.072 (+0.02 to +0.13) | +0.124 (+0.05 to +0.21) |
| Paris4 17280 20231210121321 5 | 1 | 0.20 | 31% | 0.898 | 0.894 | 0.982 | 0.976 | +0.083 (+0.04 to +0.14) | +0.087 (+0.05 to +0.14) |
| Paris4 17280 20230702185753 3 | 1 | 0.27 | 16% | 0.860 | 0.926 | 0.996 | 0.996 | +0.136 (+0.07 to +0.21) | +0.071 (+0.03 to +0.12) |
| Paris4 17280 20231016151002 3 | 1 | 0.16 | 24% | 0.828 | 0.804 | 0.984 | 0.980 | +0.156 (+0.09 to +0.23) | +0.180 (+0.11 to +0.26) |
| 0841 14464 20260221022814 1 | 1 | 0.26 | 14% | 0.619 | 0.611 | 0.783 | 0.857 | +0.164 (+0.07 to +0.26) | +0.173 (+0.08 to +0.27) |
| Paris4 17280 20231210121321 2 | 1 | 0.35 | 21% | 0.767 | 0.765 | 0.939 | 0.951 | +0.171 (+0.12 to +0.22) | +0.174 (+0.12 to +0.23) |
| Paris4 7680 20231031143852 2 | 2 | 0.14 | 28% | 0.797 | 0.788 | 0.990 | 0.995 | +0.193 (+0.06 to +0.35) | +0.202 (+0.06 to +0.36) |
| Paris4 10368 20231012184424 8 | 2 | 0.41 | 56% | 0.727 | 0.798 | 0.963 | 0.941 | +0.236 (+0.13 to +0.36) | +0.166 (+0.07 to +0.27) |
| Paris4 17280 20231210121321 4 | 1 | 0.25 | 34% | 0.742 | 0.712 | 0.993 | 0.993 | +0.251 (+0.15 to +0.37) | +0.281 (+0.17 to +0.40) |
| Paris4 17280 20231016151002 4 | 1 | 0.34 | 25% | 0.669 | 0.734 | 0.986 | 0.990 | +0.317 (+0.23 to +0.41) | +0.253 (+0.17 to +0.34) |
| Paris4 17280 20231210121321 3 | 1 | 0.23 | 36% | 0.661 | 0.676 | 0.982 | 0.986 | +0.321 (+0.20 to +0.45) | +0.306 (+0.19 to +0.44) |

</details>

## Added or changed after the protocol was written

- `snap` is our own program (`bench/rivals.py`), not the official `snap_to_paper` of villa, which places a mesh on the scan and was not run here. The protocol did not say so clearly.
- The second round, for the reason given above, declared before it was read.
- The split at one half, the rows without band 17280, the check one turn further in and out, and the check for holes were thought of after the first scores were seen. They explain the result and are not part of the test.
- The results first called all the published segments "traced by people". As far as we know that holds for PHercParis4. Of the three of PHerc0841 two were grown automatically (`auto_grown` in their names), and for the one of PHerc0814 the data do not say. The words were corrected on 25 December 2026, and the mean AUC of each subset was added to the table of both rounds; no number changed.
- The program keeps every page of every mesh in a file of its own, so that a stopped run goes on. No rule, page or score changed with it.

## To repeat

```bash
pip install -r ../requirements.txt -r ../ink/requirements.txt
bash bench/reading.sh PHercParis4 17280          # meshes and ink maps of one band; the eight bands are in bench/reading_pages.json
python bench/reading.py table                    # all tables; --round 1 or 2 for one round
python bench/reading.py figure --band PHercParis4:17280 --png reading.jpg
```

From the folder `restack/`. No graphics card. One band took 2 to 3 hours on a shared machine with 4 cores. Repeated with this command in a fresh clone for PHerc0814, with the numbers and meshes solved again from blocks already cut: each of the five AUC came out within 0.001.

# Third round: the whole published fit except slices 10944 to 12672, declared on 25 December 2026 before any mesh of it was finished

The first two rounds read 55 pages of PHercParis4, in 6 bands, each band solved alone. Most of the gain came from one of them. This round asks the same question of **the whole published fit of PHercParis4** (generation 19, slices 4004 to 17747) **except slices 10944 to 12672**, repaired in one run with the defaults and `--hand 1`. Written while the solves were running, before a repaired mesh, a score or an ink map of this round existed.

**Held out.** Slices 11000 to 12500 of the fit are not read. The prediction is stored in chunks of 192 slices, so the run leaves out 10944 to 12672 (`--skip-z 10944 12672`): no chunk that touches the held-out slab is downloaded. A reference patch whose box touches the slab is not opened at all.

**Pages.** The rule of the protocol above with one change: every band of the grid of 384 slices counts, also those with less than 2 cm2 of labels and the one we developed on (8064 to 8448). That is `bench/reading_pages_whole.json`: **173 pages, 42.7 cm2, 22 bands from 7296 to 17664**. 55 of them are the pages of PHercParis4 already read; 118 are new. All are read again on the new meshes, all are reported. Not read: the labelled papyrus of slices 10752 to 10944 (its band crosses the held-out slab) and the four pages of band 17664, of which the fit covers 83 slices of 384. Slices 4004 to 7296 of the fit have no published label.

**Meshes.** `fit`; `snap`, the snap of `bench/rivals.py` made for every band of the run and joined; `restack`, the mesh of the whole run, with the hand-over between bands, in the form in which it is published; `human`, the published segment. `local` is not read.

**What is counted.** As above: mean over all pages of AUC(`restack`) - AUC(`fit`) with Argus V3, 95% interval with groups drawn again, and with whole bands drawn again; the same against `snap`; pages better, worse, same; every band with an interval of its own; every page. The claim *"reads better"* follows the rule above. Reported apart, because the question is whether the gain comes from one band: the 118 new pages alone, and all pages without band 17280. Rectina M6 is read afterwards if time allows, on all pages or not at all.

**Geometry.** `bench/windows.py`: the ruler of `bench/score.py` in 46 windows, the middle slices of each solved band, against all verified patches outside the slab; per window and in total: share on its own turn for fit, snap and restack, the gain with an interval (patches drawn again; windows drawn again), and the share of right points that stay right. These patches were an input of the fit.

**Fixed beforehand, for the words of the README.** If restack gains less than 5 points of reference points on their own turn over the fit, that number does not go into the headline. If the interval of the mean gain in AUC holds 0, the text does not say that the pages read better.
