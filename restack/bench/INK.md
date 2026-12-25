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
