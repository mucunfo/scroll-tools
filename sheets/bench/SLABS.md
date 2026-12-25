# Slabs and whole scans

Purity, pictures, time and memory of the long runs. The short version is in the [README](../README.md#slabs-and-whole-scans).

![A slice of PHerc0139 with every sheet in its own colour](../img/section_0139.jpg)

*PHerc0139, slice 4000. Left: the sheets of one run, on the CT. A colour that goes round and round is one sheet of several windings. Right: the white box, before and after. In the crushed rim the sheets are short, and some papyrus gets none. This is the slab on which the program was tuned.*

## The runs

Every x and y of the slices given, sheets of 0.1 cm² or more. Purity is given twice: against the published windings where they agree with each other, and against all of them.

| scroll, slices | seen while tuning | all sheets | sheets of 4 cm² or more | largest | purity: where the reference agrees with itself, against all of it | mixed sheets | area judged |
|---|---|---|---|---|---|---|---|
| PHerc0139, 3456 to 4608 | **yes, the best case** | 529 cm² in 542 | 241 cm² in 31 | 25.7 cm² | **95.5 %**, 87.3 % | 44 of 113 | 139 cm² (26 %) |
| PHerc0139, 1728 to 2880 | no | 388 cm² in 581 | 74 cm² in 16 | 5.6 cm² | **90.9 %**, 86.0 % | 97 of 155 | 73 cm² (19 %) |
| PHerc0139, 7488 to 8640 | no | 610 cm² in 927 | 115 cm² in 17 | 12.0 cm² | **89.7 %**, 81.4 % | 68 of 124 | 65 cm² (11 %) |
| PHerc0343P, **the whole scan**, a fragment | no | 112 cm² in 239 | none | 2.5 cm² | **97.7 %**, 96.3 % | 7 of 43 | 18 cm² (16 %) |
| PHerc0175A, **the whole scroll in six slabs** (24 December) | no | 5,072 cm² in 10,116 | 155 sheets | 19.0 cm² | no reference | - | - |
| PHercMAN5, **the whole scroll** | no | 506 cm² in 1193 | 80 cm² in 12 | 10.6 cm² | no reference | - | - |
| PHerc0826, 8064 to 10368 | yes, by eye | 617 cm² in 1835 | 5 cm² in 1 | 4.6 cm² | no reference | - | - |
| PHerc0813, 12096 to 13248 | yes, by eye | 472 cm² in 1505 | 25 cm² in 5 | 6.4 cm² | no reference | - | - |

The row marked 24 December is from the program before the [change of 25 December](README.md#second-round-25-december-2026). In the other rows with a purity the change gave 7 % more area in the tuning slab and 19 to 32 % more in the unseen ones, for 0 to 1 point of purity ([before and now](README.md#strips-and-whole-scans)). PHercMAN5 went from 403 to 506 cm², PHerc0813 from 317 to 472 and PHerc0826 from 353 to 617, and nobody can say how pure they are.

The first PHerc0139 row is the **best case**: the program was tuned on it. The other two slabs of that scroll were chosen after the program was finished, one by a second AI agent that reviewed it and one by lot, and they are clearly worse: about 90 % purity instead of
95.5 %, and more than half of the judged sheets mixed instead of 39 %. Of the largest sheet of the last slab (12.0 cm²) next to nothing could be judged.
A sheet counts as mixed when 5 % of its judged area is on another winding. Half of the mixed sheets have about 76 to 80 % or more of it on one winding; in the three slabs, one in four or five has less than 60 %.

PHerc0175A: 12,748 slices of 8.64 µm in slabs of 2,304 (the last has 1,228). 1,014 sheets have 1 cm² or more. No sheet crosses from one slab to the next. A small part is not papyrus: in the last slab two sheets of 18 cm² each lie in the empty space around the scan. The present program drops what lies [there](../METHOD.md#outside-the-scroll).

PHerc0826 and PHerc0813 are crushed and have no published segments, so **their purity is not known**. The checks there are the look of the layers in the CT and the
axis, which the program finds by itself. In PHerc0813 it lies 19 to 102 voxels (0.2 to 1 mm) from the hand-made umbilicus. In PHerc0826 it lies 484 to 728 voxels (5 to 7 mm)
from it, in a core that is pressed flat. In both, the two possible senses of the spiral explain the evidence equally well (less than 0.1 % apart), so the
**handedness is not settled there**, and the winding numbers may run the other way. The program now says so, and [`--handedness`](../METHOD.md#which-way-the-scroll-is-wound) decides it once for a scroll.

Commands (URLs are the `surface-m7` folders of the open data bucket; `$URL` and `$M7_0139` are set in the README):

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

## The best case

![The largest sheet of the run, in the scroll and opened](../img/opened_0139.jpg)

*The largest sheet of the tuning slab, still rolled (red) and opened: 25.7 cm², 29 cm along the papyrus. Nobody drew, clicked or corrected anything. Where published
windings exist and can be trusted (16.7 of its 25.7 cm²), 97.7 % of it follows them.*

## Slabs it had not seen

![Slices of two slabs that the program had not seen](../img/unseen_0139.jpg)

*PHerc0139, slice 2300 (above) and slice 8064 (below). Every sheet in its own colour, on the CT. Papyrus without colour got no sheet of 0.1 cm² or more: at the right and the bottom of the first slice, and in two pressed places beside the core of the second.*

![Where the sheets err](img/strip_sheet.jpg)

*Two places where our sheet (red) leaves its layer. There are also places where the published mesh is the one that errs, see [bench/](README.md#strips-and-whole-scans). How much of the missing purity is whose is not measured.*

In the white box of the second slice the prediction itself is broken: it draws pieces across the layers. Of the predicted area in 200 slices of that place, 29 % ended in a sheet of 0.1 cm² or more with the program of 24 December. In the rest of the slab it was 74 %.

## A whole scroll

![A slice of PHercMAN5 with every sheet in its own colour](../img/section_MAN5.jpg)

*PHercMAN5, slice 4000 of 7910, from a run over the whole scroll. It has no published segments, so the purity is not known. Not every line is papyrus: the prediction also marks the skin of the mud and the walls of some holes (the green ring at the upper left), and sheets cannot tell the difference. Some lines at the rim lie just outside the scroll: what is within 16 to 32 voxels of it is kept.*

## Time and memory

Download included, while other work kept the four cores busy. All rows but the last are the present program on 3 threads, each in one start; the last is the program of 24 December:

| | time | of the processor | read | peak memory | |
|---|---|---|---|---|---|
| PHerc0139, 3456 to 4608 | 13 min | 22 min | 0.7 GB | 2.1 GB | |
| PHerc0139, 1728 to 2880 | 12 min | 19 min | 0.7 GB | 2.2 GB | |
| PHerc0139, 7488 to 8640 | 13 min | 25 min | 1.2 GB | 2.3 GB | |
| PHerc0813, 12096 to 13248, crushed | 17 min | 37 min | 1.9 GB | 2.5 GB | |
| PHerc0343P, whole scan (5179 x 3289 x 3289) | 4 min | 10 min | 0.5 GB | 1.7 GB | |
| PHerc0826, 8064 to 10368, crushed | 21 min | 51 min | 2.5 GB | 2.8 GB | |
| PHercMAN5, whole scroll (7910 x 4374 x 4374) | 12 min | 31 min | 1.4 GB | 2.2 GB | |
| PHerc0175A, six slabs, on a desktop (Ryzen 7 5700X) | 4.2 h | 9.9 h | not kept | 3.1 GB | other work ran in between |

- **Memory by threads**, on a block of 1024³ voxels (0139-t1): 0.54 GB with 1 thread, 0.81 with 2, 1.35 with 4. A slab across a scroll takes more, see the table; with 4 threads we measured only blocks.
- The time grows in proportion to the volume that holds papyrus. The solve keeps a few numbers for every piece of the scroll. We tested that part with 16,128 slices (31 million pieces, the PHerc0826 slab stacked seven times, with ready winding numbers): 1.3 GB.
- `out/cost.json` adds up all starts of a run (seconds, processor seconds, bytes read, peak memory, `starts`), also the ones that were killed.
