# Slabs and whole scans

Purity, pictures, time and memory of the long runs. The short version is in the [README](../README.md#slabs-and-whole-scans).

![A slice of PHerc0139 with every sheet in its own colour](../img/section_0139.jpg)

*PHerc0139, slice 4000. Left: the sheets of one run, on the CT. A colour that goes round and round is one sheet of several windings. Right: the white box, before and after. In the crushed rim the sheets are short, and some papyrus gets none. This is the slab on which the program was tuned.*

## The runs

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

*The largest sheet of the tuning slab, still rolled (red) and opened: 28.4 cm², 27 cm along the papyrus. Nobody drew, clicked or corrected anything. Where published
windings exist and can be trusted (13.1 of its 28.4 cm²), 99.7 % of it follows them. It is purer than most.*

## Slabs it had not seen

![Slices of two slabs that the program had not seen](../img/unseen_0139.jpg)

*PHerc0139, slice 2300 (above) and slice 8064 (below). Every sheet in its own colour, on the CT. Papyrus without colour got no sheet of 0.1 cm² or more: at the right and the bottom of the first slice, and in two pressed places beside the core of the second.*

![Where the sheets err](img/strip_sheet.jpg)

*Two places where our sheet (red) leaves its layer. There are also places where the published mesh is the one that errs, see [bench/](README.md#strips-and-whole-scans). How much of the missing purity is whose is not measured.*

In the white box of the second slice the prediction itself is broken: it draws pieces across the layers. Of the predicted area in 200 slices of that place, 29 % ends in a sheet of 0.1 cm² or more. In the rest of the slab it is 74 %.

## A whole scroll

![A slice of PHercMAN5 with every sheet in its own colour](../img/section_MAN5.jpg)

*PHercMAN5, slice 4000 of 7910, from a run over the whole scroll. It has no published segments, so the purity is not known. Not every line is papyrus: the prediction also marks the skin of the mud and the walls of some holes (the orange ring at the upper left), and sheets cannot tell the difference.*

## Time and memory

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
