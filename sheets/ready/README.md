# Sheets ready to open

444 sheets, 943 cm², cut out of the published surface predictions by [sheets](..), without a GPU and without a click. One `tifxyz` folder per sheet, with a confidence map. Nothing to unpack, 52 MB.

| folder | what | sheets here | area | largest | purity of the run |
|---|---|---|---|---|---|
| `PHerc0139-7488-8640` | slices 7488 to 8640, not used for tuning | 152 | 375 cm² | 12.0 cm² | **89.7 %**, 68 of 124 judged sheets mixed |
| `PHercMAN5` | the whole scroll | 91 | 217 cm² | 10.6 cm² | **not known** |
| `PHerc0343P` | the whole scan of a fragment | 29 | 48 cm² | 2.5 cm² | 97.7 %, 7 of 43 judged sheets mixed |
| `PHerc0813-12096-13248` | slices 12096 to 13248 of a crushed scroll | 69 | 131 cm² | 6.4 cm² | **not known** |
| `PHerc0826-8064-10368` | slices 8064 to 10368 of a crushed scroll | 103 | 172 cm² | 4.6 cm² | **not known** |

**Only sheets of 1 cm² or more are here.** Left out are 5,255 smaller ones with 1,373 cm², more than half of the area of the five runs; `index.csv` lists them too.
*Purity* is the share of a sheet that stays on one winding, measured on all sheets of 0.1 cm² or more where published meshes exist: 11 % of the area of PHerc0139 and 16 % of PHerc0343P. For the sheets of 1 cm² or more alone it is 90.0 % (33 of 58 mixed) and 97.9 % (2 of 13).

## The weak point of a sheet

`confidence_p10` in `index.csv` is the confidence below which the weakest tenth of the grid points of a sheet lies; `confidence` is the mean. A high value means that no large part of the sheet hangs on thin evidence. It does not tell good sheets from bad ones reliably:

| run, sheets of 0.1 cm² or more | purity below 0.98 | purity at 0.98 or more | area at 0.98 or more |
|---|---|---|---|
| PHerc0139, 3456 to 4608, tuned here | 93.8 % | 96.9 % | 199 of 529 cm² |
| PHerc0139, 1728 to 2880 | 87.1 % | 97.5 % | 91 of 388 cm² |
| **PHerc0139, 7488 to 8640, the one in this folder** | 89.7 % | **89.1 %** | 71 of 610 cm² |
| PHerc0343P | 97.4 % | 98.2 % | 22 of 112 cm² |

**This column is not a quality filter: do not pick sheets by it.** In the slab of this folder the sheets above 0.98 are no purer than the rest (only 4 cm² above the line could be judged there). A cut at 0.98, chosen on slabs of PHerc0139, was then tried on PHerc0814 and failed: it left sheets on only 1.7 % of the published papyrus. The column only shows where the program itself was least sure.

## What is not good

- **Most of the area was not judged by anything,** and nobody has checked these surfaces by hand.
- More than half of the judged sheets of PHerc0139 mix two windings. Of the largest one, 12.0 cm², next to nothing could be judged.
- In PHercMAN5 not every sheet is papyrus: the prediction also marks the skin of the mud and the walls of some holes.
- In PHerc0813 and PHerc0826 the winding sense is [not settled](../bench/SLABS.md#the-runs): the winding numbers may run the other way. We tuned on these two scrolls by eye.
- The confidence map is not a probability of being right.

## Open them

Coordinates are voxels of level 0 of the volume named in each `meta.json`, rounded to 1.2 µm.

- **Official renderer** (tried on sheets of PHerc0139, PHercMAN5 and PHerc0343P from an earlier version of the program; it shows the fibres). `-g` is the level to read: 2 for PHercMAN5 and PHerc0343P, 0 for the others.

```bash
URL=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com
vc_render_tifxyz -v $URL/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr -s PHerc0139-7488-8640/s00001 -g 0 --scale 1 --strict-scale --tif-output s00001
```

- **VC3D** (tried with VC3D 54e1f07 of 25 December 2026 on the 450 sheets that were here before: all opened, bound to their volume. The present ones have the same format, which a test checks, but were not opened in VC3D again): *File > Open Data Catalog...*, the scroll, *Create Project...*, tick that volume, *Create and Open*. Then *File > Stores > Import from Folder...*: *tifxyz surfaces*, one of these folders, *New* for the UUID namespace, *Bind to the active volume* ticked, scale 1. New to it? [Step by step](../../docs/VC3D_QUICKSTART.md).
- **Ink:** `python ../../ink/ink.py batch PHerc0139-7488-8640 VOLUME -o out` reads them all.

## Make them again

The commands are in [SLABS.md](../bench/SLABS.md#the-runs); then `python ../bench/pack.py RUN FOLDER`. These sheets are from the program as it is in commit `ca86778`. Until 25 December 2026 this folder held 450 sheets of 0.5 cm² or more from the [program before](../bench/README.md#second-round-25-december-2026).

## Licence: CC BY-NC 4.0, not for commercial use

Made from the scans and the surface predictions (`surface-m7`) of the [Vesuvius Challenge open data](https://scrollprize.org/data), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), and published under the same licence. The MIT licence of the program does not cover these files. What was changed: the prediction was separated into sheets and turned into meshes. The Vesuvius Challenge did not check or endorse this. How to cite the data: [credits](../../README.md#credits).
