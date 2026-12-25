# Sheets ready to open

450 sheets, 656 cm², cut out of the published surface predictions by [sheets](..), without a GPU and without a click. One `tifxyz` folder per sheet, with a confidence map. Nothing to unpack, 44 MB.

| folder | what | sheets here | area | largest | purity |
|---|---|---|---|---|---|
| `PHerc0139-7488-8640` | slices 7488 to 8640, not used for tuning | 235 | 362 cm² | 12.3 cm² | **90.7 %**, 57 of 115 judged sheets mixed |
| `PHercMAN5` | the whole scroll | 160 | 233 cm² | 9.5 cm² | **not known** |
| `PHerc0343P` | the whole scan of a fragment | 55 | 61 cm² | 2.4 cm² | 97.7 %, 6 of 37 judged sheets mixed |

These are the sheets of 0.5 cm² or more. `index.csv` lists all sheets of the run, also the smaller ones that are not here: area, confidence, winding number, neighbours. *Purity* is the share of a sheet that stays on one winding, measured on all sheets of 0.1 cm² or more, where published meshes exist: 12 % of the area of PHerc0139 and 16 % of PHerc0343P.

## What is not good

- **Most of the area was not judged by anything,** and nobody has checked these surfaces by hand.
- About half of the judged sheets of PHerc0139 mix two windings. Of the largest one only 0.6 cm² could be judged, and less than half of that lies on one winding.
- In PHercMAN5 not every sheet is papyrus: the prediction also marks the skin of the mud and the walls of some holes.
- The confidence map is not a probability of being right.

## Open them

Coordinates are voxels of level 0 of the volume named in each `meta.json`, rounded to 1.2 µm.

- **Official renderer** (tried on a sheet of each folder; it shows the fibres). `-g` is the level to read: 0 for PHerc0139, 2 for the other two.

```bash
URL=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com
vc_render_tifxyz -v $URL/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr -s PHerc0139-7488-8640/s00001 -g 0 --scale 1 --strict-scale --tif-output s00001
```

- **VC3D** (tried with VC3D 54e1f07 of 25 December 2026: all 450 open, bound to their volume; we looked at two or three of each folder, and their lines lie on the papyrus in the slices): *File > Open Data Catalog...*, the scroll, *Create Project...*, tick that volume, *Create and Open*. Then *File > Stores > Import from Folder...*: *tifxyz surfaces*, one of these folders, *New* for the UUID namespace, *Bind to the active volume* ticked, scale 1. New to it? [Step by step](../../docs/VC3D_QUICKSTART.md). A copy of these folders from before this line was written is refused: the text field `coordinates` of `meta.json` is now `voxels_of`, nothing else has changed.
- **Ink:** `python ../../ink/ink.py batch PHerc0139-7488-8640 VOLUME -o out` reads them all.

## Make them again

The commands are in [SLABS.md](../bench/SLABS.md#the-runs); then `python ../bench/pack.py RUN FOLDER`. These sheets are from the program as it is in commit `06a4b66`; the program was [changed](../bench/README.md#second-round-25-december-2026) after that, and the present one gives more area (610 instead of 477 cm² for the slab of PHerc0139, 112 instead of 94 cm² for PHerc0343P). With the code of that commit the sheets of PHerc0139 and PHerc0343P came out the same to the byte, in 36 and 31 minutes on 2 threads of a busy machine. PHercMAN5 was not cut again.

## Licence: CC BY-NC 4.0, not for commercial use

Made from the scans and the surface predictions (`surface-m7`) of the [Vesuvius Challenge open data](https://scrollprize.org/data), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), and published under the same licence. The MIT licence of the program does not cover these files. What was changed: the prediction was separated into sheets and turned into meshes. The Vesuvius Challenge did not check or endorse this. How to cite the data: [credits](../../README.md#credits).
