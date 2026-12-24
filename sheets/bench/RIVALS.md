# How the rivals were run

All rivals read the same crop of the m7 prediction (`crop.py`) and run on the processor with two threads or two processes. Settings were chosen on the four tuning blocks only. Costs include every step from the crop to the written patches.
`rivals/run_all.sh` repeats every row.

## Official track graph (`rivals/tracks.py`)

villa `ecd2c46`, `spiral-fitting/`: `extract_surface_tracks.py --backend cpu`, `build_track_crossings.py`, `grow_track_graph.py`. The code is unchanged. One thing had to be worked around: `--slab-workers` stops with a missing `import sys`, which our script supplies from outside.

Seeds come from the longest tracks. The tool draws them blindly; our script skips tracks that a finished patch already covers, and gives explicit seeds instead of `--random-count`, which otherwise goes on until enough patches pass.

| Setting (0139-t1) | Seeds | CPU s | Coverage | Purity | Mixed |
|---|---|---|---|---|---|
| defaults: border erosion 40, top 60 %, blind seeds | 76 | not recorded (stopped by a time limit) | 0.127 | 1.000 | 0/18 |
| erosion 10, support mask, top 60 % | 60 | 207 | 0.184 | 0.999 | 0/25 |
| **erosion 10, support mask, top 10 %** | 60 | 298 | 0.354 | 0.998 | 1/39 |
| same, top 30 %, slabs twice as dense (32) | 60 | 561 | 0.450 | 0.995 | 2/40 |
| same, top 30 %, slabs 32, ribbons 8 | 30 | 386 | 0.331 | 0.986 | 1/24 |
| | 60 | 625 | 0.571 | 0.990 | 2/44 |

The two best settings then ran on all four tuning blocks with the budget of the measured blocks (440 processor seconds, checked between batches of 40 seeds). When the seeds in the longest 10 % of the tracks are used up, the script goes
on with the longest 30, 60 and 100 %.

| Tuning block | usual tracks: coverage, purity, mixed, CPU s | tracks twice as dense: coverage, purity, mixed, CPU s |
|---|---|---|
| 0139-t1 | 0.571, 0.995, 2/101, 477 | 0.674, 0.998, 1/66, 719 |
| P4-t1 | 0.479, 0.997, 1/94, 471 | 0.538, 0.998, 0/50, 580 |
| 0814-t1 | 0.297, 1.000, 0/25, 440 | 0.470, 1.000, 0/39, 446 |
| 0500P2-t1 | 0.228, 0.973, 4/26, 424 | 0.484, 0.957, 12/77, 454 |
| mean | 0.394, 0.991 | 0.542, 0.988 |

By the rule of the protocol (most coverage among the settings with purity of 99 % or more) the usual tracks are taken. The denser tracks cover more on every tuning block, so they are shown in the tables as a second row.

## Official GrowPatch (`rivals/growpatch.py`)

villa `ecd2c46`, `vc_grow_seg_from_seed` with normal grids from `vc_gen_normalgrids`, mode `seed`. Seeds are random surface voxels that no finished patch covers. The binary is the published source, linked without its graphical part.

| Setting (0139-t1) | Seeds | CPU s | Coverage | Purity | Mixed |
|---|---|---|---|---|---|
| 15 generations | 40 | 267 | 0.146 | 0.999 | 0/21 |
| **20 generations** | 20 | 225 | 0.118 | 0.999 | 0/14 |
| 30 generations | 20 | 396 | 0.172 | 0.998 | 0/14 |
| 15 generations, no normal grids | 160 | 209 | 0.020 | 0.154 | 12/12 |

Without the normal grids the patches cut across the sheets, so the grids stay, although reading them is most of the cost. On the other tuning blocks, 230 processor seconds each:

| Tuning block | 15 generations: coverage, purity, mixed | 20 generations: coverage, purity, mixed |
|---|---|---|
| 0139-t1 | 0.146, 0.999, 0/21 | 0.118, 0.999, 0/14 |
| P4-t1 | 0.154, 0.981, 2/20 | 0.112, 0.997, 0/12 |
| 0814-t1 | 0.049, 0.935, 4/7 | 0.100, 0.984, 1/6 |
| 0500P2-t1 | 0.125, 0.998, 0/6 | 0.033, 0.993, 0/4 |
| mean | 0.119, 0.978 | 0.091, 0.993 |

20 generations was taken: 15 covers more (0.119 against 0.091 on average) but its purity is 97.8 %, below the 99 % of the protocol; 20 has 99.3 %. 10 generations was tried on 0814-t1 and covered less (0.035).

Not tried: `expansion` mode, which grows from existing patches and needs a first set, and hand-placed seeds.

## ATLAS-30K (`rivals/atlas.py`)

[Qualzz20/ATLAS-30K](https://huggingface.co/datasets/Qualzz20/ATLAS-30K), read from the parquet files with range requests, clipped to the block. Nothing is run and no cost is known.
