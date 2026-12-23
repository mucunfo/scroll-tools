# Benchmark for sheet patches

Give it a folder of `tifxyz` patches made from the m7 prediction of a block. It returns purity, mixed patches, coverage, distance to the sheet and cost, and pictures next to the other methods. The rules are in [PROTOCOL.md](PROTOCOL.md), frozen in git before anything was measured.

```bash
pip install numpy scipy numcodecs tifffile urllib3 pillow pyarrow     # pyarrow only for ATLAS-30K
export SHEETS_BENCH_WORK=/data/sheets-bench                           # downloads and results, about 1.5 GB for all blocks

python reference.py 0139-1                  # reference of a block, from the published meshes (about 1 min, 2 GB of memory)
python crop.py 0139-1                       # the input every method gets: WORK/input/0139-1/pred.zarr
your_tool ... -o out/0139-1                 # one tifxyz folder per patch
python score.py 0139-1 mytool out/0139-1    # add --local if the coordinates are block voxels, --cost cost.json for the cost
python table.py mytool other --per-block    # all measured blocks
python figures.py 0139-1 pic mytool=out/0139-1 other=out2:local
python test_bench.py                        # checks of the ruler on made-up surfaces
```

`python cost.py cost.json step -- command...` runs a command and records processor time and peak memory of its process tree.

| File | What it does |
|---|---|
| `blocks.json`, `draw_blocks.py` | the drawn blocks and how they were drawn |
| `reference.py`, `references.json` | layer ids and trusted area from published meshes |
| `score.py`, `table.py`, `curve.py` | one block, all blocks, coverage against processor time |
| `figures.py` | one XY slice per method, and the largest patches flattened with their fibres |
| `rivals/` | the official track graph, the official GrowPatch and ATLAS-30K, run on the same blocks |

Only `role: tune` blocks may be used to set parameters.
