# eval: every number of the ink README, one command each

Run from the folder `ink/`. Everything is read from public addresses and kept under `out/`; a command that is stopped goes on where it was. Two threads are enough. The scan itself is never downloaded, only the chunks under each page.

| Table in the README or in [DETAILS.md](DETAILS.md) | Command |
|---|---|
| Does it read what is written? | `python eval/accuracy.py` |
| Does it invent letters? | `python eval/accuracy.py --controls --windows 0841-w00 0139-w044 P4-155351 1447-w058-0` |
| Which model | `python eval/accuracy.py --models argus-v3 rectina-m6 reader-v3 reader-v4 ink-9um --windows 0841-214732 0139-w040 P4-143852 0841-w00 0841-022814 1447-w058-0 1447-w058-1 1447-w060-0 1447-w060-1` |
| Same page, other runtimes | `python eval/accuracy.py --windows 0841-w00 --models rectina-m6 --tile 256 --overlap 0.25`, then with `--precision f32`, then with `ONEDNN_MAX_CPU_ISA=AVX2` in front, then with `--models rectina-m6-int8.onnx` (from [vesuvius-lite-onnx](https://huggingface.co/archie-fox/vesuvius-lite-onnx), needs `pip install onnxruntime`) |
| Is a sheet traced on a processor good enough to read? | for each block: `python ../sheets/bench/crop.py BLOCK`, trace it with `python ../sheets/sheets.py ...`, then `python eval/sheets_vs_published.py cut BLOCK --sheets FOLDER` and `... read BLOCK`; at the end `... compare BLOCK BLOCK ...` |
| Which side is written? | `python eval/sheets_vs_published.py sides BLOCK` for the traced sheets, then `python eval/sides.py axis`, `... groups`, `... single` |
| Distance between windings, ink of the neighbours in the controls | unzip `*_tifxyz_labels.zip` of [herculaneum-strips](https://huggingface.co/datasets/GreenTomato5/herculaneum-strips), then `python eval/neighbours.py spacing FOLDER`, `... leak FOLDER`, `... table` |
| Order of the layers | `python eval/layers.py` (after `accuracy.py`) |
| Cost | the reports of the runs above (`cpu_s`, `cpu_s_cm2`, `wall_s`); peak memory with `/usr/bin/time -v` |
| The first picture of the README | `python eval/two_sides.py run 1447-w058-0 P4-155351 0139-w035 0841-w00`, then `python eval/two_sides.py draw FILE.jpg 1447-w058-0 P4-155351 0139-w035 --width 460 --side 860` |
| Pictures | `python eval/figures.py label WINDOW FILE`, `... controls WINDOW FILE`, `... models WINDOW FILE --models A B`, `... traced BLOCK,BLOCK FILE`, `... winding FOLDER FILE` |

`windows.json` lists the pages with published labels: address of the mesh, rows and columns, scan, level, label, what the page was used for (`tune` or `test`) and who drew it. `meshes.json` lists the published meshes of the side test.

**How agreement is measured.** Every labelled point is put in 3-D through the published mesh and takes the value of the page pixel at the same place (2.5 voxels at most), so it does not matter how the page was flattened. Only points that the label marks as supervised count. The area under the ROC curve and the average precision are exact for the 8 bit map.

**What was held out.** Some z ranges of PHerc0139 and PHercParis4 were kept unread for a final test (`hold_out` in the lists), which was done once, on 25 December 2026: [HELDOUT.md](../../docs/HELDOUT.md). In everything on this page the tool blanks them as it reads, and labelled points there are dropped.
