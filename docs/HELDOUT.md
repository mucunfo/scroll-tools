# The parts we set aside

On 23 December 2026, before any of this code was written, we set aside whole scrolls and stretches of others: PHerc1667 (all of it), slices 44000 to 50000 of PHercParis4 (2.4 um scan) and 5229 to 6341 of PHerc0139 (9.362 um scan).
On 25 December they were read once, with [`sheets/`](../sheets) and [`ink/`](../ink) of commit `28a193d` at their defaults. Nothing was adjusted, and the result cannot be used to adjust anything. Two more parts, PHerc0332 and a stretch of PHerc0172, are still closed.

**What "set aside" does not mean.** We never developed on these places, but other stretches of PHercParis4 and PHerc0139 were used for tuning, and all the ink models in `ink/` were trained on all three scrolls. So this tests our programs, not how well the models read a new scroll. Some files that run through these parts were opened earlier to cut the parts out, or by mistake; no setting was chosen with them.

## Sheets

14 blocks: 640³ voxels in PHerc1667, 1024³ in the other two. Patches of 0.1 cm² or more, the ruler of [`sheets/bench/`](../sheets/bench). Each method got the same input, and all methods ran on the same processor within a block. The official tools were stopped at about 440 processor seconds.

**How the places were chosen.** On 23 December we drew 14 cubes of 384³ voxels by lot. Each block of the table is one of these cubes made larger around the same centre, and moved inwards where it would leave the stretch. We decided this on 25 December before any method had run on these parts (it is in our notes of that day, not in a public commit): a flat sheet across a cube of 384 has 0.14 cm², hardly more than the 0.1 cm² a patch needs to count. The cubes ran after the blocks; their scores are under the table.

| mean of 14 blocks | reference covered: mean, worst | purity: mean, worst | mixed patches | processor time |
|---|---|---|---|---|
| **sheets** | **81.4 %**, 62.3 % | 99.2 %, 97.3 % | 38 of 474 | 46 s |
| official track graph, denser tracks | 56.8 %, 35.1 % | 98.4 %, 96.4 % | 68 of 879 | 451 s |
| official track graph | 31.0 %, 6.8 % | 99.3 %, 97.7 % | 34 of 675 | 377 s |
| official GrowPatch | 31.1 %, 8.1 % | 94.9 %, 73.7 % | 74 of 305 | 494 s |

- sheets covers more than the dense track graph and than GrowPatch on 13 of the 14 blocks. **It loses 1667-f640 to both** (62 % against 69 % and 72 %).
- Purity is a draw with the two track graphs.
- The rivals took 5 to 65 times the processor time of sheets, but use less memory (up to 0.62 GB against 1.04 GB). With more time the dense track graph would cover more.
- Some blocks overlap, so these are not 14 independent tests: 0139-a and 0139-d share 53 % of their volume, P4-a and P4-d 23 %, 1667-b and 1667-c 5 %.
- PHerc1667 has no published surface prediction. We ran the official m7 model ourselves, on a processor. Checked in one cube of PHercParis4 (P4-a384): 93 % of our surface lies within 2 voxels of the published one, and 97 % of the published one within 2 voxels of ours (Dice 0.77).

Reference covered, purity, mixed patches of judged patches, processor time:

| block | sheets | track graph, dense | track graph | GrowPatch |
|---|---|---|---|---|
| 1667-a640 | 64.3 %, 99.1 %, 2/26, 16 s | 46.0 %, 96.4 %, 6/47, 443 s | 6.8 %, 100.0 %, 0/4, 262 s | 38.9 %, 73.7 %, 21/29, 449 s |
| 1667-b640 | 85.4 %, 100.0 %, 0/20, 17 s | 78.9 %, 99.9 %, 0/93, 348 s | 35.7 %, 100.0 %, 0/29, 145 s | 57.8 %, 99.3 %, 1/30, 456 s |
| 1667-c640 | 86.5 %, 99.8 %, 0/25, 20 s | 64.8 %, 99.6 %, 1/72, 424 s | 10.3 %, 100.0 %, 0/11, 216 s | 59.1 %, 96.7 %, 6/35, 512 s |
| 1667-d640 | 87.8 %, 99.8 %, 1/21, 22 s | 70.9 %, 97.4 %, 11/81, 473 s | 21.4 %, 99.7 %, 0/20, 603 s | 38.0 %, 99.6 %, 1/18, 443 s |
| 1667-e640 | 77.7 %, 99.5 %, 0/20, 15 s | 46.4 %, 98.5 %, 4/35, 490 s | 19.2 %, 99.6 %, 0/21, 312 s | 42.2 %, 93.9 %, 7/21, 442 s |
| 1667-f640 | 62.3 %, 100.0 %, 0/10, 7 s | 68.8 %, 100.0 %, 0/64, 201 s | 24.1 %, 100.0 %, 0/8, 91 s | 72.2 %, 98.6 %, 4/33, 463 s |
| P4-a1024 | 74.2 %, 98.6 %, 13/89, 80 s | 41.6 %, 97.7 %, 5/78, 489 s | 23.9 %, 99.6 %, 1/44, 444 s | 14.1 %, 92.3 %, 8/17, 527 s |
| P4-b1024 | 70.7 %, 98.3 %, 6/54, 88 s | 35.1 %, 98.6 %, 4/31, 465 s | 8.7 %, 98.1 %, 1/9, 463 s | 8.1 %, 86.1 %, 6/16, 502 s |
| P4-c1024 | 83.5 %, 97.3 %, 4/35, 71 s | 53.8 %, 96.4 %, 10/53, 511 s | 46.6 %, 98.6 %, 5/55, 448 s | 10.4 %, 98.4 %, 1/9, 585 s |
| P4-d1024 | 85.5 %, 98.8 %, 10/65, 57 s | 67.7 %, 99.4 %, 9/126, 456 s | 50.2 %, 99.5 %, 6/131, 444 s | 20.3 %, 96.8 %, 10/40, 564 s |
| 0139-a1024 | 93.1 %, 99.5 %, 0/34, 68 s | 54.8 %, 99.6 %, 1/43, 491 s | 53.4 %, 99.7 %, 2/104, 491 s | 17.4 %, 99.2 %, 1/13, 440 s |
| 0139-b1024 | 87.7 %, 99.2 %, 0/18, 67 s | 44.9 %, 96.6 %, 4/22, 481 s | 17.8 %, 97.7 %, 1/11, 443 s | 12.9 %, 99.5 %, 0/4, 537 s |
| 0139-c1024 | 88.0 %, 99.3 %, 2/41, 61 s | 58.6 %, 97.6 %, 11/103, 592 s | 49.6 %, 98.4 %, 17/172, 472 s | 21.1 %, 96.0 %, 6/30, 534 s |
| 0139-d1024 | 92.4 %, 99.8 %, 0/16, 55 s | 62.5 %, 99.4 %, 2/31, 449 s | 65.7 %, 99.8 %, 1/56, 443 s | 22.7 %, 98.5 %, 2/10, 458 s |

**Small cubes.** In the cubes as they were drawn (12 of the 14; the other two hold no published mesh) sheets covers 58 % and GrowPatch 50 %. If pieces from 0.02 cm² count, GrowPatch covers 91 %. In one cube sheets wrote nothing, and in another its purity was 54 %. It needs room: give it 640 voxels or more.

## Ink on the same letters

333 sheets (145 cm²) traced by `sheets/` were read with Argus V3, and so were the published meshes of the same papyrus. They come from eight blocks: five of the PHerc1667 blocks above, and three more that hold ink labels (two of PHercParis4, one of PHerc0139). Both are scored at the same labelled points: 22 pairs of block and segment. The two PHercParis4 blocks share 17 % of their volume.

| AUC, weighted by the labelled area compared | traced sheet | published mesh | labelled papyrus that got a sheet |
|---|---|---|---|
| **all, 22 pairs** | **0.924** | **0.956** | 79 % |
| PHerc1667, 9 | 0.878 | 0.908 | 88 % |
| PHercParis4, 11 | 0.936 | 0.969 | 77 % |
| PHerc0139, 2 | 0.878 | 0.890 | 95 % |

17 of the 22 pairs are within 0.05 of the published mesh; the worst is 0.16 below it (1667-c640). The written side was right in 92 of 93 comparisons.

![PHercParis4: the same letters on a traced sheet, on the published mesh and in the label](heldout_letters_PHercParis4.jpg)

*PHercParis4. Two places where the letters are clear, chosen by us.*

![PHerc1667: the same comparison](heldout_letters_PHerc1667.jpg)

*PHerc1667, chosen by us too. Fainter on both meshes.*

15 pages of the published meshes, mean AUC: PHerc1667 0.873 (6 pages, worst 0.791), PHercParis4 0.972 (7), PHerc0139 0.877 (2).

## Does the writing score fire where there are no letters of the page?

37 pages (15 on published meshes, 22 traced) with the control maps of `ink.py --controls`. A map passes if it scores 2.6, the lowest score of a written page in `ink/README.md` when we fixed the cut.

| control maps that pass | published meshes | traced sheets |
|---|---|---|
| wrong side or shuffled papyrus | 3 of 30 | 2 of 44 |
| half a winding above or below | **18 of 30** | **13 of 44** |
| next winding (it has letters of its own) | 13 of 30 | 13 of 44 |

- Without the next winding 36 of 148 control maps pass, and 9 of the 22 traced pages do not. **The score sorts pages. It does not detect letters.**
- 20 of the 31 "half a winding" maps that pass look like the next winding (correlation 0.5 or more with its map; checked after seeing the result). That control is not empty papyrus.
- `--controls` looks at the window with most ink, and that can be a flooded stretch: on 4 of the 15 published pages the window it chose does not pass itself.

![Control maps of four pages, with their scores](heldout_controls.jpg)

*Four of the 37 pages, with the score of each map. The last row is a flooded window.*

## Running it again

[`sheets/bench/heldout/`](../sheets/bench/heldout) has the coordinates of the blocks, of the pairs and of the pages, the scores as data, and one command for each block. It needs Linux, `make`, `g++`, `zlib`, `requirements.txt` and a clone with the whole history:

```
cd sheets/bench/heldout
python repeat.py 1667-f640            # sheets
python repeat.py --ink 1667-e640      # ink on the same letters
```

In a fresh clone, 1667-a640, 1667-f640, 0139-d1024 and P4-d1024 gave the `sheets` scores above again to the last digit, and 1667-e640 gave the same AUC for ink. The two parts that are still closed are not in that folder.
