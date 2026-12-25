# Sheet benchmark: protocol

Frozen on 2026-12-23, before any method was run on a measured block. Changes after that date are listed at the end, with the reason.

**Question.** Given the published m7 surface prediction of a scroll, how much of the papyrus does a method turn into separate sheet patches, how often does a patch slip onto the neighbouring layer, and what does it cost in processor time?

## 1. What every method gets and returns

- Input: the m7 prediction of the block (`surface-m7`, threshold 0.2, 8.6 to 9.6 µm voxel) as a local OME-Zarr, 1024³ voxels, about 1 cm wide. `crop.py` writes it. No method sees the reference or a neighbouring block.
- Output: a folder with one `tifxyz` per patch. `score.py` reads any such folder.
- ATLAS-30K is a published data set, not a run: its patches are cut to the block. It was made by its author from other inputs, with a GPU, so no cost is shown for it.

## 2. Blocks

`draw_blocks.py` drew them with seed 20261223 from a lattice of 512 voxels and wrote `blocks.json`, with every refused candidate and the reason. Corners are in voxels of the m7 prediction.

| Block | Scroll | Role | Corner z, y, x |
|---|---|---|---|
| 0139-1 | PHerc0139 | measure | 7680, 4096, 3072 |
| 0139-2 | PHerc0139 | measure | 6656, 4096, 4096 |
| P4-1 | PHercParis4 | measure | 12800, 3072, 4608 |
| P4-2 | PHercParis4 | measure | 15872, 4608, 5632 |
| 0814-1 | PHerc0814 | measure | 3072, 3584, 1024 |
| 0814-t1 | PHerc0814 | tune | 1024, 2560, 2048 |
| 0500P2-1 | PHerc0500P2 | measure | 3584, 2048, 1024 |
| 0500P2-t1 | PHerc0500P2 | tune | 3072, 2048, 2048 |
| 0343P-1 | PHerc0343P | measure | 2560, 1024, 512 |
| MANBp-1 | PHercMANBp | measure | 1024, 1536, 1536 |
| 1447-1 | PHerc1447 | measure | 13312, 2560, 4096 |
| 0139-t1 | PHerc0139 | tune | 3584, 2048, 2560 |
| P4-t1 | PHercParis4 | tune | 14848, 4096, 4096 |

- **Measured blocks** (`role: measure`): nine, two in PHerc0139, two in PHercParis4 and one in each of PHerc0814, PHerc0500P2, PHerc0343P, PHercMANBp and PHerc1447.
- **Tuning blocks** (`role: tune`): 0139-t1 and P4-t1 (the blocks our prototype was built on; P4-t1 holds the axis of the scroll, which the measured blocks may not) and one more in PHerc0814 and in PHerc0500P2. Parameters, ours and the rivals', may be set only here. PHerc0343P, PHercMANBp and PHerc1447 have no tuning block: they show what happens on a scroll nobody tuned for.
- A candidate needs 3 cm² of published mesh. It is accepted with 2 cm² or more of trusted reference (section 4), 4 or more layers of 0.1 cm² or more, and at least 40 % of its published area trusted. In the scrolls with a published axis, the axis stays 150 voxels away from the block.
- Blocks do not overlap each other. They also avoid every place our prototype or its author had looked at (`SEEN` in `draw_blocks.py`).
- Held out while the program was developed, and therefore not among these blocks: PHerc1667 and PHerc0332 whole; PHerc0139 z 5229 to 6341 (9.362 µm); PHercParis4 z 11000 to 12500 (9.6 µm). `common.py` refuses to read them. All but PHerc0332, which is still closed, were opened once on 25 December 2026, for the check in [docs/HELDOUT.md](../../docs/HELDOUT.md); [`heldout/`](heldout) repeats it.

## 3. Reference and layer ids

A reference surface is a published mesh, used where it is regular: edges within 35 % of the nominal step, neighbouring normals within 60°. Pieces under 0.02 cm² in the block are dropped (0.005 for PHercParis4). A reference point needs a CT voxel brighter than the air / papyrus threshold of the block (Otsu) within 3 voxels along the normal. **A layer id is one physical sheet inside the block.**

| Scroll | Published meshes | Layer id comes from |
|---|---|---|
| PHerc0139 | 37 wraps, w023 to w059 | the wrap number and the seam rule below |
| PHercParis4 | hand-verified patches | the published spiral fit (generation 19) under each patch: 30 % of the patch within 8 voxels of the fit, 85 % of those on one piece of it. Position is judged on the hand-verified patch only |
| PHerc0814, PHerc0500P2, PHerc0343P, PHercMANBp, PHerc1447 | all published segments | how the meshes lie on each other |

**Seam rule (PHerc0139).** A published wrap covers one turn. Where it ends, the next number starts and the papyrus goes on, so comparing numbers alone counts a correct patch as mixed. The rule uses only the first and last column of the published meshes. The turning angle grows towards the inside and the end of w(N) meets the start of w(N-1). So `layer = K - turns`, where `turns` is the number of whole turns of the unrolled angle, K = N up to w049 and K = N - 1 from w050 on, because w050 is a 120° piece between w051 and w049 and adds no turn. Checked on the reference alone: where wrap N+1 is the next surface outside wrap N, both are at the same turn in 97 to 100 % of the sampled places (60,000 samples over all wraps; exceptions: w029-w030 95 %, w041-w042 93 %, w030-w031 63 %). Section 4 removes the points where the order is wrong. **No zone around the seam is excluded.**

In PHercParis4 the fit is one continuous grid, so a layer does not end at a seam.

**Scrolls without numbers.** Two pieces of mesh are the same layer if they lie on each other (within 3 voxels) in 90 % or more of the places where they meet. They are different layers if one lies over the other somewhere in the block, up to 120 voxels away. Two pieces that lie together here and apart there contradict each other: one of them changes sheet. They are removed, worst first, until no contradiction is left. Two layers that never lie over each other have no known relation, and a patch that touches both is not held at fault; the table shows how much area that is.

## 4. Trusted reference

A reference point is **not** used to judge when
- another layer is within 8 voxels (nobody can say which one a patch is on), or
- the reference contradicts itself within 16 voxels: the same layer twice along the normal within 30 voxels, two layers within 3 voxels, or, in PHerc0139, layer numbers that fall going outwards.

Both rules look at the reference alone. Every number is also printed for the whole reference (`_all`).

## 5. Numbers

Patches are sampled every 6 voxels, and area outside the block does not count. A sample is on the reference if it lies within 4 voxels along the normal and 4 across, with normals within 60°.

- **Minimum area: 0.1 cm²** (main table). 0.02 and 0.5 cm² are also given. The official defaults are 0.3 cm² for GrowPatch and about 0.4 cm² for the track graph.
- **Judged patch:** 0.02 cm² or more on trusted reference.
- **Purity:** of the judged area, the share on the main layer of its patch. All judged patches of the block together.
- **Mixed patch:** another layer, known to be different, holds 5 % or more of its judged area and at least 0.002 cm².
- **Coverage:** share of the trusted reference area that has a patch on it whose main layer is that layer.
- **Unique area:** area with repeats counted once. A sample is a repeat if a larger patch of the same method passes within 3 voxels off the sheet and 5.4 in all.
- **Distance to the sheet:** median distance along the normal to the main layer, wherever that layer has reference within 12.6 voxels, and `off`, the share farther than 4 voxels. Published meshes sit on one face of the papyrus and the prediction runs nearer the middle, so 10 to 30 µm is normal for every method.
- **Cost:** processor seconds of all processes, including reading the block and writing the patches, and peak memory of the process tree. Two threads or two workers. The machine is shared, so wall time is not reported.

The headline is the plain mean over all measured blocks, each block with the same weight, next to the worst block. Mixed patches are also added up over all blocks.

## 6. Rules for the rivals

- `grow_track_graph.py` (villa `ecd2c46`): the official processor chain, extract_surface_tracks → build_track_crossings → grow_track_graph.
- `vc_grow_seg_from_seed` (villa `ecd2c46`, GrowPatch): growth on the prediction with normal grids made by the official `vc_gen_normalgrids` from the same crop.
- Each gets the best configuration we find on the tuning blocks, chosen by coverage among the settings with purity of 0.99 or more, or by purity if none gets there. `RIVALS.md` lists what was tried.
- Growers that start from seeds get at least **five times** the processor time of our prototype on the same block, or all the seeds they can use if that comes first. Seeds that fall on surface a finished patch already covers are skipped, which spends the time of the rival better than its own blind draw. Coverage is given against effort, so the reader sees whether more seeds would have helped.
- The same settings run on every measured block. A block where a method fails or returns nothing counts as zero coverage.

## 7. Known limits

- Published segments of PHerc0814, PHerc1447 and part of PHerc0500P2 were grown with the official tracer. They may favour GrowPatch, and they may hold sheet jumps the rules above do not see. Such a jump is charged to every method that is right there.
- Reference exists mostly where a person or a tool could already trace. Purity in the worst crushed areas stays unknown, and the trusted-reference rule leaves out layers closer than 8 voxels.
- PHerc0139 and PHercParis4 weigh more than the other scrolls (two blocks each).

## 8. Changes after the freeze

Blocks, thresholds and formulas are those of commit `96f67c9`. The reference of PHerc0139 was corrected on 24 December 2026, see the end of this list. Additions:

- **Extra blocks for ATLAS-30K** (`role: atlas`, `draw_atlas.py`, seed 20261224). The data set covers chosen windows of each scroll. Five of the nine measured blocks hold no ATLAS-30K patch and two hold almost none on the reference, so the main table says nothing about its quality. One block per scroll was drawn by the same rules among those with 5 cm² or more of ATLAS-30K. They are reported apart and do not enter the means.
- **Rivals tuned on all four tuning blocks**, not only on 0139-t1 (`RIVALS.md`). The track graph now goes on to shorter seed tracks when the longest 10 % are used up, so it always spends its budget or all its seeds.
- **A second row for the track graph** with tracks twice as dense. On the tuning blocks it covers more but its purity is 98.8 %, below the 99 % that section 6 asks for, so the rule picks the sparser one. Both rows are shown.
- **`support.py`**: share of the patch area that lies on the prediction, which needs no reference. Added after GrowPatch patches were seen to cut across sheets. It is reported apart and changes no other number.
- **Correction, 24 December 2026: the axis of PHerc0139.** The program had scaled an axis that belongs to another scan of the scroll, so it was 7 to 11 mm off. It is now carried over between the two scans, and the references of 0139-1, 0139-2, 0139-t1 and A0139 were built again. No purity of a rival moved by more than 0.8 points and no coverage by more than 1.
- **One rule of section 2 is broken.** With the right axis, the axis passes 107 voxels from block 0139-1, and the rule asks for 150. The block was kept, because it was already drawn and published. The draw used the wrong axis too, so with the right one it might have come out differently.
- **The nine blocks are no longer strictly unseen for `sheets.py`.** The correction showed that the program left 0139-1 half empty because it looked for the core inside the box. The program was changed. The change was tuned on the tuning slab only, but the need for it came from two measured blocks.
- **Two new columns**, *area judged* and *off the layer*, and **four extra blocks**, reported apart. They change no other number.
- **Second round, declared on 25 December 2026, before anything was changed or run.** On the line of text of PHerc0306B (`surface-m7` of volume 20250521133212, slices 9216 to 9921, published mesh 20261028110559) the prediction is there and the sheets are not. That line
  now counts as **tuning data**, next to the four tuning blocks and the slab 3456 to 4608 of PHerc0139. Measure there: of the points of the published mesh where the ink map of `../../ink` is above one half inside the line, the share with a sheet of 0.5 cm² or more
  within 4 voxels along the normal and 4 across, normals within 60°. The nine measured blocks are run **once**, with the code frozen in a commit, and that row goes into the table whatever it says, next to the old one.
- **Check on a second text, chosen before it was looked at:** PHercParis4, segment 20231031143852 with its published ink label, prediction voxels z 7424 to 8576, y 2560 to 4416, x 3712 to 5632. Same measure, with the published label in place of the ink map. Old and new program, once each. It holds none of the
  nine blocks and none of the tuning blocks.
- **One fix at a time, rule written on 25 December 2026 after the nine blocks were seen and before this check was run.** The nine blocks tell what all the changes do together. The eight blocks of `role: extra` and `role: atlas`, which tuned nothing, tell them apart: the old
  program, the old one with the repaired export, and that one with the cut at two reruns (`doubt=2`). A change stays only if, over these eight blocks, the mean coverage of the trusted reference goes up and the mean purity does not go down by more than 0.5 points (sheets of 0.1 cm² or more).
  The eight had been scored before with the old program. These crops hold no void, so the change that drops what lies outside the scroll cannot be judged here.
- **Together with ATLAS-30K.** `score.py` also takes several folders and scores them as one method: a reference point is covered if a patch of either set covers it, and area where the two overlap counts once.
