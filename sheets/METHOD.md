# How `sheets` works, and how it differs from other tools

## The six steps

The hard part is not finding papyrus. It is never joining two neighbouring turns: one wrong bridge in a scroll of hundreds of
square centimetres turns a large sheet into a mix of two.

1. **Surfels and atoms** (`src/block.cpp`, blocks of 576³ voxels). The prediction is covered with small discs, about 8 voxels apart.
   Discs that touch and lie in one plane are joined, surest first, and never two discs that see each other across a gap. The
   pieces stay small on purpose (100 discs at most), so a mistake stays small too.
2. **Evidence** between pieces: "they touch and line up" says *same sheet*; "b is the next surface along the normal of a" says
   *one winding further out*. Blocks overlap, and evidence crosses their faces.
3. **Sides and axis** are found from the data. The two sides of the papyrus are carried along the sheets, around folds, and then from sheet to
   sheet. Seen from the core of a scroll every sheet turns its back, so the axis is the place that the sheets look away from in every direction, one
   place per 400 slices. It works on crushed scrolls, where the middle of the outline is not the core. If the papyrus around the best place does not turn its back on it from every side, the core is taken to be outside the box, at the distance that the
   bend of the sheets gives. `--umbilicus` gives an axis by hand.
4. **One winding number for every piece of the scroll** (`src/graph.cpp`). A vote says how many windings lie between two pieces, corrected by
   the angle around the axis. Going against "touching" costs the same in both directions. "Next surface outwards" is one-sided: at least one winding is certain, exactly one is
   not, because the prediction misses sheets. The answer is the set of whole numbers that contradicts the least evidence. It starts from a greedy
   solution and goes down by minimum cuts, each of which moves the best set of pieces by one winding, until no set gives a gain.
   So two large areas are joined because hundreds of places agree, not because one bridge exists. Votes from places that contradict
   themselves (each block is first solved alone) weigh less, so that a break falls in the mess and not in clean sheets.
5. **When in doubt, do not join.** The solve is repeated six times with the evidence disturbed (each 256-voxel cube and each kind of vote gets
   a random weight). Where the answer moves by a winding in any rerun, the sheet is cut. And two pieces that lie face to face with the same
   winding number are never put in one sheet: no sheet passes in front of itself without its number having moved on.
6. **Flattening** (`src/export.cpp`). The discs of a sheet are laid flat as nearly isometric as possible and sampled on a regular grid.

Memory stays bounded because blocks are read one at a time and the winding numbers are solved two layers of blocks at a time, going up the scroll, with
everything below held fixed.

## How it differs from other tools

- **[ThaumatoAnakalyptor](https://github.com/ScrollPrize/villa/tree/main/deprecated/thaumato-anakalyptor)** also cuts a scroll into pieces and solves for their winding numbers on a graph. It makes its own surface points from the CT. Its README asks for an RTX 4090 with 24 GB, 196 GB of memory, 32 threads and an umbilicus drawn by hand, and
  its folder in the official repository is now under `deprecated/`. sheets starts from the published prediction, finds the axis itself and needs about 2 GB and no GPU. It leaves a sheet cut where the evidence is unsure and does not stitch the scroll into one surface.
- **The official [spiral fit](https://github.com/ScrollPrize/villa/tree/main/spiral-fitting)** bends one spiral until it passes through patches, points, fibres and tracks, so it gives one continuous surface, also where nothing is seen. It needs those inputs and an umbilicus. sheets comes one step earlier: its sheets could be such patches. We did not
  try that.
- **The official track graph and GrowPatch** do the same job as sheets, and the table above compares them.

Neither ThaumatoAnakalyptor nor the spiral fit was run here, so this is what their documentation says and not a measured comparison.
