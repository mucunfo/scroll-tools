# scroll-tools: from the scan of a closed scroll to letters, without a GPU

The Herculaneum papyri are carbonised scrolls that nobody can open. They were scanned with X-rays, and the
[Vesuvius Challenge](https://scrollprize.org) reads them on a computer. These are three tools for that work. They start from data that is already published, run on an ordinary processor and ask for no annotation.

![One page of PHercParis4 on the published spiral fit, on the nearest-sheet baseline, after restack and on a mesh traced by people. The letter is broken on the first two and whole on the last two](docs/restack-letter.jpg)

*One page of the closed scroll PHercParis4. Above: the fibres of the papyrus. Below: the ink that a published model finds there, with the published label as an orange line. The published spiral fit had left its sheet here, and the letter breaks. [`restack/`](restack) puts the sheet back, and the letter is whole.
This is the page of median gain in the band where the fit was worst. On most pages the fit was already good and nothing changes.*

## What was measured

| tool, measure | before, or the best official tool | ours | where it loses |
|---|---|---|---|
| [`restack/`](restack): ink AUC, 59 pages | 0.918 on the published fit | **0.958** | the median page gains only 0.002 |
| [`sheets/`](sheets): published papyrus covered, nine blocks drawn by lot | 45 %, in 471 s | **72 %**, in 55 s | purity is a draw, 97 % each; it fails on PHerc0841. The patches of ATLAS-30K are purer and cover less |
| [`ink/`](ink): processor time for the same AUC | 3.4 s per tile, INT8 file of vesuvius-lite | **0.2 s**; 0.9 s when held to a laptop's instructions | the ink models are not ours, and they can invent ink |

AUC says how well ink is told from bare papyrus: 1 is perfect, 0.5 is chance. Every table, the bad cases and the commands are in the README of each folder. The strictest test, on papyrus [set aside](docs/HELDOUT.md) before we wrote any code, has a page of its own.

**Ready to open,** as `tifxyz`: [the repaired mesh of PHerc0814](restack/ready/PHerc0814), 1,167 cm², and [444 sheets of four scrolls and a fragment](sheets/ready), 943 cm².

## Try it

You need Linux, Python 3.10 or newer, `g++` and `zlib` (`sudo apt install g++ zlib1g-dev python3-venv`). In the folder of this repository:

```bash
python3 -m venv venv && . venv/bin/activate && pip install -r requirements.txt
python demo.py
```

The demo cuts a small piece of PHerc0139 into 49 sheets, reads the ink on one of them and writes `out/demo/demo.jpg`. From a clean clone it took 66 seconds on 4 cores of a server with a fast connection, installation and downloads included, and 131 to 187 seconds on a busy one; with the ink model
held to the instructions of a laptop processor (AVX2) it takes about 15 seconds more. It downloads 0.9 GB in all (packages, prediction, scan and model), so on a line of 100 Mbit/s add a little over a minute. It needs about 2 GB of free memory.
`python demo.py --wide` makes this picture, in 100 seconds here and with 0.7 GB more to download:

![A piece of PHerc0139: the scan cut into sheets, and the ink on one of them](docs/demo-wide.jpg)

*Left: a piece of PHerc0139 cut into 102 sheets, each in its own colour. Right: the white sheet laid flat, with the ink in red. Nobody drew or clicked anything. This is a showcase, not a test: `sheets/` was tuned on this part of the scroll, the ink model was trained on this scroll, and we chose a place where the writing is clear.*

## From the scan to the letter

| step | what goes in | what comes out | tool |
|---|---|---|---|
| 1. Where is papyrus? | the scan (CT) | a surface prediction | published: `surface-m7` of the Vesuvius Challenge |
| 2. Which papyrus belongs to the same sheet? | the prediction | separate sheets | **[`sheets/`](sheets)** |
| 2b. Is there already a spiral fitted through the scroll? | the fit and the prediction | the same mesh, with its windings moved onto their own sheets | **[`restack/`](restack)** |
| 3. Is the sheet exactly on the written face? (optional) | a sheet and the scan | the sheet, moved onto the face, with holes where there is none | [`sheets/snap/`](sheets/snap) |
| 4. What is written on it? | a sheet and the scan | a flat ink map with a scale bar | **[`ink/`](ink)** |

**New volumes, December 2026.** Ten Grand Prize scrolls have new reconstructions, published only in a compressed format and in slightly different coordinates. All the tools read them, and **[`volumes/`](volumes)** moves any sheet between the first volume of a scroll and the new one, with a median error of 0.11 to 0.35 voxels: `python volumes/move.py PHerc1447 old-to-new SHEET.tifxyz OUT.tifxyz`.

Sheets are `tifxyz` folders and scans are OME-Zarr, the formats of VC3D and of the official tools, so each tool also works alone. Scans and predictions are read straight from the open data bucket, only the parts that are needed.

![The same letters on a sheet cut by our tool, on the published mesh and in the published label](docs/heldout_letters_PHercParis4.jpg)

*Do the sheets keep the letters? PHercParis4, a part set aside before we wrote any code. Same ink model on both meshes, trained on this scroll. We chose places where the letters are clear.*

What we have **not** done: take a whole large scroll from the scan to the letters, or fit a spiral to the output of `sheets/`. The largest scroll cut into sheets so far is PHerc0175A, 11 cm tall, in six slabs, 4.2 hours on a desktop computer; its purity is not known.

## Open the results in VC3D

Sheets of all three tools, and the ink maps, open in the window of [VC3D](https://github.com/ScrollPrize/villa/tree/main/volume-cartographer), the program of the Vesuvius Challenge. These are the steps we took, with VC3D 54e1f07 of 25 December 2026, built from source on Ubuntu 24.04:

1. **The scan.** *File > Open Data Catalog...* (it comes up by itself on the first start), choose the scroll, *Create Project...*, tick the scan the sheets were made on, *Create and Open*. The scan is streamed, not downloaded.
2. **The sheets.** *File > Stores > Import from Folder...*: *tifxyz surfaces*, the folder that holds the sheets, *New* next to *UUID namespace*, *Bind to the active volume* ticked, *Scale* 1, *OK*.
3. **Look.** *Volume Package* in the bar at the bottom lists them; click a name and the sheet is drawn from the scan. Ctrl+click on the sheet takes the slices to that point, where every sheet is a line on the papyrus. *Viewer Controls* makes the lines thicker.
4. **The ink.** `python ink/overlay.py` turns ink maps into a volume; attach it and choose it under *Overlay* ([how](ink/README.md#the-ink-in-vc3d)).

New to VC3D? [From nothing to one of our sheets, in 10 minutes](docs/VC3D_QUICKSTART.md). What it looks like: [`sheets/`](sheets/README.md#open-the-sheets-in-vc3d), [`restack/`](restack/README.md#open-it-in-vc3d), [`ink/`](ink/README.md#the-ink-in-vc3d). **Sheets written before 25 December 2026 do not open:** VC3D refuses all of them, for a field in `meta.json` (`sheets/`) or the number type of `turn_shift.tif` (`restack/`).
For `sheets/`, run the same `sheets.py` command again on the same folder; it does not solve again if its `work` folder is still there. Take the mesh of PHerc0814 again from this repository. For your own older output of `restack/`, change the number type in place:

```bash
python -c "import glob, sys, tifffile as t; [t.imwrite(f, t.imread(f).astype('i4'), compression='zlib') for f in glob.glob(sys.argv[1] + '/**/turn_shift.tif', recursive=True)]" OUT
```

We did not try other versions of VC3D, the ready-made packages, Windows or macOS.

## Credits

- **Scans, predictions, meshes, labels:** Vesuvius Challenge open data and its contributors, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Please cite: Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone,
  Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri.*
- **Older PHercParis4 segments and labels** come from scans of the EduceLab-Scrolls dataset: Parsons, Parker, Chapman, Hayashida, Seales (2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT.* [arXiv:2304.02084](https://doi.org/10.48550/arXiv.2304.02084).
- **Surface prediction:** [`surface_m7`](https://huggingface.co/scrollprize/surface_m7_nnunet), Vesuvius Challenge, Apache 2.0.
- **Ink models**, all MIT: [Argus V3](https://huggingface.co/ruiconte/argus-v3) (the default), [Rectina](https://huggingface.co/evilaliv3/rectina), [Reader V3](https://huggingface.co/domenicor046/reader-v3) and [V4](https://huggingface.co/domenicor046/reader-v4), [ink_9um](https://huggingface.co/scrollprize/ink_9um).
- **Spiral fits used by `restack/`:** the published PHercParis4 fit of the Vesuvius Challenge, and the winding meshes of [GreenTomato5](https://huggingface.co/datasets/GreenTomato5/herculaneum-winding-meshes), CC BY-NC 4.0.
- **Compared with:** the track graph, GrowPatch and paper snap of [villa](https://github.com/ScrollPrize/villa), the patches of [ATLAS-30K](https://huggingface.co/datasets/Qualzz20/ATLAS-30K) (MIT), and [vesuvius-lite](https://huggingface.co/archie-fox/vesuvius-lite-onnx) (MIT).
- The code was written with Claude, an AI model by Anthropic, as the commit messages say.

## Licence

Code: [MIT](LICENSE). Pictures and meshes made from the scans keep the licence of the data, CC BY-NC 4.0.
