# scroll-tools: from the scan of a closed scroll to letters, without a GPU

The Herculaneum papyri are carbonised scrolls that nobody can open. They were scanned with X-rays, and the
[Vesuvius Challenge](https://scrollprize.org) reads them on a computer. These are three tools for that work. They start from data that is already published, run on an ordinary processor and ask for no annotation.

![A piece of PHerc0139: the scan cut into sheets, and the ink on one of them](docs/demo-wide.jpg)

*What `python demo.py --wide` makes. Left: a piece of the closed scroll PHerc0139, cut into 97 sheets, each in its own colour. Right: the white sheet laid flat, with the ink in red. Nobody drew or clicked anything.
This is a showcase, not a test: `sheets/` was tuned on this part of the scroll, the ink model was trained on this scroll, and we chose a place where the writing is clear. The tests are [below](#what-was-measured).*

## Try it

You need Linux, Python 3.10 or newer, `g++` and `zlib` (`sudo apt install g++ zlib1g-dev python3-venv`). In the folder of this repository:

```bash
python3 -m venv venv && . venv/bin/activate && pip install -r requirements.txt
python demo.py
```

The demo cuts a small piece of PHerc0139 into 39 sheets, reads the ink on one of them and writes `out/demo/demo.jpg`. From a clean clone it took 66 seconds on 4 cores of a server with a fast connection, installation and downloads included, and 131 seconds on a busy one; with the ink model
held to the instructions of a laptop processor (AVX2) it takes about 15 seconds more. It downloads 0.9 GB in all (packages, prediction, scan and model), so on a line of 100 Mbit/s add a little over a minute. It needs about 2 GB of free memory.
`python demo.py --wide` makes the picture above, in 100 seconds here and with 0.7 GB more to download.

## From the scan to the letter

| step | what goes in | what comes out | tool |
|---|---|---|---|
| 1. Where is papyrus? | the scan (CT) | a surface prediction | published: `surface-m7` of the Vesuvius Challenge |
| 2. Which papyrus belongs to the same sheet? | the prediction | separate sheets | **[`sheets/`](sheets)** |
| 2b. Is there already a spiral fitted through the scroll? | the fit and the prediction | the same mesh, with its turns moved onto their own sheets | **[`restack/`](restack)** |
| 3. Is the sheet exactly on the written face? (optional) | a sheet and the scan | the sheet, moved onto the face, with holes where there is none | [`sheets/snap/`](sheets/snap) |
| 4. What is written on it? | a sheet and the scan | a flat ink map with a scale bar | **[`ink/`](ink)** |

**New volumes, December 2026.** Ten Grand Prize scrolls have new reconstructions, published only in a compressed format and in slightly different coordinates. All the tools read them, and **[`volumes/`](volumes)** moves any sheet between the first volume of a scroll and the new one, with a median error of 0.11 to 0.35 voxels: `python volumes/move.py PHerc1447 old-to-new SHEET.tifxyz OUT.tifxyz`.

Sheets are `tifxyz` folders and scans are OME-Zarr, the formats of VC3D and of the official tools, so each tool also works alone. Scans and predictions are read straight from the open data bucket, only the parts that are needed.

### `sheets/`: a surface prediction, separated into sheets

![The same letters on a traced sheet, on the published mesh and in the published label](docs/heldout_letters_PHercParis4.jpg)

*Do the sheets keep the letters? PHercParis4, a part [set aside](docs/HELDOUT.md) before we wrote any code. Left: a sheet from `sheets/`. Middle: the published mesh. Right: the published label. Same ink model, trained on this scroll. We chose places where the letters are clear.*

### `restack/`: a finished spiral fit, with every turn on its own sheet

![PHercParis4 before and after](restack/docs/PHercParis4.png)

*PHercParis4, published fit. Left: the fit cuts across sheets, so its page shows dark patches. Middle: moving each point to the nearest sheet. Right: restack. This is the window of median gain, not the best one.*

### `ink/`: the ink on a sheet, read on a processor

![PHerc0306B](ink/img/0306B.jpg)

*PHerc0306B, a scroll the ink model was not trained on, on a published mesh.*

## What was measured

| | on real data | against | where it does not win |
|---|---|---|---|
| `sheets/` | nine blocks of 1 cm from seven scrolls, drawn by lot, rules frozen first: covers **68 %** of the published reference, in 63 s of processor time per block. 14 blocks set aside before any code: **81 %** | official track graph 45 % in 471 s, GrowPatch 13 % in 513 s. Set aside: 57 % and 31 % | purity is a draw with the track graph (97.4 % against 96.8 %; set aside, 99.2 % against 98.4 %). In two unseen slabs across a scroll it is about 91 %. It fails on PHerc0841, and it misses half of the papyrus with the published letters of PHerc0306B |
| `restack/` | 59 pages of three scrolls, ink against published labels: mean AUC **0.958**, 0.918 on the fit. The whole published fit of PHerc0814 (1,167 cm², a quarter of the height of the scroll): **46.3 %** of the reference points on their own turn, 20.6 % in the fit | our own point-by-point snap: 0.922 and 33.9 % | most pages do not change (23 better, 2 worse, 34 the same), and one band of PHercParis4 gives most of the gain. Some points that were right end up wrong: 6 % to 15 % on a good fit, more on poor ones. On hand-traced fibres its lead over the snap is not significant |
| `ink/` | six pages of two scrolls that the model had not seen: mean AUC **0.84** against published labels. On our own sheets, set-aside parts: **0.92**, against 0.96 on the published meshes. 12 to 16 processor seconds per cm² on a server processor, about four times that on a laptop | the same page in ONNX Runtime with INT8: same AUC, 4 to 16 times the processor time | the model is not ours. It sometimes calls a whole area ink; the tool only marks that. Its writing score sorts pages and does not detect letters |

Each folder has its own README with every table, the bad cases, the pictures and the commands that make them again. The parts set aside have [a page of their own](docs/HELDOUT.md).

The largest scroll cut into sheets so far is PHerc0175A: 5,072 cm² in six slabs, 4.2 hours on a desktop computer, purity unknown. What we have **not** done: take a whole large scroll from the scan to the letters, or fit a spiral to the output of `sheets/`.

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
