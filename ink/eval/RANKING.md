# Which score puts writing on top? Protocol

Written on 25 December 2026, before any new score was measured on the scrolls of the test.

**Question.** A search reads thousands of windows and a person looks at the best 1 %. How much of the known writing is in there?

**Unit.** A window of 1280 x 1280 pixels, about 12 mm, read once with the defaults of `ink.py`.

**Writing.** A window that holds the centres of two or more labelled letters: boxes of [herculaneum-strips](https://huggingface.co/datasets/GreenTomato5/herculaneum-strips) (labels MIT), complete or partial, or
pieces of letter size of the published ink labels. For the three scrolls without labels: windows on the published line or rows, marked before scoring. Windows with one letter are left out.

**Not writing.** Three kinds, never mixed:
1. *front*: windows of the same scrolls, written side, without a labelled letter. Some will hold writing that nobody labelled; this counts against every score in the same way.
2. *back*: the same papyrus read from the wrong side.
3. *bad sheets*: sheets traced by `../sheets`, which cut from one winding to the next, on stretches without a labelled letter.

**Tuning:** PHerc0139, PHerc0814, PHercParis4, PHerc0500P2, PHerc0009B, PHerc1447. **Test:** PHerc0841, PHerc1451, PHerc0306B, PHerc0211, PHerc0343. The ink model was trained on none of the test scrolls. Everything is chosen on
the tuning scrolls; the test scrolls are scored once, with whatever was frozen.

**Number.** Share of the windows with writing that score above the 99th percentile of the windows without, all test scrolls together, against *front* (main number), *back* and *bad sheets*. 95 % interval: 2000 draws of whole
blocks of 1024 voxels, the same draws for every score, so that differences have an interval too.

**False alarms.** For the same scores: how many windows without writing a person has to look at per 100 cm² of papyrus, at the level that keeps half of the windows with writing, and at the level that keeps four fifths. Given for each scroll and for all.

**A score wins** if the interval of its difference to the score of today, on the main number, stays above zero, and it does not lose on *back* or *bad sheets*. Otherwise the README says that nothing won.

**Not read:** the z ranges and scrolls kept for a final test (see `hold_out` in the lists).
