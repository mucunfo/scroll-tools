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

## Fixed on 25 December, 17:55 UTC, before any score was computed on a test scroll

- Windows on the published lines, by row and column of 1280 px steps from the corner of the mesh. PHerc0306B: (1,2), (1,3). PHerc0343: (0,2), (0,3). PHerc0211: (0,0), (0,2), (0,3). Left out because a line only ends there or the
  row is doubtful: PHerc0306B (1,1), (1,4); PHerc0343 (0,0), (0,1), (0,4); PHerc0211 (0,1), (0,4). The other windows of PHerc0306B and PHerc0343 count as without writing.
- Reading everything takes days, so PHerc0841 is a random sample: 80 windows with letters (drawn from 211) and 120 without (from 1712 near labelled papyrus), seed 5. PHerc1451 has 11 labelled boxes and is not read.
- The work stops at 19:50 UTC. If no score has won by then, that is the result.

Added at 18:30 UTC, seen on the tuning pages, test scrolls still not scored: on PHercParis4 the best "front" windows without a label are full of clear letters that nobody labelled. Published labels cover parts of a page. So front windows of
the pages with published labels (PHercParis4, PHerc0009B, PHerc0500P2) and of PHerc0139 do not count as "without writing" while tuning. The same will be true of some windows of PHerc0841; *back* is the clean comparison there.

## Frozen on 25 December, 18:50 UTC, test scrolls still not scored

Tried on the tuning scrolls, each time with the scored scroll left out of the training: a small convolutional network that looks for letters in the ink map (35 thousand weights; four ways to turn its map into one number), trees on
hand-made cues (size, width of the stroke, elongation, holes, strokes along or across the fibres, contrast, ink on the other side, neighbours in the same row), and sums of them with the score of today. That is nine scores for one choice.

1. **The score to test:** log-odds of the mean of the 40 highest values of the letter network + 0.8 x score of today. Network: two seeds, 2000 steps, trained on all tuning scrolls that were read.
2. **The same, trained on labels that may be passed on** (herculaneum-strips, MIT: PHerc0814 and PHerc0139). Only this one could be shipped.

Only number 1 decides whether something won. Everything else is reported as a second look.

## Result, 25 December, 19:31 UTC. Scored once

**By the rule above nothing won.** The letter network with the score of today puts 21 % of the known writing in the best 1 %, today's score 16 %; the interval of the difference (-4 to +23 points) includes zero. With 143 windows the best
1 % is two windows, so this number was too coarse to decide, and we should have seen that before.

38 windows with writing (31 of PHerc0841, 3 of PHerc0211, 2 each of PHerc0343 and PHerc0306B). 95 % intervals in brackets.

| Against | Score | Known writing in the best 1 % | False alarms per 100 cm², half of the writing kept | four fifths kept |
|---|---|---|---|---|
| front, 143 windows | today | 16 % [5, 29] | 15 [8, 24] | 30 [21, 40] |
| | **1. network + today** | 21 % [8, 42] | 7 [2, 11] | 18 [7, 27] |
| | 2. the same, open labels only | 11 % [3, 33] | 12 [3, 20] | 21 [13, 29] |
| back, 245 windows | today | 39 % [26, 67] | 1 [0, 5] | 9 [4, 17] |
| | **1. network + today** | 89 % [79, 100] | 0 [0, 0] | 0 [0, 1] |
| | 2. the same, open labels only | 89 % [74, 97] | 0 [0, 0] | 0 [0, 2] |
| bad sheets, 141 sheets, 82 cm² | today | 0 % [0, 12] | 38 [19, 66] | 72 [48, 106] |
| | **1. network + today** | 8 % [0, 17] | 19 [15, 25] | 43 [21, 66] |
| | 2. the same, open labels only | 8 % [0, 20] | 27 [16, 49] | 49 [30, 73] |

- **A second look, not the test:** score 1 halves the false alarms against today, and there the interval of the difference stays on the good side of zero for fronts at both levels, and for bad sheets at four fifths. It would be worth a
  larger test on scrolls that are not in this one.
- Against the wrong side of the same papyrus the gain is large (39 to 89 %), for score 2 as well. But that job has the side test of `ink.py`.
- **Nothing is shipped.** Score 1 was trained on labels that are CC BY-NC or without a stated licence. Score 2 may be passed on, but does not win on fronts.
- On traced sheets every score still gives many false alarms: 19 per 100 cm² for the best one, at the price of losing half of the writing.
- "Without writing" means that nobody labelled a letter there. Some of these windows may hold letters.
- Bad sheets come from three blocks of one scroll (PHerc0841), 0.3 to 1.1 cm² each, and are compared with windows of up to 1.4 cm². PHerc1451 was not read. The training and scoring scripts are not in the repository.
