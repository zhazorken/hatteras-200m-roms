# Short tests of the full 200 m box

Run on a 2-core machine on December 22, 2026. They test that the grid and settings run, not that the ocean is right.

- Real: the grid, its depths (from the 2 km grid), the coast, and one day of hourly 2 km surface fields (May 15, 2018).
- Estimated: everything below the surface. Weather is a constant placeholder. No tides.

| Test | Grid | Levels | Time step | Length | Result |
|---|---|---|---|---|---|
| Whole box | 1.6 km (224 x 288) | 32 | 180 s | 23 h | stable |
| Piece A: Gulf Stream at the shelf break | real 200 m, 240 x 240 | 100 | 25 s, 50 fast steps | 2 h | stable |
| Piece B: Gulf Stream exit, 4,300 to 4,600 m deep | real 200 m, 240 x 240 | 100 | 25 s, 50 fast steps | 2 h | stable |
| Piece C: coast at Cape Hatteras, 5 to 340 m deep | real 200 m, 240 x 240 | 100 | 25 s, 50 fast steps | 2 h | stable |

The full grid also splits into 1,792 pieces and joins back exactly, after a fix to `partit` in script 01.

Speed was 1.17 million cell-steps per core per second, the same as the figure behind the core-hour estimates.

`gen.py` makes the inputs, `go.sh` builds a case, `cmp.py` compares with the 2 km surface, `stat.py` checks for bad values. Paths are those of the test machine.
