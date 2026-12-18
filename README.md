# Lights Out Blitz Solver

[![make.fun bounty](https://make.fun/badge/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765.svg)](https://make.fun/bounty/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765)
[![rank](https://make.fun/badge/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765/Akmaludien/lights-out-blitz/rank.svg)](https://make.fun/bounty/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765)
[![reward](https://make.fun/badge/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765/Akmaludien/lights-out-blitz/reward.svg)](https://make.fun/bounty/u-kin-lights-out-puzzle-blitz-fastest-exact-solver-b29c3765)

An exact solver for the make.fun Lights Out Puzzle Blitz bounty: each
input file holds several boards back to back, and for every board the
program writes a press grid that turns every light off. Among entries
that pass every hidden test, the least CPU time wins, so the solver is
built to be exact and lean.

## How it works

`main.py` (Python 3.13, standard library only) reads the one case file
in the input directory and writes the answer to the output directory.

The method is light chasing with the first row's presses as unknowns:

- Pressing row `i + 1` is forced by row `i`: it must clear every light
  rows `i - 1` and `i` leave on in row `i`. So every press row is an
  affine function of the first row.
- The linear parts depend only on the board's shape. They are computed
  once per shape, the phantom row below the board is reduced over
  GF(2), and the result is cached as a solution operator: the first
  press row is the xor of one bit vector per set bit of that phantom
  row's constant part. Free variables stay at zero, so shapes with
  several solutions still get one exact answer.
- Per board, the work is a few integer operations per row: chase the
  constant parts down, read off the first row, chase the real presses
  down. Rows are integers with the leftmost column as the most
  significant bit, so a row's neighbours are its two shifts xored.
- Thin wide boards are transposed first, keeping the unknown first
  row (and its GF(2) system) on the narrow side.

## Run it

```sh
MAKEFUN_INPUT_DIR=/path/to/input MAKEFUN_OUTPUT_DIR=/path/to/output python3 -P -s main.py
```

Without the environment variables it reads `/input` and writes
`/output`, as the grader mounts them.

## License

MIT. See `LICENSE`.
