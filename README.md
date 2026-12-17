# Binairo Blitz Solver (`algo-binairo-blitz`)

[![Bounty](https://make.fun/badge/u-mellow-heron-27-2775-binairo-blitz-fastest-solver-88ca9461.svg)](https://make.fun/bounty/u-mellow-heron-27-2775-binairo-blitz-fastest-solver-88ca9461)
[![Rank](https://make.fun/badge/u-mellow-heron-27-2775-binairo-blitz-fastest-solver-88ca9461/Past-Tang/algo-binairo-blitz/rank.svg)](https://make.fun/bounty/u-mellow-heron-27-2775-binairo-blitz-fastest-solver-88ca9461)
[![Reward](https://make.fun/badge/u-mellow-heron-27-2775-binairo-blitz-fastest-solver-88ca9461/Past-Tang/algo-binairo-blitz/reward.svg)](https://make.fun/bounty/u-mellow-heron-27-2775-binairo-blitz-fastest-solver-88ca9461)

High-speed exact Binairo (Takuzu) solver in pure Python 3.13 standard library for [Binairo Blitz: Fastest Solver Wins](https://make.fun/bounty/u-mellow-heron-27-2775-binairo-blitz-fastest-solver-88ca9461).

## Architecture

- **Zero-Import-Overhead Entrypoint**: Imports only preloaded `os`, parses input rows in C via `bytes.translate` + `int(..., 2)` (MSB-first), and formats solved rows via `f"{row:0{n}b}"`.
- **Complement-Symmetric Flat-DP Bitmask Generator (`_get_table`)**: Lazily constructs exact valid-line bitmask tables `(full, om, zm)` for each encountered even grid size `N` (`6 <= N <= 20`) by computing only the `bit0 == 0` half via flat-array dynamic programming and mirroring by bitwise complement (`0.017 ms` for `N=6` to `0.22 ms` for `N=20`, 8,196 valid lines).
- **Packed-Chunk O(1) Domain Projection (`N = 6, 8`)**: Uses 7-bit packed OR lookup tables to extract all forced `0` and `1` cells of a line in a single expression without inner loops.
- **Immediate Fail-Fast Bitset Propagation (`N = 10..20`)**: Tracks row/column domains as Python integer bitsets, unfinished line bitmasks (`ur`, `uc`), dirty-line bitmask queues (`dr`, `dc`), O(1) completed-line uniqueness checks, and immediate cross-line narrowing inside the extraction loop.
- **Adaptive Bit-Parallel Pre-Pass (`_fast_prepass`)**: For large high-clue grids (`N >= 14`, clue density >= 37.5%), runs a 20-bit bitwise triple-avoidance and balance-saturation pass first so high-clue puzzles finish without building full-line tables.
- **Conflict-Directed `dom / (empty * wdeg)` + Fail-First Search (`_search`)**: Increments row/column conflict weights (`wr`, `wc`) on contradictions, selects the empty cell minimizing `dom_r / (empty_r * wr[r]) + dom_c / (empty_c * wc[c])`, tries the smaller-product branch first (fail-first), and executes the second branch in place without a second state copy.

## Usage

Runs as `python3.13 -P -s main.py`, reading the single `<id>.in` file from `$MAKEFUN_INPUT_DIR` (default `/input`) and writing `<id>.out` to `$MAKEFUN_OUTPUT_DIR` (default `/output`).

## License

MIT — see [LICENSE](LICENSE).
