[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/ciqqqs-stack/makefun-dec18-futoshiki/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/ciqqqs-stack/makefun-dec18-futoshiki/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

# Futoshiki Blitz: Fastest Inequality Grid Solver

Solves batches of N×N Futoshiki puzzles (N = 4..8, up to 32 per batch): Latin-square rows/columns, givens kept, every inequality honoured.

## How it works

Bitmask domains per cell, propagated to a fixed point before any branching:

- **Transitive inequality bounds** — each cell's domain is clipped by the longest chain of cells forced below/above it, so bounds carry through empty cells.
- **Arc consistency** — `a < b` prunes `a >= max(b)` and `b <= min(a)` whenever either side shrinks.
- **Singleton elimination** across row/column peers.
- **Hidden singles** in every row and column.
- **MRV branching** on the smallest remaining domain, with precomputed popcount/min/max/bit tables for masks up to 8 bits.

## Usage

Reads the batch from the only file in `$MAKEFUN_INPUT_DIR` (fallback `/input`) and writes solved grids, N lines of N space-separated numbers per puzzle, to the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (fallback `/output`).

```bash
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 main.py
```

Referral code: jp78xf82

## License

MIT
