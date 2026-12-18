#!/usr/bin/env python3
"""Futoshiki Blitz: fastest inequality grid solver.

Reads the batch from the only file in $MAKEFUN_INPUT_DIR (fallback /input)
and writes solved grids to the matching .out file in $MAKEFUN_OUTPUT_DIR
(fallback /output).

Method: bitmask domains per cell with
  * transitive inequality bounds (longest chain below/above each cell),
  * arc consistency on every inequality (a < b prunes a >= max(b),
    b <= min(a), carried through empty cells),
  * singleton elimination across row/column peers,
  * hidden singles in every row and column,
  * MRV branching (smallest domain first).
Propagation runs to a fixed point before every branch, so search only
starts once logic is exhausted.
"""
import os
import sys
from pathlib import Path

sys.setrecursionlimit(10000)

# Tables for masks up to 8 bits (values 1..8 -> bits 0..7).
POP = [bin(i).count("1") for i in range(256)]
MINV = [0] * 256  # smallest value in mask (1-based), 0 if empty
MAXV = [0] * 256  # largest value in mask
BITS = [[] for _ in range(256)]
for _m in range(256):
    _vs = [v + 1 for v in range(8) if _m >> v & 1]
    BITS[_m] = _vs
    if _vs:
        MINV[_m] = _vs[0]
        MAXV[_m] = _vs[-1]
# LT[v]: mask of values < v ; GT[v]: mask of values > v (v in 1..9)
LT = [0] * 10
GT = [0] * 10
for _v in range(1, 10):
    LT[_v] = (1 << (_v - 1)) - 1
    GT[_v] = 0xFF ^ ((1 << _v) - 1)


class Puzzle:
    __slots__ = ("n", "cells", "peers", "less", "greater", "units",
                 "givens", "ineqs")

    def __init__(self, n, givens, ineqs):
        self.n = n
        self.cells = n * n
        peers = [[] for _ in range(self.cells)]
        for r in range(n):
            for c in range(n):
                i = r * n + c
                peers[i] = [r * n + cc for cc in range(n) if cc != c] + \
                           [rr * n + c for rr in range(n) if rr != r]
        self.peers = peers
        self.less = [[] for _ in range(self.cells)]     # cells that must be < i
        self.greater = [[] for _ in range(self.cells)]  # cells that must be > i
        for a, b in ineqs:  # a < b
            self.greater[a].append(b)
            self.less[b].append(a)
        self.units = [[r * n + c for c in range(n)] for r in range(n)] + \
                     [[r * n + c for r in range(n)] for c in range(n)]
        self.givens = givens
        self.ineqs = ineqs


def initial_domains(pz):
    n = pz.n
    full = (1 << n) - 1
    dom = [full] * pz.cells
    for i, g in enumerate(pz.givens):
        if g:
            dom[i] = 1 << (g - 1)
    # Transitive bounds: lo[i] = 1 + longest chain of cells below i,
    # hi[i] = n - longest chain above i.  Relax until stable (the
    # inequality graph of a solvable puzzle is acyclic).
    lo = [1] * pz.cells
    hi = [n] * pz.cells
    changed = True
    while changed:
        changed = False
        for a, b in pz.ineqs:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
    for i in range(pz.cells):
        dom[i] &= ((1 << hi[i]) - 1) ^ ((1 << (lo[i] - 1)) - 1)
        if not dom[i]:
            return None
    return dom


def propagate(pz, dom, queue):
    """Run constraint propagation to a fixed point.  Mutates dom.
    Returns False on contradiction."""
    peers, less, greater, units = pz.peers, pz.less, pz.greater, pz.units
    in_queue = [False] * pz.cells
    stack = []
    for i in queue:
        if not in_queue[i]:
            in_queue[i] = True
            stack.append(i)
    while True:
        while stack:
            i = stack.pop()
            in_queue[i] = False
            d = dom[i]
            if not d:
                return False
            if d & (d - 1) == 0:  # singleton: eliminate from peers
                nd_bit = ~d
                for j in peers[i]:
                    dj = dom[j]
                    if dj & d:
                        dj &= nd_bit
                        if not dj:
                            return False
                        dom[j] = dj
                        if not in_queue[j]:
                            in_queue[j] = True
                            stack.append(j)
            # i < g  =>  g > min(i);  l < i  =>  l < max(i)
            gt = GT[MINV[d]]
            for g in greater[i]:
                dg = dom[g]
                nd = dg & gt
                if nd != dg:
                    if not nd:
                        return False
                    dom[g] = nd
                    if not in_queue[g]:
                        in_queue[g] = True
                        stack.append(g)
            lt = LT[MAXV[d]]
            for l in less[i]:
                dl = dom[l]
                nd = dl & lt
                if nd != dl:
                    if not nd:
                        return False
                    dom[l] = nd
                    if not in_queue[l]:
                        in_queue[l] = True
                        stack.append(l)
        # Hidden singles: a value that fits in only one cell of a unit.
        assigned = False
        for unit in units:
            for v in range(pz.n):
                bit = 1 << v
                spot = -1
                count = 0
                for i in unit:
                    if dom[i] & bit:
                        count += 1
                        spot = i
                        if count > 1:
                            break
                if count == 0:
                    return False
                if count == 1 and dom[spot] != bit:
                    dom[spot] = bit
                    if not in_queue[spot]:
                        in_queue[spot] = True
                        stack.append(spot)
                    assigned = True
        if not assigned:
            return True


def solve(pz):
    dom = initial_domains(pz)
    if dom is None:
        return None
    if not propagate(pz, dom, range(pz.cells)):
        return None
    return search(pz, dom)


def search(pz, dom):
    # MRV: branch on the smallest non-singleton domain.
    best = -1
    best_pop = 99
    for i, d in enumerate(dom):
        p = POP[d]
        if 1 < p < best_pop:
            best_pop = p
            best = i
            if p == 2:
                break
    if best < 0:
        return dom
    for v in BITS[dom[best]]:
        trial = dom[:]
        trial[best] = 1 << (v - 1)
        if propagate(pz, trial, (best,)):
            got = search(pz, trial)
            if got is not None:
                return got
    return None


def main() -> None:
    in_dir = Path(os.environ.get("MAKEFUN_INPUT_DIR", "/input"))
    out_dir = Path(os.environ.get("MAKEFUN_OUTPUT_DIR", "/output"))
    inputs = sorted(p for p in in_dir.iterdir() if p.is_file())
    if not inputs:
        raise SystemExit(f"no input file in {in_dir}")
    src = inputs[0]
    nums = list(map(int, src.read_bytes().split()))
    pos = 0
    t = nums[pos]; pos += 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]; k = nums[pos + 1]; pos += 2
        givens = nums[pos:pos + n * n]; pos += n * n
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]; pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        pz = Puzzle(n, givens, ineqs)
        sol = solve(pz)
        if sol is None:
            raise SystemExit("puzzle has no solution")
        for r in range(n):
            out_lines.append(" ".join(str(MINV[sol[r * n + c]]) for c in range(n)))
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / (src.stem + ".out")).write_text("\n".join(out_lines) + "\n")
    print(f"solved {t} puzzle(s)")


if __name__ == "__main__":
    main()
