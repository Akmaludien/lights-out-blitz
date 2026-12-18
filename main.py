"""Exact Lights Out solver.

Light chasing with the first row's presses as unknowns.

Pressing row i + 1 is forced by row i: it must clear every light that
rows i - 1 and i leave on in row i.  So with the first press row x
unknown, every later press row is an affine function of x.  The
constant parts depend on the board; the linear parts depend only on
the board's shape, so they are computed once per shape and cached.

For a shape (h rows, w columns) the cache holds, for the phantom
press row h below the board (which must come out zero), a solution
operator: x is the xor of one w-bit vector per set bit of that row's
constant part.  It comes from reducing the phantom row's equations
over GF(2) once, free variables set to zero, so boards whose shape
has several solutions still get one exact answer.

Per board the work is then a few integer operations per row: chase
the constant parts down, read off x, chase the real presses down.
Rows are w-bit integers, most significant bit = leftmost column, so
a row's neighbours are its two shifts xored together.
"""

import os

_cache = {}


def _shape(h, w):
    """Solution operator for h x w boards: (mask, columns, format)."""
    got = _cache.get((h, w))
    if got is not None:
        return got
    # Linear parts of the press rows, one mask over x per cell, all
    # w masks of a row packed into one integer of w fields of w bits:
    # field j holds cell j's mask.  Row 0 is x itself; row i + 1 is
    # forced by row i (see module docstring), with row -1 and
    # off-board neighbours zero, so a packed row steps by xoring its
    # two field shifts (the neighbours' masks) into the recurrence.
    mask = (1 << w) - 1
    full = (1 << (w * w)) - 1
    if w == 1:
        cur = 1
    else:
        step = 1 << (w - 1)
        cur = ((1 << (w * (w - 1))) - 1) // (step - 1) << (w - 1)
    prev = 0
    for _ in range(h):
        nxt = (cur ^ prev ^ (cur << w) ^ (cur >> w)) & full
        prev, cur = cur, nxt
    # cur is now the phantom row h: parity(field j of cur & x) must
    # equal the constant part's bit j.  Reduce those w equations over
    # GF(2) to reduced row echelon form, tracking each row's
    # combination of the original equations beside its mask, so a
    # pivot variable reads straight off the constant part with free
    # variables left at zero.  Rows are packed the same way, in
    # fields of 2w bits (mask low, combination high): clearing a
    # pivot variable from every other row is one broadcast xor,
    # selected by expanding the pivot column's bits to full fields.
    f = 2 * w
    field = (1 << f) - 1
    ones = ((1 << (w * f)) - 1) // field  # bit 0 of every field
    packed = 0
    for j in range(w):
        row = ((cur >> (j * w)) & mask) | (1 << (2 * w - 1 - j))
        packed |= row << (j * f)
    pivots = []
    r = 0
    for j in range(w):
        bit = 1 << (w - 1 - j)
        # Rows at or below r holding this variable, as field bits.
        holders = (packed >> (w - 1 - j)) & ones
        holders &= ~((1 << (r * f)) - 1)
        if not holders:
            continue
        piv = (holders & -holders).bit_length() - 1
        piv //= f
        if piv != r:
            a = (packed >> (r * f)) & field
            b = (packed >> (piv * f)) & field
            packed ^= (a ^ b) << (r * f) | (a ^ b) << (piv * f)
        prow = (packed >> (r * f)) & field
        holders = (packed >> (w - 1 - j)) & ones
        holders &= ~(1 << (r * f))
        if holders:
            packed ^= (prow * ones) & (holders * field)
        pivots.append((r, bit))
        r += 1
        if r == w:
            break
    # Only now are the pivot rows final: later pivots clear their
    # variable out of earlier rows, changing those combinations.
    columns = [0] * w
    for row, bit in pivots:
        combo = (packed >> (row * f + w)) & mask
        while combo:
            low = combo & -combo
            columns[low.bit_length() - 1] |= bit
            combo ^= low
    got = ((1 << w) - 1, columns, "0%db" % w)
    _cache[(h, w)] = got
    return got


def _solve(rows, h, w):
    """Press rows (w-bit ints) clearing the board rows (w-bit ints)."""
    mask, columns, _ = _shape(h, w)
    # Constant parts of the press rows, chased down from row 0 = 0.
    prev = cur = 0
    for lights in rows:
        nxt = lights ^ cur ^ prev ^ (((cur << 1) ^ (cur >> 1)) & mask)
        prev, cur = cur, nxt
    # cur is the phantom row's constant part; read off the first row.
    x = 0
    while cur:
        low = cur & -cur
        x ^= columns[low.bit_length() - 1]
        cur ^= low
    # Chase the real presses down from that first row.
    presses = [x]
    prev, cur = 0, x
    for lights in rows[:-1]:
        nxt = lights ^ cur ^ prev ^ (((cur << 1) ^ (cur >> 1)) & mask)
        presses.append(nxt)
        prev, cur = cur, nxt
    return presses


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = ""
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        tokens = fh.read().split()
    out = []
    i = 0
    n = len(tokens)
    while i < n:
        r = int(tokens[i])
        c = int(tokens[i + 1])
        i += 2
        board = tokens[i:i + r]
        i += r
        # Chase along the longer side when transposing is cheap
        # against the elimination it saves: the unknowns are the
        # first row, so a narrow board keeps that system small.
        if r < c and (c - r) * (c + r) > 2 * r * c:
            rows = [int(bytes(col), 2) for col in zip(*board)]
            presses = _solve(rows, c, r)
            spec = _shape(c, r)[2]
            lines = [format(p, spec) for p in presses]
            out.extend("".join(col) for col in zip(*lines))
        else:
            rows = [int(row, 2) for row in board]
            presses = _solve(rows, r, c)
            spec = _shape(r, c)[2]
            out.extend(format(p, spec) for p in presses)
    os.makedirs(out_dir, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        if out:
            fh.write("\n".join(out))
            fh.write("\n")


if __name__ == "__main__":
    main()
