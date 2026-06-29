"""Block interleaving so burst damage is spread across Reed-Solomon blocks.

Reed-Solomon corrects a bounded number of bad symbols *per 255-byte block*. A
fragment is a contiguous run of bytes, so losing or shifting one dumps all of
its damage into a single block and blows that block's budget while neighbours
sit idle.

Interleaving lays the encoded stream out as a matrix of ``num_blocks`` rows
(one row per RS block) and reads it out column-major. Bytes that end up adjacent
in the transmitted stream -- i.e. inside the same fragment -- are then drawn from
different rows, so a contiguous burst is sprinkled at most one-or-two symbols
into each block. The transform is a pure permutation: fully reversible and
length-preserving.
"""

from __future__ import annotations

BLOCK = 255  # Reed-Solomon codeword size used by reedsolo


def interleave(data: bytes, block: int = BLOCK) -> bytes:
    if len(data) % block:
        raise ValueError("interleave length must be a multiple of the block size")
    rows = len(data) // block
    out = bytearray(len(data))
    for r in range(rows):
        for c in range(block):
            out[c * rows + r] = data[r * block + c]
    return bytes(out)


def deinterleave(data: bytes, block: int = BLOCK) -> bytes:
    if len(data) % block:
        raise ValueError("deinterleave length must be a multiple of the block size")
    rows = len(data) // block
    out = bytearray(len(data))
    for r in range(rows):
        for c in range(block):
            out[r * block + c] = data[c * rows + r]
    return bytes(out)


def deinterleave_positions(positions: list[int], length: int, block: int = BLOCK) -> list[int]:
    """Map erasure positions from transmitted order back to encoded order."""
    rows = length // block
    if rows == 0:
        return sorted(set(positions))
    return sorted({(t % rows) * block + (t // rows) for t in positions if t < length})
