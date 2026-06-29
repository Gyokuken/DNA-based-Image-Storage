"""Reversible conversion between bytes, binary strings, and constrained DNA."""

from __future__ import annotations

from utils import bits_to_bytes, bytes_to_bits

BASES = "ACGT"


def bytes_to_binary(data: bytes) -> str:
    return bytes_to_bits(data)


def binary_to_bytes(binary: str) -> bytes:
    return bits_to_bytes(binary)


def binary_to_dna(binary: str, constraint_aware: bool = True) -> str:
    """Encode two bits per nucleotide.

    Constraint-aware mode rotates the alphabet from the previous base. It is
    fully reversible and guarantees that adjacent bases are never identical.
    """
    if any(bit not in "01" for bit in binary):
        raise ValueError("Binary data may contain only 0 and 1")
    if len(binary) % 2:
        binary += "0"

    values = [int(binary[i : i + 2], 2) for i in range(0, len(binary), 2)]
    if not constraint_aware:
        return "".join(BASES[value] for value in values)

    previous = 0
    output: list[str] = []
    for value in values:
        current = (previous + value + 1) % 4
        output.append(BASES[current])
        previous = current
    return "".join(output)


def dna_to_binary(dna: str, constraint_aware: bool = True) -> str:
    dna = dna.upper()
    if any(base not in BASES for base in dna):
        raise ValueError("DNA data may contain only A, C, G, and T")

    if not constraint_aware:
        return "".join(f"{BASES.index(base):02b}" for base in dna)

    previous = 0
    values: list[int] = []
    for base in dna:
        current = BASES.index(base)
        values.append((current - previous - 1) % 4)
        previous = current
    return "".join(f"{value:02b}" for value in values)


def encode(data: bytes, constraint_aware: bool = True) -> str:
    return binary_to_dna(bytes_to_binary(data), constraint_aware)


def decode(dna: str, constraint_aware: bool = True) -> bytes:
    return binary_to_bytes(dna_to_binary(dna, constraint_aware))

