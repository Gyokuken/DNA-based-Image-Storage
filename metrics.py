"""Metrics intended for direct frontend display."""

from __future__ import annotations

from itertools import groupby

from ecc import verify_crc
from fragment import Fragment


def gc_percent(dna: str) -> float:
    return round(100 * sum(base in "GC" for base in dna) / len(dna), 3) if dna else 0.0


def homopolymer_stats(dna: str) -> dict[str, int]:
    runs = [len(list(group)) for _, group in groupby(dna)] if dna else []
    return {
        "longest_run": max(runs, default=0),
        "runs_over_3": sum(length > 3 for length in runs),
    }


def recovery_accuracy(original: bytes, recovered: bytes) -> float:
    if not original:
        return 100.0 if not recovered else 0.0
    matching = sum(a == b for a, b in zip(original, recovered))
    return round(100 * matching / max(len(original), len(recovered)), 3)


def calculate(
    original: bytes,
    dna: str,
    recovered: bytes | None,
    mutation_stats: dict[str, int],
    original_fragments: int,
    surviving_fragments: int,
    mutated_fragments: list[Fragment] | None = None,
) -> dict:
    return {
        "original_bytes": len(original),
        "dna_bases": len(dna),
        "gc_percent": gc_percent(dna),
        "homopolymers": homopolymer_stats(dna),
        "storage_density_bits_per_base": round((len(original) * 8) / len(dna), 3) if dna else 0.0,
        "fragment_count": original_fragments,
        "surviving_fragments": surviving_fragments,
        "crc_failed_fragments": sum(
            not verify_crc(item.payload, item.checksum) for item in (mutated_fragments or [])
        ),
        **mutation_stats,
        "recovery_accuracy_percent": recovery_accuracy(original, recovered or b""),
        "recovery_successful": recovered == original,
    }
