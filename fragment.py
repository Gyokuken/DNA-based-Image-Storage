"""DNA fragmentation, indexing, checksums, and ordered assembly."""

from __future__ import annotations

from dataclasses import asdict, dataclass

from ecc import crc32, verify_crc


@dataclass(slots=True)
class Fragment:
    index: int
    total: int
    payload: str
    checksum: str = ""
    mutations: int = 0

    def to_dict(self) -> dict:
        return asdict(self)

    def display(self) -> str:
        width = max(4, len(str(self.total)))
        return f"{self.index + 1:0{width}d}|{self.payload}|{self.checksum}"


def split(dna: str, fragment_size: int = 120) -> list[Fragment]:
    if fragment_size < 8:
        raise ValueError("fragment_size must be at least 8 bases")
    chunks = [dna[i : i + fragment_size] for i in range(0, len(dna), fragment_size)]
    total = len(chunks)
    return [Fragment(index=i, total=total, payload=chunk) for i, chunk in enumerate(chunks)]


def add_index(fragments: list[Fragment]) -> list[Fragment]:
    """Indices are native Fragment fields; this validates and normalizes them."""
    total = len(fragments)
    for index, item in enumerate(fragments):
        item.index = index
        item.total = total
    return fragments


def add_checksum(fragments: list[Fragment]) -> list[Fragment]:
    for item in fragments:
        item.checksum = crc32(item.payload)
    return fragments


def valid_fragments(fragments: list[Fragment]) -> list[Fragment]:
    return [item for item in fragments if verify_crc(item.payload, item.checksum)]


def assemble(fragments: list[Fragment], require_all: bool = True) -> str:
    if not fragments:
        raise ValueError("No fragments available for assembly")
    ordered = sorted(fragments, key=lambda item: item.index)
    expected = ordered[0].total
    indices = {item.index for item in ordered}
    if require_all and indices != set(range(expected)):
        missing = sorted(set(range(expected)) - indices)
        raise ValueError(f"Cannot assemble: missing fragment indices {missing}")
    return "".join(item.payload for item in ordered)


def assemble_with_erasures(
    data_fragments: list[Fragment], geometry: list[Fragment]
) -> tuple[str, list[int]]:
    """Rebuild the full DNA string slot by slot using the original geometry.

    A fragment keeps its place only if it is present and still the expected
    length. Missing or length-shifted fragments (lost strands and indels) are
    replaced by a same-length placeholder so every downstream fragment keeps its
    original base offset, and those positions are reported as erasures for the
    decoder to fill in.

    Substitutions leave the length intact, so a substituted fragment is passed
    through unchanged and its byte errors are left for Reed-Solomon to correct
    directly -- far cheaper than erasing the whole fragment over a single base.

    Returns the reconstructed DNA and the sorted list of unreliable base
    positions.
    """
    if not geometry:
        raise ValueError("No fragments available for assembly")
    total = geometry[0].total
    clean_by_index = {item.index: item for item in geometry}
    data_by_index = {item.index: item for item in data_fragments}

    parts: list[str] = []
    erased_bases: list[int] = []
    cursor = 0
    for index in range(total):
        clean = clean_by_index.get(index)
        if clean is None:
            raise ValueError(f"Missing geometry for fragment {index}")
        expected_len = len(clean.payload)
        item = data_by_index.get(index)
        trusted = item is not None and len(item.payload) == expected_len
        if trusted:
            parts.append(item.payload)
        else:
            parts.append("A" * expected_len)
            erased_bases.extend(range(cursor, cursor + expected_len))
        cursor += expected_len
    return "".join(parts), erased_bases

