"""CRC integrity checks and Reed-Solomon forward error correction."""

from __future__ import annotations

import zlib

from reedsolo import RSCodec, ReedSolomonError


def crc32(data: bytes | str) -> str:
    raw = data.encode("ascii") if isinstance(data, str) else data
    return f"{zlib.crc32(raw) & 0xFFFFFFFF:08X}"


def verify_crc(data: bytes | str, checksum: str) -> bool:
    return crc32(data) == checksum.upper()


def rs_encode(data: bytes, parity_bytes: int = 16) -> bytes:
    if not 0 <= parity_bytes <= 128:
        raise ValueError("parity_bytes must be between 0 and 128")
    return data if parity_bytes == 0 else bytes(RSCodec(parity_bytes).encode(data))


def rs_decode(
    data: bytes, parity_bytes: int = 16, erase_pos: list[int] | None = None
) -> tuple[bytes, bool]:
    """Reed-Solomon decode. Known-bad byte positions can be passed as erasures.

    An erasure (location known, value unknown) costs half of what an unknown
    error costs, so feeding in CRC-flagged positions roughly doubles the number
    of corruptions a block can survive.
    """
    if parity_bytes == 0:
        return data, True
    try:
        decoded, _, _ = RSCodec(parity_bytes).decode(data, erase_pos=erase_pos or None)
        return bytes(decoded), True
    except ReedSolomonError:
        return data, False

