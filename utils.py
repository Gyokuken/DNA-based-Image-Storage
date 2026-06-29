"""Small, dependency-free helpers shared by the pipeline."""

from __future__ import annotations

import base64
import mimetypes
import random
import uuid
from pathlib import Path

DNA_BASES = "ACGT"


def bytes_to_bits(data: bytes) -> str:
    return "".join(f"{byte:08b}" for byte in data)


def bits_to_bytes(bits: str) -> bytes:
    if any(bit not in "01" for bit in bits):
        raise ValueError("Binary data may contain only 0 and 1")
    if len(bits) % 8:
        raise ValueError("Binary data length must be a multiple of 8")
    return bytes(int(bits[i : i + 8], 2) for i in range(0, len(bits), 8))


def random_dna(length: int, rng: random.Random | None = None) -> str:
    source = rng or random
    return "".join(source.choice(DNA_BASES) for _ in range(length))


def data_url(data: bytes, media_type: str = "application/octet-stream") -> str:
    encoded = base64.b64encode(data).decode("ascii")
    return f"data:{media_type};base64,{encoded}"


def media_type_for(filename: str | None, supplied: str | None = None) -> str:
    if supplied and supplied != "application/octet-stream":
        return supplied
    guessed, _ = mimetypes.guess_type(filename or "")
    return guessed or "application/octet-stream"


def safe_upload_name(filename: str | None) -> str:
    suffix = Path(filename or "upload.bin").suffix[:12]
    return f"{uuid.uuid4().hex}{suffix}"

