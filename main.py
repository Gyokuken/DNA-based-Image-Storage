"""FastAPI routes only; pipeline logic lives in the domain modules."""

from __future__ import annotations

import uuid
from dataclasses import dataclass, field
from pathlib import Path

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse

import encoder
import metrics
import simulator
from ecc import rs_decode, rs_encode
from fragment import Fragment, add_checksum, add_index, assemble_with_erasures, split
from interleave import deinterleave, deinterleave_positions, interleave
from utils import data_url, media_type_for

app = FastAPI(title="DNA Storage Simulator", version="1.0.0")
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)


@dataclass
class PipelineState:
    filename: str
    media_type: str
    original: bytes
    parity_bytes: int = 16
    dna: str = ""
    fragments: list[Fragment] = field(default_factory=list)
    mutated: list[Fragment] = field(default_factory=list)
    mutation_stats: dict[str, int] = field(default_factory=dict)
    recovered: bytes | None = None
    ecc_success: bool = False


SESSIONS: dict[str, PipelineState] = {}


def encode_stage(state: PipelineState) -> None:
    # Pad to a whole number of RS blocks so every block is full-width 255, which
    # keeps the interleaver's matrix rectangular. The padding is stripped on the
    # way out using the known original length.
    block_data = max(1, 255 - state.parity_bytes)
    padding = (-len(state.original)) % block_data
    encoded = rs_encode(state.original + b"\x00" * padding, state.parity_bytes)
    state.dna = encoder.encode(interleave(encoded))


def fragment_stage(state: PipelineState, fragment_size: int) -> None:
    if not state.dna:
        encode_stage(state)
    state.fragments = add_checksum(add_index(split(state.dna, fragment_size)))


def simulate_stage(
    state: PipelineState,
    fragment_size: int,
    substitution_rate: float,
    insertion_rate: float,
    deletion_rate: float,
    loss_rate: float,
    seed: int | None,
) -> None:
    if not state.fragments:
        fragment_stage(state, fragment_size)
    state.mutated, state.mutation_stats = simulator.simulate(
        state.fragments, substitution_rate, insertion_rate, deletion_rate, loss_rate, seed
    )


def erased_bytes_from_bases(erased_bases: list[int], total_bases: int) -> list[int]:
    """Map unreliable DNA base positions to byte positions in the RS stream.

    Four bases encode one byte. Constraint-aware decoding also lets a bad base
    corrupt the *next* base's symbol, so each erased base taints both its own
    byte and the following base's byte.
    """
    tainted: set[int] = set()
    for base in erased_bases:
        tainted.add(base // 4)
        if base + 1 < total_bases:
            tainted.add((base + 1) // 4)
    return sorted(tainted)


def decode_stage(state: PipelineState) -> None:
    geometry = state.fragments
    if not geometry:
        state.recovered, state.ecc_success = None, False
        return
    source = state.mutated if state.mutation_stats else state.fragments
    try:
        dna, erased_bases = assemble_with_erasures(source, geometry)
        transmitted = encoder.decode(dna)
        erase_t = [pos for pos in erased_bytes_from_bases(erased_bases, len(dna)) if pos < len(transmitted)]
        encoded = deinterleave(transmitted)
        erase_pos = deinterleave_positions(erase_t, len(transmitted))
        decoded, state.ecc_success = rs_decode(encoded, state.parity_bytes, erase_pos)
        state.recovered = decoded[: len(state.original)]
    except (ValueError, IndexError):
        state.recovered = None
        state.ecc_success = False


def response_for(state: PipelineState, pipeline_id: str) -> dict:
    recovered = state.recovered
    stats = metrics.calculate(
        state.original,
        state.dna,
        recovered,
        state.mutation_stats,
        len(state.fragments),
        len(state.mutated) if state.mutation_stats else len(state.fragments),
        state.mutated if state.mutation_stats else [],
    )
    stats["ecc_successful"] = state.ecc_success
    return {
        "pipeline_id": pipeline_id,
        "filename": state.filename,
        "original_image": data_url(state.original, state.media_type),
        "dna_sequence": state.dna,
        "fragments": [item.to_dict() | {"display": item.display()} for item in state.fragments],
        "mutated_fragments": [item.to_dict() | {"display": item.display()} for item in state.mutated],
        "recovered_image": data_url(recovered, state.media_type) if recovered is not None else None,
        "statistics": stats,
    }


INDEX_HTML = Path(__file__).parent / "index.html"


@app.get("/")
def index() -> FileResponse:
    return FileResponse(INDEX_HTML)


@app.get("/health")
def health() -> dict[str, str]:
    return {"status": "ok", "service": "DNA Storage Simulator"}


@app.post("/simulate")
async def run_simulation(
    file: UploadFile = File(...),
    fragment_size: int = Form(120),
    parity_bytes: int = Form(16),
    substitution_rate: float = Form(0.001),
    insertion_rate: float = Form(0.0),
    deletion_rate: float = Form(0.0),
    loss_rate: float = Form(0.0),
    seed: int | None = Form(None),
) -> dict:
    original = await file.read()
    if not original:
        raise HTTPException(400, "Uploaded file is empty")
    state = PipelineState(file.filename or "upload.bin", media_type_for(file.filename, file.content_type), original, parity_bytes)
    pipeline_id = uuid.uuid4().hex
    try:
        encode_stage(state)
        fragment_stage(state, fragment_size)
        simulate_stage(state, fragment_size, substitution_rate, insertion_rate, deletion_rate, loss_rate, seed)
        decode_stage(state)
    except ValueError as error:
        raise HTTPException(422, str(error)) from error
    SESSIONS[pipeline_id] = state
    return response_for(state, pipeline_id)


@app.post("/step")
async def run_step(
    stage: str = Form(...),
    file: UploadFile | None = File(None),
    pipeline_id: str | None = Form(None),
    fragment_size: int = Form(120),
    parity_bytes: int = Form(16),
    substitution_rate: float = Form(0.001),
    insertion_rate: float = Form(0.0),
    deletion_rate: float = Form(0.0),
    loss_rate: float = Form(0.0),
    seed: int | None = Form(None),
) -> dict:
    stage = stage.lower()
    if stage == "encode":
        if file is None:
            raise HTTPException(400, "The encode stage requires a file")
        original = await file.read()
        if not original:
            raise HTTPException(400, "Uploaded file is empty")
        state = PipelineState(file.filename or "upload.bin", media_type_for(file.filename, file.content_type), original, parity_bytes)
        pipeline_id = uuid.uuid4().hex
        SESSIONS[pipeline_id] = state
    elif not pipeline_id or pipeline_id not in SESSIONS:
        raise HTTPException(404, "A valid pipeline_id from the encode stage is required")
    else:
        state = SESSIONS[pipeline_id]

    try:
        if stage == "encode":
            encode_stage(state)
        elif stage == "fragment":
            fragment_stage(state, fragment_size)
        elif stage == "simulate":
            simulate_stage(state, fragment_size, substitution_rate, insertion_rate, deletion_rate, loss_rate, seed)
        elif stage == "decode":
            decode_stage(state)
        else:
            raise HTTPException(400, "stage must be encode, fragment, simulate, or decode")
    except ValueError as error:
        raise HTTPException(422, str(error)) from error
    return response_for(state, pipeline_id)


@app.get("/stats/{pipeline_id}")
def get_stats(pipeline_id: str) -> dict:
    state = SESSIONS.get(pipeline_id)
    if state is None:
        raise HTTPException(404, "Pipeline not found")
    return response_for(state, pipeline_id)["statistics"]
