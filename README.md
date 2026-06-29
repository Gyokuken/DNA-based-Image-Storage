# DNA Storage Lab

Encode an image into synthetic DNA, scramble it with simulated sequencing/storage
errors, and watch error-correcting code rebuild it. There are two ways to run it:

- **`docs/` — a static, client-side web app** (recommended). The whole pipeline
  runs in the browser in JavaScript, so it deploys to **GitHub Pages** with no
  server. This is the educational, fixed-parameter version: upload an image, hit
  run, see the metrics and an explanation of how each error type is modelled.
- **The Python FastAPI backend** (`main.py` + modules) — the original API with
  adjustable parameters and step-by-step endpoints.

Both share the same pipeline design: constraint-aware base coding, Reed–Solomon
ECC with **erasures**, cross-block **interleaving**, fragmentation into oligos,
and a per-base error simulator. On decode, each oligo is placed back by index;
any oligo that is lost or whose length changed (an insertion/deletion) is
replaced by a same-length placeholder and reported to the decoder as an erasure.
That keeps a single damaged oligo from frame-shifting everything downstream, so
strand loss and indels are recoverable — not just substitutions.

## The web app (GitHub Pages)

The static app lives entirely in [`docs/`](docs/) (`index.html` + `dna.js`).

**View locally** — ES modules need to be served over HTTP, so open it through a
static server rather than `file://`:

```powershell
python -m http.server 8137 --directory docs
# then open http://127.0.0.1:8137
```

**Deploy to GitHub Pages**

1. Push this repo to GitHub.
2. Settings → **Pages** → Source: **Deploy from a branch**.
3. Branch: `main`, folder: **`/docs`**. Save.
4. The site goes live at `https://<you>.github.io/<repo>/`.

Nothing else is required — there is no build step and no backend. (Three.js for
the background helix loads from a CDN; if it's blocked the tool still works, just
without the animated background.)

The simulation parameters are intentionally **locked** in the web app so it
behaves consistently; they live in `DEFAULTS` at the bottom of `docs/dna.js`.
Run the pipeline's self-tests with:

```powershell
node docs/test_dna.mjs
```

## The Python API (optional)

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
uvicorn main:app --reload
```

Open `http://127.0.0.1:8000/` for the server-rendered page or
`http://127.0.0.1:8000/docs` for the interactive API.

- `POST /simulate`: multipart image/file plus optional simulation settings; runs the complete pipeline.
- `POST /step`: use `stage=encode` with a file, then reuse the returned `pipeline_id` for `fragment`, `simulate`, and `decode`.
- `GET /stats/{pipeline_id}`: returns statistics for an existing in-memory pipeline.

Rates are decimal probabilities (`0.01` means 1%). Raise `parity_bytes` (16–128)
to survive more damage at the cost of more bases. Step sessions are in memory and
reset when the server restarts.
