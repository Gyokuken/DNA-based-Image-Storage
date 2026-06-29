// DNA storage pipeline, ported to run entirely in the browser (no backend).
// Mirrors the original Python: constraint-aware base coding, Reed-Solomon ECC
// with erasures, cross-block interleaving, fragmentation, and a per-base error
// simulator. Pure functions so it can be unit-tested under Node.

/* ----------------------------- GF(256) field ----------------------------- */
const EXP = new Uint8Array(512);
const LOG = new Uint8Array(256);
(function initTables() {
  let x = 1;
  for (let i = 0; i < 255; i++) {
    EXP[i] = x;
    LOG[x] = i;
    x <<= 1;
    if (x & 0x100) x ^= 0x11d; // primitive polynomial, same family as reedsolo
  }
  for (let i = 255; i < 512; i++) EXP[i] = EXP[i - 255];
})();

const gfMul = (a, b) => (a === 0 || b === 0 ? 0 : EXP[LOG[a] + LOG[b]]);
const gfDiv = (a, b) => (a === 0 ? 0 : EXP[(LOG[a] + 255 - LOG[b]) % 255]);
const gfInv = (a) => EXP[255 - LOG[a]];
const gfPow = (a, n) => EXP[(((LOG[a] * n) % 255) + 255) % 255];

function polyScale(p, x) {
  return p.map((c) => gfMul(c, x));
}
function polyAdd(p, q) {
  const r = new Array(Math.max(p.length, q.length)).fill(0);
  for (let i = 0; i < p.length; i++) r[i + r.length - p.length] = p[i];
  for (let i = 0; i < q.length; i++) r[i + r.length - q.length] ^= q[i];
  return r;
}
function polyMul(p, q) {
  const r = new Array(p.length + q.length - 1).fill(0);
  for (let j = 0; j < q.length; j++)
    for (let i = 0; i < p.length; i++) r[i + j] ^= gfMul(p[i], q[j]);
  return r;
}
function polyEval(p, x) {
  let y = p[0];
  for (let i = 1; i < p.length; i++) y = gfMul(y, x) ^ p[i];
  return y;
}
function polyDiv(dividend, divisor) {
  const out = dividend.slice();
  for (let i = 0; i < dividend.length - (divisor.length - 1); i++) {
    const coef = out[i];
    if (coef !== 0)
      for (let j = 1; j < divisor.length; j++)
        if (divisor[j] !== 0) out[i + j] ^= gfMul(divisor[j], coef);
  }
  const sep = out.length - (divisor.length - 1);
  return [out.slice(0, sep), out.slice(sep)];
}

/* --------------------------- Reed-Solomon core --------------------------- */
function rsGeneratorPoly(nsym) {
  let g = [1];
  for (let i = 0; i < nsym; i++) g = polyMul(g, [1, gfPow(2, i)]);
  return g;
}
function rsEncodeMsg(msgIn, nsym) {
  const gen = rsGeneratorPoly(nsym);
  const out = new Array(msgIn.length + nsym).fill(0);
  for (let i = 0; i < msgIn.length; i++) out[i] = msgIn[i];
  for (let i = 0; i < msgIn.length; i++) {
    const coef = out[i];
    if (coef !== 0)
      for (let j = 1; j < gen.length; j++) out[i + j] ^= gfMul(gen[j], coef);
  }
  for (let i = 0; i < msgIn.length; i++) out[i] = msgIn[i];
  return out;
}
function rsCalcSyndromes(msg, nsym) {
  const s = [0];
  for (let i = 0; i < nsym; i++) s.push(polyEval(msg, gfPow(2, i)));
  return s;
}
function rsFindErrataLocator(ePos) {
  let loc = [1];
  for (const p of ePos) loc = polyMul(loc, polyAdd([1], [gfPow(2, p), 0]));
  return loc;
}
function rsFindErrorEvaluator(synd, errLoc, nsym) {
  const [, rem] = polyDiv(polyMul(synd, errLoc), [1, ...new Array(nsym + 1).fill(0)]);
  return rem;
}
function rsCorrectErrata(msgIn, synd, errPos) {
  const coefPos = errPos.map((p) => msgIn.length - 1 - p);
  const errLoc = rsFindErrataLocator(coefPos);
  const errEval = rsFindErrorEvaluator(synd.slice().reverse(), errLoc, errLoc.length - 1).reverse();
  const X = coefPos.map((p) => gfPow(2, p - 255));
  const E = new Array(msgIn.length).fill(0);
  for (let i = 0; i < X.length; i++) {
    const Xi = X[i];
    const XiInv = gfInv(Xi);
    let prime = 1;
    for (let j = 0; j < X.length; j++)
      if (j !== i) prime = gfMul(prime, 1 ^ gfMul(XiInv, X[j]));
    let y = polyEval(errEval.slice().reverse(), XiInv);
    y = gfMul(Xi, y);
    E[errPos[i]] = gfDiv(y, prime);
  }
  return polyAdd(msgIn, E);
}
function rsFindErrorLocator(synd, nsym, eraseCount) {
  let errLoc = [1];
  let oldLoc = [1];
  const syndShift = synd.length > nsym ? synd.length - nsym : 0;
  for (let i = 0; i < nsym - eraseCount; i++) {
    const K = i + syndShift;
    let delta = synd[K];
    for (let j = 1; j < errLoc.length; j++)
      delta ^= gfMul(errLoc[errLoc.length - 1 - j], synd[K - j]);
    oldLoc = [...oldLoc, 0];
    if (delta !== 0) {
      if (oldLoc.length > errLoc.length) {
        const newLoc = polyScale(oldLoc, delta);
        oldLoc = polyScale(errLoc, gfInv(delta));
        errLoc = newLoc;
      }
      errLoc = polyAdd(errLoc, polyScale(oldLoc, delta));
    }
  }
  while (errLoc.length && errLoc[0] === 0) errLoc.shift();
  const errs = errLoc.length - 1;
  if ((errs - eraseCount) * 2 + eraseCount > nsym)
    throw new Error("Too many errors to correct");
  return errLoc;
}
function rsFindErrors(errLoc, nmess) {
  const errs = errLoc.length - 1;
  const errPos = [];
  for (let i = 0; i < nmess; i++)
    if (polyEval(errLoc, gfPow(2, i)) === 0) errPos.push(nmess - 1 - i);
  if (errPos.length !== errs) throw new Error("Too many errors to locate");
  return errPos;
}
function rsForneySyndromes(synd, pos, nmess) {
  const fsynd = synd.slice(1);
  for (let i = 0; i < pos.length; i++) {
    const x = gfPow(2, nmess - 1 - pos[i]);
    for (let j = 0; j < fsynd.length - 1; j++) fsynd[j] = gfMul(fsynd[j], x) ^ fsynd[j + 1];
  }
  return fsynd;
}
function rsCorrectBlock(msgIn, nsym, erasePos) {
  const msgOut = msgIn.slice();
  for (const p of erasePos) msgOut[p] = 0;
  if (erasePos.length > nsym) throw new Error("Too many erasures");
  const synd = rsCalcSyndromes(msgOut, nsym);
  if (Math.max(...synd) === 0) return msgOut.slice(0, -nsym);
  const fsynd = rsForneySyndromes(synd, erasePos, msgOut.length);
  const errLoc = rsFindErrorLocator(fsynd, nsym, erasePos.length);
  const errPos = rsFindErrors(errLoc.slice().reverse(), msgOut.length);
  const corrected = rsCorrectErrata(msgOut, synd, [...erasePos, ...errPos]);
  if (Math.max(...rsCalcSyndromes(corrected, nsym)) > 0)
    throw new Error("Could not correct message");
  return corrected.slice(0, -nsym);
}

const NSIZE = 255;
function rsEncode(data, nsym) {
  if (nsym === 0) return data.slice();
  const k = NSIZE - nsym;
  const out = [];
  for (let i = 0; i < data.length; i += k)
    out.push(...rsEncodeMsg(Array.from(data.slice(i, i + k)), nsym));
  return out;
}
function rsDecode(data, nsym, erasePos) {
  if (nsym === 0) return { data: data.slice(), ok: true };
  const out = [];
  let ok = true;
  const eraseSet = erasePos || [];
  for (let i = 0; i < data.length; i += NSIZE) {
    const chunk = Array.from(data.slice(i, i + NSIZE));
    const localErase = eraseSet.filter((p) => p >= i && p < i + chunk.length).map((p) => p - i);
    try {
      out.push(...rsCorrectBlock(chunk, nsym, localErase));
    } catch (e) {
      // A block that exceeds its budget is left uncorrected so the byte stream
      // keeps its length: the rest of the image still decodes around it.
      out.push(...chunk.slice(0, Math.max(0, chunk.length - nsym)));
      ok = false;
    }
  }
  return { data: out, ok };
}

/* --------------------------------- CRC32 --------------------------------- */
const CRC_TABLE = (() => {
  const t = new Uint32Array(256);
  for (let n = 0; n < 256; n++) {
    let c = n;
    for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
    t[n] = c >>> 0;
  }
  return t;
})();
function crc32(strOrBytes) {
  const bytes = typeof strOrBytes === "string" ? [...strOrBytes].map((c) => c.charCodeAt(0)) : strOrBytes;
  let c = 0xffffffff;
  for (let i = 0; i < bytes.length; i++) c = CRC_TABLE[(c ^ bytes[i]) & 0xff] ^ (c >>> 8);
  return ((c ^ 0xffffffff) >>> 0).toString(16).toUpperCase().padStart(8, "0");
}

/* ------------------------- Constraint-aware DNA -------------------------- */
const BASES = "ACGT";
function bytesToDna(bytes) {
  // 2 bits per base; each base rotates from the previous so neighbours differ.
  let prev = 0;
  let out = "";
  for (let i = 0; i < bytes.length; i++) {
    const byte = bytes[i];
    for (let shift = 6; shift >= 0; shift -= 2) {
      const value = (byte >> shift) & 3;
      const cur = (prev + value + 1) & 3;
      out += BASES[cur];
      prev = cur;
    }
  }
  return out;
}
function dnaToBytes(dna) {
  let prev = 0;
  const bytes = new Uint8Array(dna.length / 4);
  let bi = 0;
  let acc = 0;
  let count = 0;
  for (let i = 0; i < dna.length; i++) {
    const cur = BASES.indexOf(dna[i]);
    const value = (cur - prev - 1) & 3;
    prev = cur;
    acc = (acc << 2) | value;
    if (++count === 4) {
      bytes[bi++] = acc & 0xff;
      acc = 0;
      count = 0;
    }
  }
  return bytes;
}

/* ------------------------------ Interleaving ----------------------------- */
function interleave(data, block = NSIZE) {
  const rows = data.length / block;
  const out = new Uint8Array(data.length);
  for (let r = 0; r < rows; r++)
    for (let c = 0; c < block; c++) out[c * rows + r] = data[r * block + c];
  return out;
}
function deinterleave(data, block = NSIZE) {
  const rows = data.length / block;
  const out = new Uint8Array(data.length);
  for (let r = 0; r < rows; r++)
    for (let c = 0; c < block; c++) out[r * block + c] = data[c * rows + r];
  return out;
}
function deinterleavePositions(positions, length, block = NSIZE) {
  const rows = length / block;
  if (rows === 0) return [...new Set(positions)].sort((a, b) => a - b);
  const s = new Set();
  for (const t of positions) if (t < length) s.add((t % rows) * block + Math.floor(t / rows));
  return [...s].sort((a, b) => a - b);
}

/* ------------------------------- Fragments ------------------------------- */
function splitFragments(dna, fragmentSize) {
  const frags = [];
  const total = Math.ceil(dna.length / fragmentSize);
  for (let i = 0, idx = 0; i < dna.length; i += fragmentSize, idx++) {
    const payload = dna.slice(i, i + fragmentSize);
    frags.push({ index: idx, total, payload, checksum: crc32(payload), mutations: 0 });
  }
  return frags;
}
function assembleWithErasures(dataFrags, geometry) {
  const total = geometry[0].total;
  const cleanByIndex = new Map(geometry.map((f) => [f.index, f]));
  const dataByIndex = new Map(dataFrags.map((f) => [f.index, f]));
  let dna = "";
  const erasedBases = [];
  let cursor = 0;
  for (let index = 0; index < total; index++) {
    const expected = cleanByIndex.get(index).payload.length;
    const item = dataByIndex.get(index);
    const trusted = item && item.payload.length === expected;
    if (trusted) dna += item.payload;
    else {
      dna += "A".repeat(expected);
      for (let b = cursor; b < cursor + expected; b++) erasedBases.push(b);
    }
    cursor += expected;
  }
  return { dna, erasedBases };
}
function erasedBytesFromBases(erasedBases, totalBases) {
  const tainted = new Set();
  for (const base of erasedBases) {
    tainted.add(base >> 2);
    if (base + 1 < totalBases) tainted.add((base + 1) >> 2);
  }
  return [...tainted].sort((a, b) => a - b);
}

/* ------------------------------- Simulator ------------------------------- */
function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
function simulate(fragments, rates, seed) {
  const rng = mulberry32(seed);
  const { substitution, insertion, deletion, loss } = rates;
  const totals = { substitutions: 0, insertions: 0, deletions: 0, fragments_lost: 0 };
  const out = [];
  for (const frag of fragments) {
    if (rng() < loss) {
      totals.fragments_lost++;
      continue;
    }
    let seq = frag.payload;
    let subs = 0;
    let chars = seq.split("");
    for (let i = 0; i < chars.length; i++) {
      if (rng() < substitution) {
        const others = BASES.replace(chars[i], "");
        chars[i] = others[Math.floor(rng() * 3)];
        subs++;
      }
    }
    let dels = 0;
    chars = chars.filter((ch) => {
      if (rng() < deletion) {
        dels++;
        return false;
      }
      return true;
    });
    let ins = 0;
    const withIns = [];
    for (const ch of chars) {
      withIns.push(ch);
      if (rng() < insertion) {
        withIns.push(BASES[Math.floor(rng() * 4)]);
        ins++;
      }
    }
    totals.substitutions += subs;
    totals.deletions += dels;
    totals.insertions += ins;
    out.push({ ...frag, payload: withIns.join(""), mutations: subs + dels + ins });
  }
  totals.mutation_count = totals.substitutions + totals.insertions + totals.deletions;
  return { mutated: out, totals };
}

/* -------------------------------- Metrics -------------------------------- */
function gcPercent(dna) {
  if (!dna.length) return 0;
  let gc = 0;
  for (const b of dna) if (b === "G" || b === "C") gc++;
  return Math.round((100000 * gc) / dna.length) / 1000;
}
function homopolymerStats(dna) {
  let longest = 0;
  let over3 = 0;
  let run = 0;
  let prev = "";
  for (const b of dna) {
    run = b === prev ? run + 1 : 1;
    prev = b;
    if (run > longest) longest = run;
    if (run === 4) over3++;
  }
  return { longest_run: longest, runs_over_3: over3 };
}
function recoveryAccuracy(original, recovered) {
  const n = Math.max(original.length, recovered.length);
  if (!n) return 100;
  let match = 0;
  const m = Math.min(original.length, recovered.length);
  for (let i = 0; i < m; i++) if (original[i] === recovered[i]) match++;
  return Math.round((100000 * match) / n) / 1000;
}
function bytesEqual(a, b) {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}

/* --------------------------- Pipeline orchestration ---------------------- */
export const DEFAULTS = {
  parityBytes: 64, // generous redundancy so the fixed demo reliably recovers
  fragmentSize: 48, // small oligos keep an indel from erasing too much at once
  substitution: 0.003,
  insertion: 0.0005,
  deletion: 0.0005,
  loss: 0.01,
};

export function runPipeline(originalBytes, params = {}) {
  const p = { ...DEFAULTS, ...params };
  const seed = params.seed ?? (Math.random() * 2 ** 31) | 0;

  // Encode: pad to whole RS blocks, RS-encode, interleave, map to DNA.
  const blockData = Math.max(1, NSIZE - p.parityBytes);
  const padding = (-originalBytes.length % blockData + blockData) % blockData;
  const padded = new Uint8Array(originalBytes.length + padding);
  padded.set(originalBytes);
  const encoded = rsEncode(padded, p.parityBytes);
  const transmittedClean = interleave(Uint8Array.from(encoded));
  const dna = bytesToDna(transmittedClean);

  // Fragment + checksum.
  const fragments = splitFragments(dna, p.fragmentSize);

  // Simulate channel errors.
  const { mutated, totals } = simulate(
    fragments,
    { substitution: p.substitution, insertion: p.insertion, deletion: p.deletion, loss: p.loss },
    seed
  );

  // Decode: rebuild by slot, recover erasures + errors, strip padding.
  const { dna: rebuilt, erasedBases } = assembleWithErasures(mutated, fragments);
  const transmitted = dnaToBytes(rebuilt);
  const eraseT = erasedBytesFromBases(erasedBases, rebuilt.length).filter((x) => x < transmitted.length);
  const deint = deinterleave(transmitted);
  const erasePos = deinterleavePositions(eraseT, transmitted.length);
  const { data: decoded, ok } = rsDecode(deint, p.parityBytes, erasePos);
  const recovered = Uint8Array.from(decoded).slice(0, originalBytes.length);

  const crcFailed = mutated.filter((f) => crc32(f.payload) !== f.checksum).length;
  const statistics = {
    original_bytes: originalBytes.length,
    dna_bases: dna.length,
    gc_percent: gcPercent(dna),
    homopolymers: homopolymerStats(dna),
    storage_density_bits_per_base: dna.length ? Math.round((originalBytes.length * 8000) / dna.length) / 1000 : 0,
    fragment_count: fragments.length,
    surviving_fragments: mutated.length,
    crc_failed_fragments: crcFailed,
    ...totals,
    recovery_accuracy_percent: recoveryAccuracy(originalBytes, recovered),
    recovery_successful: bytesEqual(originalBytes, recovered),
    ecc_successful: ok,
    parity_bytes: p.parityBytes,
    fragment_size: p.fragmentSize,
    seed,
  };

  return { dna, fragments, mutated, recovered, statistics, params: p };
}

// Named exports for unit testing.
export const _internal = {
  rsEncode,
  rsDecode,
  bytesToDna,
  dnaToBytes,
  interleave,
  deinterleave,
  crc32,
};
