import { runPipeline, _internal, DEFAULTS } from "./dna.js";

let pass = 0, fail = 0;
const ok = (cond, msg) => (cond ? (pass++, console.log("  OK  " + msg)) : (fail++, console.log("  FAIL " + msg)));

// 1. GF/RS round-trip with random byte payloads
function rand(n, seed) {
  let a = seed;
  const out = new Uint8Array(n);
  for (let i = 0; i < n; i++) { a = (a * 1103515245 + 12345) & 0x7fffffff; out[i] = a & 0xff; }
  return out;
}
console.log("RS clean round-trip:");
for (const len of [10, 239, 500, 1200]) {
  const data = rand(len, len + 1);
  const enc = _internal.rsEncode(data, 32);
  const dec = _internal.rsDecode(Uint8Array.from(enc), 32, []);
  ok(dec.ok && Buffer.from(dec.data.slice(0, len)).equals(Buffer.from(data)), `len ${len}`);
}

console.log("RS error correction (16 byte errors / block, parity 32):");
{
  const data = rand(239, 7);
  const enc = _internal.rsEncode(data, 32);
  for (let i = 0; i < 16; i++) enc[i * 5] ^= 0xa5;
  const dec = _internal.rsDecode(Uint8Array.from(enc), 32, []);
  ok(dec.ok && Buffer.from(dec.data).equals(Buffer.from(data)), "16 errors corrected");
}

console.log("RS erasure correction (32 erasures / block, parity 32):");
{
  const data = rand(223, 9);
  const enc = _internal.rsEncode(data, 32);
  const pos = [];
  for (let i = 0; i < 32; i++) { enc[10 + i] = 0; pos.push(10 + i); }
  const dec = _internal.rsDecode(Uint8Array.from(enc), 32, pos);
  ok(dec.ok && Buffer.from(dec.data).equals(Buffer.from(data)), "32 erasures corrected");
}

console.log("DNA encode/decode round-trip:");
{
  const data = rand(300, 3);
  const dna = _internal.bytesToDna(data);
  const back = _internal.dnaToBytes(dna);
  ok(Buffer.from(back).equals(Buffer.from(data)) && /^[ACGT]+$/.test(dna), "constraint-aware reversible");
}

// Full pipeline on a synthetic "image" payload, across error regimes.
function payload(n) { return rand(n, 12345); }
function run(label, n, params) {
  const r = runPipeline(payload(n), { seed: 42, ...params });
  const s = r.statistics;
  console.log(`  ${s.recovery_successful ? "OK  " : "FAIL"} ${label.padEnd(26)} bytes=${n} subs=${s.substitutions} ins=${s.insertions} del=${s.deletions} lost=${s.fragments_lost} acc=${s.recovery_accuracy_percent}%`);
  if (s.recovery_successful) pass++; else fail++;
  return r;
}
console.log("Full pipeline (defaults):");
run("clean", 1500, { substitution: 0, insertion: 0, deletion: 0, loss: 0 });
run("default rates", 1500, {});
run("default rates (big)", 6000, {});
run("substitution only", 1500, { substitution: 0.004, insertion: 0, deletion: 0, loss: 0 });
run("insertion only", 1500, { substitution: 0, insertion: 0.001, deletion: 0, loss: 0 });
run("deletion only", 1500, { substitution: 0, insertion: 0, deletion: 0.001, loss: 0 });
run("loss only", 1500, { substitution: 0, insertion: 0, deletion: 0, loss: 0.01 });

// Stability: run default rates many times with different seeds, count successes.
console.log("Stability over 40 random seeds (default rates, 2KB):");
let succ = 0;
for (let i = 0; i < 40; i++) {
  const r = runPipeline(payload(2000), { seed: i * 1009 + 1 });
  if (r.statistics.recovery_successful) succ++;
}
console.log(`  ${succ}/40 fully recovered`);
ok(succ >= 38, "robust across seeds (>=38/40)");

console.log(`\n${pass} passed, ${fail} failed`);
process.exit(fail ? 1 : 0);
