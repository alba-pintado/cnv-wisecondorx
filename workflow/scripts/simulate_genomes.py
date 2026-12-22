#!/usr/bin/env python3
"""Simulate a SYNTHETIC low-pass WGS dataset for CNV calling.

* Reference: 22 autosomes + X + Y made of random sequence (no real human DNA),
  scaled down so the whole test runs in minutes.
* Controls: diploid genomes (half XX, half XY) used to build the WisecondorX reference.
* Cases: genomes carrying the copy-number events listed in the config (gains/losses),
  written to a truth BED for benchmarking.
Reads are single-end 75 bp simulated with wgsim at the requested coverage.
"""
import argparse, json, random, subprocess, pathlib, gzip, shutil

ap = argparse.ArgumentParser()
ap.add_argument("--outdir", required=True); ap.add_argument("--config", required=True)
a = ap.parse_args(); cfg = json.loads(pathlib.Path(a.config).read_text())
out = pathlib.Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
rnd = random.Random(cfg["seed"]); L = cfg["chrom_length"]
names = [str(i) for i in range(1, 23)] + ["X", "Y"]
lengths = {c: (L // 2 if c == "Y" else L) for c in names}
ref = {c: "".join(rnd.choice("ACGT") for _ in range(lengths[c])) for c in names}

with open(out / "ref.fa", "w") as f:
    for c in names:
        f.write(f">chr{c}\n"); s = ref[c]; f.write("\n".join(s[i:i+60] for i in range(0, len(s), 60)) + "\n")

def genome(sex, events):
    """Return the list of sequences that make up one sample (each chromosome copy = one entry)."""
    seqs = []
    for c in names:
        base = 2 if c not in ("X", "Y") else (2 if (c == "X" and sex == "F") else (1 if sex == "M" else 0))
        if base == 0: continue
        cuts = sorted({0, lengths[c]} | {p for e in events if e["chrom"] == c for p in (e["start"], e["end"])})
        for s, e in zip(cuts, cuts[1:]):
            cn = base
            for ev in events:
                if ev["chrom"] == c and ev["start"] <= s and e <= ev["end"]: cn = ev["cn"]
            seqs += [ref[c][s:e]] * cn
    return seqs

def simulate(name, sex, events, seed):
    seqs = genome(sex, events); tmp = out / f"_{name}.fa"
    with open(tmp, "w") as f:
        for i, s in enumerate(seqs): f.write(f">s{i}\n{s}\n")
    total = sum(len(s) for s in seqs); n = int(total * cfg["coverage"] / 75)
    r1, r2 = out / f"_{name}_1.fq", out / f"_{name}_2.fq"
    subprocess.run(["wgsim", "-N", str(n), "-1", "75", "-2", "75", "-e", "0.001", "-r", "0", "-R", "0",
                    "-S", str(seed), str(tmp), str(r1), str(r2)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(r1, "rb") as i, gzip.open(out / f"{name}.fastq.gz", "wb") as o: shutil.copyfileobj(i, o)
    for p in (tmp, r1, r2): p.unlink()

for i in range(cfg["n_controls"]):
    simulate(f"control{i+1}", "F" if i % 2 == 0 else "M", [], cfg["seed"] + i)
with open(out / "truth.bed", "w") as t:
    t.write("#sample\tchrom\tstart\tend\tcn\ttype\tlabel\n")
    for j, (name, case) in enumerate(cfg["cases"].items()):
        simulate(name, case["sex"], case["events"], cfg["seed"] + 100 + j)
        for e in case["events"]:
            t.write(f"{name}\tchr{e['chrom']}\t{e['start']}\t{e['end']}\t{e['cn']}\t{'gain' if e['cn'] > 2 else 'loss'}\t{e.get('label', '')}\n")
print(f"Simulated {cfg['n_controls']} controls + {len(cfg['cases'])} cases in {out}")
