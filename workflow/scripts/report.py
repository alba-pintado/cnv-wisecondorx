"""Genome-wide log2-ratio plots per case and a benchmark of called aberrations vs the truth set."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
PINK, DEEP, GAIN, LOSS = "#EC6C97", "#7A2048", "#C2185B", "#2E86AB"
S = snakemake
order = {f"{i}": i for i in range(1, 23)} | {"X": 23, "Y": 24}
def key(c): return order[str(c).replace("chr", "")]
truth = pd.read_csv(S.input.truth, sep="\t"); truth.columns = [c.lstrip("#") for c in truth.columns]
truth["chrom"] = truth.chrom.str.replace("chr", "")
rows, md_calls = [], []

for case, fb, fs, fa, png in zip(S.params.cases, S.input.bins, S.input.segs, S.input.abs, S.output.png):
    b = pd.read_csv(fb, sep="\t"); s = pd.read_csv(fs, sep="\t"); ab = pd.read_csv(fa, sep="\t")
    for d in (b, s, ab): d["chr"] = d["chr"].astype(str).str.replace("chr", "")
    b = b[b.chr.isin([str(i) for i in range(1, 23)])].copy(); b["k"] = b.chr.map(key)
    b = b.sort_values(["k", "start"]); off, ticks, offs = 0, [], {}
    fig, ax = plt.subplots(figsize=(11, 3.2))
    for c, g in b.groupby("k", sort=True):
        offs[c] = off; ax.scatter(g.start + off, g.ratio, s=4, c=PINK if c % 2 else DEEP, lw=0)
        ticks.append((off + g.end.max() / 2, c)); off += g.end.max()
    for _, r in s[s.chr.isin(offs.keys().__iter__() and [str(i) for i in range(1, 23)])].iterrows():
        ax.plot([r.start + offs[key(r.chr)], r.end + offs[key(r.chr)]], [r.ratio, r.ratio], c="k", lw=1.6)
    ax.axhline(0, c="grey", lw=.6); [ax.axhline(y, c="grey", lw=.4, ls=":") for y in (np.log2(3/2), -1, 1)]
    ax.set_xticks([t[0] for t in ticks]); ax.set_xticklabels([t[1] for t in ticks], fontsize=7)
    ax.set_ylim(-1.6, 1.6); ax.set_ylabel(r"$\log_2$ ratio"); ax.set_xlabel("Chromosome")
    ax.set_title(f"{case} · WisecondorX bins (dots) and segments (lines)")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    fig.tight_layout(); fig.savefig(png, dpi=150); plt.close(fig)

    t = truth[truth["sample"] == case]; ab = ab[ab.chr.isin([str(i) for i in range(1, 23)])]
    def overlaps(x, y): return x.chr == str(y.chrom) and x.start < y.end and y.start < x.end and x.type == y.type
    tp = sum(any(overlaps(a, e) for _, a in ab.iterrows()) for _, e in t.iterrows())
    fp = sum(not any(overlaps(a, e) for _, e in t.iterrows()) for _, a in ab.iterrows())
    rows.append((case, len(t), tp, len(ab), fp))
    for _, a in ab.iterrows():
        md_calls.append(f"| {case} | chr{a.chr} | {int(a.start):,} | {int(a.end):,} | {a.type} | {a.ratio:.2f} | {a.zscore:.1f} |")

with open(S.output.md, "w") as f:
    f.write("# CNV summary\n\n| Sample | Planted events | Recovered | Called aberrations | False calls |\n|---|---|---|---|---|\n")
    for r in rows: f.write("| " + " | ".join(map(str, r)) + " |\n")
    f.write("\n| Sample | Chrom | Start | End | Type | log2 ratio | z-score |\n|---|---|---|---|---|---|---|\n")
    f.write("\n".join(md_calls) + "\n\n")
    for c in S.params.cases: f.write(f"![{c}]({c}.genome.png)\n\n")
