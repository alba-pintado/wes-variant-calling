"""Build a short Markdown report: benchmark table + VAF distributions."""
import pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

bench = pd.concat([pd.read_csv(f, sep="\t") for f in snakemake.input.bench])
bench["precision"] = (bench.TP / (bench.TP + bench.FP)).round(3)
bench["recall"] = (bench.TP / (bench.TP + bench.FN)).round(3)
vaf = {k: pd.read_csv(f, sep="\t") for k, f in zip(["germline", "somatic"], snakemake.input.vaf)}

fig, ax = plt.subplots(figsize=(7, 3.4))
for (k, d), c in zip(vaf.items(), ["#7A2048", "#EC6C97"]):
    ax.hist(d.vaf, bins=20, range=(0, 1), alpha=.75, color=c, label=f"{k} (n={len(d)})")
ax.axvline(.5, ls="--", c="grey", lw=1); ax.set_xlabel("Variant allele frequency"); ax.set_ylabel("Variants")
ax.set_title(f"{snakemake.wildcards.patient}: VAF of PASS variants"); ax.legend(frameon=False)
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(snakemake.output.png, dpi=150)

with open(snakemake.output.md, "w") as f:
    f.write(f"# {snakemake.wildcards.patient} · variant calling summary\n\n")
    f.write("| Call set | TP | FP | FN | Precision | Recall |\n|---|---|---|---|---|---|\n")
    for _, r in bench.iterrows():
        f.write(f"| {r.kind} | {r.TP} | {r.FP} | {r.FN} | {r.precision} | {r.recall} |\n")
    f.write("\n| Call set | Median DP | Median VAF |\n|---|---|---|\n")
    for k, d in vaf.items():
        f.write(f"| {k} | {d.dp.median():.0f} | {d.vaf.median():.2f} |\n")
    f.write(f"\n![VAF]({snakemake.wildcards.patient}.vaf.png)\n")
