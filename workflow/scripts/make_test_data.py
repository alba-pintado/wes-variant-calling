#!/usr/bin/env python3
"""Generate a small, fully SYNTHETIC tumour-normal dataset for testing the workflow.

- A random 60 kb reference contig (chrT) — no real human sequence.
- 40 germline heterozygous SNVs (present in normal and tumour).
- 25 somatic SNVs present only in the tumour, at ~30-40 % VAF
  (tumour = 70 % mutated subclone reads + 30 % normal contamination per site).
- Paired-end 2x100 bp reads simulated with wgsim.
- Truth VCFs so the workflow can report precision and recall.
"""
import argparse, random, subprocess, pathlib, gzip, shutil

p = argparse.ArgumentParser(); p.add_argument("--out", default=".test/data"); p.add_argument("--seed", type=int, default=42)
p.add_argument("--length", type=int, default=60_000); p.add_argument("--depth", type=int, default=60)
a = p.parse_args(); out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True); rnd = random.Random(a.seed)

ref = [rnd.choice("ACGT") for _ in range(a.length)]
def mutate(base): return rnd.choice([b for b in "ACGT" if b != base])
pos = rnd.sample(range(500, a.length - 500), 65); germ, som = sorted(pos[:40]), sorted(pos[40:])
germ_alt = {p: mutate(ref[p]) for p in germ}; som_alt = {p: mutate(ref[p]) for p in som}

def fasta(path, name, seq):
    with open(path, "w") as f:
        f.write(f">{name}\n"); [f.write("".join(seq[i:i+60]) + "\n") for i in range(0, len(seq), 60)]

fasta(out / "ref.fa", "chrT", ref)
hapA = ref[:]                                  # haplotype with germline ALT alleles (het)
for p, b in germ_alt.items(): hapA[p] = b
hapT = hapA[:]                                 # tumour subclone: germline + somatic on the same haplotype
for p, b in som_alt.items(): hapT[p] = b

def vcf(path, alts, info):
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=chrT,length=%d>\n" % a.length)
        f.write('##INFO=<ID=SYN,Number=0,Type=Flag,Description="Synthetic truth">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for p in sorted(alts): f.write(f"chrT\t{p+1}\t.\t{ref[p]}\t{alts[p]}\t.\tPASS\t{info}\n")
vcf(out / "truth_germline.vcf", germ_alt, "SYN"); vcf(out / "truth_somatic.vcf", som_alt, "SYN")
vcf(out / "known_sites.vcf", germ_alt, "SYN")  # plays the role of dbSNP for BQSR

def sim(fa_seq, name, n_pairs, seed):
    tmp = out / f"_{name}.fa"; fasta(tmp, "chrT", fa_seq)
    r1, r2 = out / f"_{name}_1.fq", out / f"_{name}_2.fq"
    subprocess.run(["wgsim", "-N", str(n_pairs), "-1", "100", "-2", "100", "-e", "0.002", "-r", "0", "-R", "0",
                    "-S", str(seed), str(tmp), str(r1), str(r2)], check=True, stdout=subprocess.DEVNULL)
    tmp.unlink(); return r1, r2

pairs = a.length * a.depth // 200                # pairs needed for the target depth
def sample(name, parts):
    files = [sim(seq, f"{name}{i}", int(pairs * frac), a.seed + i + (100 if name == "tumor" else 0)) for i, (seq, frac) in enumerate(parts)]
    for mate in (0, 1):
        with gzip.open(out / f"{name}_R{mate+1}.fastq.gz", "wb") as g:
            for f in files:
                with open(f[mate], "rb") as h: shutil.copyfileobj(h, g)
                f[mate].unlink()

sample("normal", [(ref, .5), (hapA, .5)])                         # het germline
sample("tumor",  [(ref, .5), (hapT, .5 * .7), (hapA, .5 * .3)])   # ~35 % somatic VAF
print(f"Synthetic data in {out}: {len(germ)} germline + {len(som)} somatic SNVs, ~{a.depth}x per sample")
