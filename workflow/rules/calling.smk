def _filters(kind):
    return " ".join(f'--filter-name {f["name"]} --filter-expression "{f["expr"]}"' for f in config["filters"][kind])

INTERVALS = f'-L {config["intervals"]}' if config.get("intervals") else ""

rule haplotypecaller:
    """Germline SNVs/indels on the matched normal (ploidy 2)."""
    input: bam=lambda w: f"results/bam/{sample_of(w.patient, 'normal')}.recal.bam"
    output: "results/variants/{patient}.germline.raw.vcf.gz"
    log: "logs/haplotypecaller/{patient}.log"
    conda: "../envs/gatk.yaml"
    shell: "gatk HaplotypeCaller -R {REF} -I {input.bam} {INTERVALS} -O {output} > {log} 2>&1"

rule mutect2:
    """Somatic calling in tumour-normal mode."""
    input:
        tumor=lambda w: f"results/bam/{sample_of(w.patient, 'tumor')}.recal.bam",
        normal=lambda w: f"results/bam/{sample_of(w.patient, 'normal')}.recal.bam",
    output: vcf="results/variants/{patient}.somatic.raw.vcf.gz", stats="results/variants/{patient}.somatic.raw.vcf.gz.stats"
    params: normal=lambda w: sample_of(w.patient, "normal")
    log: "logs/mutect2/{patient}.log"
    conda: "../envs/gatk.yaml"
    shell:
        "gatk Mutect2 -R {REF} -I {input.tumor} -I {input.normal} -normal {params.normal} {INTERVALS} -O {output.vcf} > {log} 2>&1"

rule filter_mutect:
    input: vcf="results/variants/{patient}.somatic.raw.vcf.gz", stats="results/variants/{patient}.somatic.raw.vcf.gz.stats"
    output: "results/variants/{patient}.somatic.fmc.vcf.gz"
    log: "logs/filtermutect/{patient}.log"
    conda: "../envs/gatk.yaml"
    shell: "gatk FilterMutectCalls -R {REF} -V {input.vcf} -O {output} > {log} 2>&1"

rule hard_filter:
    """Apply the hard filters from config and keep only PASS records."""
    input: lambda w: f"results/variants/{w.patient}.{w.kind}." + ("raw" if w.kind == "germline" else "fmc") + ".vcf.gz"
    output: flt="results/variants/{patient}.{kind}.filtered.vcf.gz", pas="results/variants/{patient}.{kind}.pass.vcf.gz"
    wildcard_constraints: kind="germline|somatic"
    params: f=lambda w: _filters(w.kind)
    log: "logs/hard_filter/{patient}.{kind}.log"
    conda: "../envs/gatk.yaml"
    shell:
        """
        (gatk VariantFiltration -R {REF} -V {input} {params.f} -O {output.flt}
         bcftools view -f PASS {output.flt} -Oz -o {output.pas} && tabix -p vcf {output.pas}) > {log} 2>&1
        """
