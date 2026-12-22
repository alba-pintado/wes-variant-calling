rule benchmark:
    """Compare PASS calls with the truth set (only if one is configured)."""
    input: calls="results/variants/{patient}.{kind}.pass.vcf.gz", truth=lambda w: config["truth"][w.kind]
    output: "results/benchmark/{patient}.{kind}.tsv"
    log: "logs/benchmark/{patient}.{kind}.log"
    conda: "../envs/gatk.yaml"
    shell:
        """
        d=$(mktemp -d); bcftools view {input.truth} -Oz -o $d/t.vcf.gz && tabix $d/t.vcf.gz
        bcftools isec -c none -p $d/isec {input.calls} $d/t.vcf.gz 2> {log}
        fp=$(grep -vc '^#' $d/isec/0000.vcf || true); fn=$(grep -vc '^#' $d/isec/0001.vcf || true); tp=$(grep -vc '^#' $d/isec/0002.vcf || true)
        printf "kind\\tTP\\tFP\\tFN\\n{wildcards.kind}\\t$tp\\t$fp\\t$fn\\n" > {output}; rm -r $d
        """

rule vaf_table:
    input: "results/variants/{patient}.{kind}.pass.vcf.gz"
    output: "results/report/{patient}.{kind}.vaf.tsv"
    params: s=lambda w: sample_of(w.patient, "tumor" if w.kind == "somatic" else "normal")
    conda: "../envs/gatk.yaml"
    shell:
        """
        printf "chrom\\tpos\\tref\\talt\\tdp\\tvaf\\n" > {output}
        bcftools query -s {params.s} -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%DP\\t%AD]\\n' {input} \
          | awk -F'\\t' 'BEGIN{{OFS="\\t"}} {{split($6,a,","); t=a[1]+a[2]; print $1,$2,$3,$4,$5,(t?a[2]/t:0)}}' >> {output}
        """

rule report:
    input:
        bench=expand("results/benchmark/{{patient}}.{kind}.tsv", kind=["germline", "somatic"]),
        vaf=expand("results/report/{{patient}}.{kind}.vaf.tsv", kind=["germline", "somatic"]),
    output: md="results/report/{patient}.summary.md", png="results/report/{patient}.vaf.png"
    conda: "../envs/py.yaml"
    script: "../scripts/report.py"
