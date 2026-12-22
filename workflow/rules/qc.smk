rule fastqc:
    input: lambda w: SAMPLES.loc[w.sample, "fq" + w.read]
    output: html="results/qc/fastqc/{sample}_R{read}_fastqc.html", zip="results/qc/fastqc/{sample}_R{read}_fastqc.zip"
    params: tmp=lambda w: f"results/qc/fastqc/tmp_{w.sample}_{w.read}"
    log: "logs/fastqc/{sample}_R{read}.log"
    conda: "../envs/qc.yaml"
    shell:
        """
        mkdir -p {params.tmp} && fastqc -q -o {params.tmp} {input} > {log} 2>&1
        mv {params.tmp}/*.html {output.html} && mv {params.tmp}/*.zip {output.zip} && rm -r {params.tmp}
        """

rule multiqc:
    input:
        expand("results/qc/fastqc/{sample}_R{read}_fastqc.zip", sample=SAMPLES.index, read=["1", "2"]),
        expand("results/qc/flagstat/{sample}.txt", sample=SAMPLES.index),
        expand("results/qc/markdup/{sample}.txt", sample=SAMPLES.index),
    output: "results/qc/multiqc_report.html"
    log: "logs/multiqc.log"
    conda: "../envs/qc.yaml"
    shell: "multiqc -f -q -o results/qc -n multiqc_report.html results/qc > {log} 2>&1"
