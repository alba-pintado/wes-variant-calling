rule bwa_mem:
    """Align, fill mate info, sort and mark PCR duplicates in a single stream."""
    input:
        r1=lambda w: SAMPLES.loc[w.sample, "fq1"], r2=lambda w: SAMPLES.loc[w.sample, "fq2"],
        idx=REF + ".bwt",
    output: bam="results/bam/{sample}.markdup.bam", stats="results/qc/markdup/{sample}.txt"
    params: rg=lambda w: rf"@RG\tID:{w.sample}\tSM:{w.sample}\tPL:ILLUMINA\tLB:{w.sample}"
    threads: config["threads"]["bwa"]
    log: "logs/bwa/{sample}.log"
    conda: "../envs/gatk.yaml"
    shell:
        """
        (bwa mem -t {threads} -R '{params.rg}' {REF} {input.r1} {input.r2} \
          | samtools fixmate -m - - \
          | samtools sort -@ {threads} - \
          | samtools markdup -f {output.stats} - {output.bam}) 2> {log}
        samtools index {output.bam}
        """

rule flagstat:
    input: "results/bam/{sample}.markdup.bam"
    output: "results/qc/flagstat/{sample}.txt"
    conda: "../envs/gatk.yaml"
    shell: "samtools flagstat {input} > {output}"

rule bqsr:
    """Base Quality Score Recalibration (known variable sites are masked)."""
    input:
        bam="results/bam/{sample}.markdup.bam", known="results/resources/known_sites.vcf.gz",
        dict=REF.rsplit(".", 1)[0] + ".dict", fai=REF + ".fai",
    output: table="results/bam/{sample}.recal.table", bam="results/bam/{sample}.recal.bam"
    log: "logs/bqsr/{sample}.log"
    conda: "../envs/gatk.yaml"
    shell:
        """
        (gatk BaseRecalibrator -R {REF} -I {input.bam} --known-sites {input.known} -O {output.table}
         gatk ApplyBQSR -R {REF} -I {input.bam} --bqsr-recal-file {output.table} -O {output.bam}) > {log} 2>&1
        """
