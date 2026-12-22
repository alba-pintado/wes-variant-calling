rule reference_index:
    input: REF
    output:
        bwt=REF + ".bwt", fai=REF + ".fai", dict=REF.rsplit(".", 1)[0] + ".dict",
    log: "logs/reference_index.log"
    conda: "../envs/gatk.yaml"
    shell:
        "(bwa index {input} && samtools faidx {input} && samtools dict {input} -o {output.dict}) > {log} 2>&1"

rule known_sites:
    input: config["reference"]["known_sites"]
    output: vcf="results/resources/known_sites.vcf.gz", tbi="results/resources/known_sites.vcf.gz.tbi"
    log: "logs/known_sites.log"
    conda: "../envs/gatk.yaml"
    shell: "(bcftools view {input} -Oz -o {output.vcf} && tabix -p vcf {output.vcf}) > {log} 2>&1"
