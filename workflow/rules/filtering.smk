rule gatk_get_pileup_summaries:
    input:
        bam="results/recal/{sample}-{unit}.bam",
        bai="results/recal/{sample}-{unit}.bam.bai",
        variants="resources/small_exac_common_3.renamed.reheadered.vcf.gz",
        variants_tbi="resources/small_exac_common_3.renamed.reheadered.vcf.gz.tbi",
        # the common variants also define the sites to look at
        intervals="resources/small_exac_common_3.renamed.reheadered.vcf.gz",
    output:
        temp("results/summaries/{sample}-{unit}.table"),
    threads: 1
    # resources:
    #     mem_mb=1024,
    params:
        extra="",
    log:
        "logs/summary/{sample}-{unit}.log",
    wrapper:
        "v9.19.3/bio/gatk/getpileupsummaries"


rule gatk_get_normal_pileup_summaries:
    # all normal units of a group, pooled into one table
    input:
        bam=lambda w: get_normal_bams(w.group)[0],
        bai=lambda w: [f"{bam}.bai" for bam in get_normal_bams(w.group)],
        other_bams=lambda w: get_normal_bams(w.group)[1:],  # only tracks the dependency, see params
        variants="resources/small_exac_common_3.renamed.reheadered.vcf.gz",
        variants_tbi="resources/small_exac_common_3.renamed.reheadered.vcf.gz.tbi",
        intervals="resources/small_exac_common_3.renamed.reheadered.vcf.gz",
    output:
        temp("results/summaries/{group}.normal.table"),
    params:
        extra=lambda w: " ".join(f"--input {bam}" for bam in get_normal_bams(w.group)[1:]),
    log:
        "logs/summary/{group}.normal.log",
    wrapper:
        "v9.19.3/bio/gatk/getpileupsummaries"


rule gatk_calculate_contamination:
    input:
        tumor="results/summaries/{sample}-{unit}.table",
        normal=get_matched_normal_pileup,
    output:
        temp("results/contamination/{sample}-{unit}.table"),
    threads: 1
    # resources:
    #     mem_mb=1024,
    log:
        "logs/contamination/{sample}-{unit}.log",
    params:
        extra="",
    wrapper:
        "v9.19.3/bio/gatk/calculatecontamination"


rule gatk_learn_read_orientation_model:
    input:
        f1r2="results/counts/{group}.f1r2.tar.gz",
    output:
        temp("results/artifacts_prior/{group}.tar.gz"),
    threads: 1
    # resources:
    #     mem_mb=1024,
    params:
        extra="",
    log:
        "logs/learnreadorientationbias/{group}.log",
    wrapper:
        "v9.19.3/bio/gatk/learnreadorientationmodel"


rule filter_mutect_calls:
    input:
        vcf="results/variant/{group}.vcf",
        ref="resources/genome.fasta",
        ref_dict="resources/genome.dict",
        ref_fai="resources/genome.fasta.fai",
        contamination=get_contamination_tables,  # only tracks the dependency, see params
        f1r2="results/artifacts_prior/{group}.tar.gz",
    output:
        vcf="results/variant/{group}.filtered.vcf.gz",
        vcf_idx="results/variant/{group}.filtered.vcf.gz.tbi",
    threads: 1
    # resources:
    #     mem_mb=1024,
    log:
        "logs/gatk/filter/{group}.log",
    params:
        extra=lambda w: " ".join(
            f"--contamination-table {table}" for table in get_contamination_tables(w)
        )
        + " --create-output-variant-index --min-median-mapping-quality 35 --max-alt-allele-count 3",
        java_opts="",
    wrapper:
        "v9.19.3/bio/gatk/filtermutectcalls"
