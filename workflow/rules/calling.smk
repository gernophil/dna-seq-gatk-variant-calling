if "restrict-regions" in config["processing"]:

    rule compose_regions:
        input:
            config["processing"]["restrict-regions"],
        output:
            "results/called/{contig}.regions.bed",
        conda:
            "../envs/bedops.yaml"
        shell:
            "bedextract {wildcards.contig} {input} > {output}"


# rule picard_replace_read_groups: # adjust the header directly at rule map_reads
#     input:
#         "results/recal/{sample}-{unit}.bam",
#     output:
#         "results/picard/{sample}-{unit}.bam",
#     threads: 1
#     # resources:
#     #     mem_mb=1024,
#     log:
#         "logs/picard/replace_rg/{sample}-{unit}.log",
#     params:
#         # Required for GATK
#         extra="--RGLB lib1 --RGPL illumina --RGPU {sample}-{unit} --RGSM {sample}-{unit}",
#     wrapper:
#         "v9.19.3/bio/picard/addorreplacereadgroups"


# rule sambamba_index_picard_bam:
#     input:
#         "results/picard/{sample}-{unit}.bam",
#     output:
#         "results/picard/{sample}-{unit}.bam.bai",
#     threads: 1
#     log:
#         "logs/sambamba/index/{sample}-{unit}.log",
#     params:
#         extra="",
#     wrapper:
#         "v6.1.0/bio/sambamba/index"


rule mutect2_call:
    input:
        fasta="resources/genome.fasta",
        fasta_dict="resources/genome.dict",
        fasta_fai="resources/genome.fasta.fai",
        map=get_sample_bams,
        map_idx=get_sample_bam_bais,
        # intervals="<bed_intervals>", # necessary?
    output:
        vcf="results/variant/{group}.vcf",
        bam="results/variant/{group}.bam",
        f1r2="results/counts/{group}.f1r2.tar.gz",
    threads: 1
    # resources:
    #     mem_mb=1024,
    params:
        extra=get_normal_samples,
    log:
        "logs/mutect/{group}.log",
    wrapper:
        "v9.19.3/bio/gatk/mutect"


rule gatk_get_pileup_summaries:
    input:
        bam=get_sample_bams,
        bai=get_sample_bam_bais,
        variants="resources/variation.noiupac.vcf.gz", # or "resources/variation.vcf.gz" ?
        variants_tbi="resources/variation.noiupac.vcf.gz.tbi", # or "resources/variation.vcf.gz.tbi" ?
        # intervals="<bed_intervals>", # necessary?
    output:
        temp("results/summaries/{group}.table"),
    threads: 1
    # resources:
    #     mem_mb=1024,
    params:
        extra="",
    log:
        "logs/summary/{group}.log",
    wrapper:
        "v9.19.3/bio/gatk/getpileupsummaries"


rule gatk_calculate_contamination:
    input:
        tumor="results/summaries/{group}.table",
    output:
        temp("results/contamination/{group}.pileups.table"),
    threads: 1
    # resources:
    #     mem_mb=1024,
    log:
        "logs/contamination/{group}.log",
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
