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


rule picard_replace_read_groups:
    input:
        get_sample_bams,
    output:
        "results/picard/{sample}-{unit}.bam",
    threads: 1
    resources:
        mem_mb=1024,
    log:
        "logs/picard/replace_rg/{sample}-{unit}.log",
    params:
        # Required for GATK
        extra="--RGLB lib1 --RGPL illumina --RGPU {sample_orig} --RGSM {sample_orig}",
    wrapper:
        "v9.19.3/bio/picard/addorreplacereadgroups"


rule sambamba_index_picard_bam:
    input:
        "results/picard/{sample}-{unit}.bam",
    output:
        "results/picard/{sample}-{unit}.bam.bai",
    threads: 1
    log:
        "logs/sambamba/index/{sample}-{unit}.log",
    params:
        extra="",
    wrapper:
        "v6.1.0/bio/sambamba/index"


rule mutect2_call:
    input:
        fasta="resources/genome.fasta",
        fasta_dict="resources/genome.dict",
        fasta_fai="resources/genome.fasta.fai",
        map="results/picard/{sample}-{unit}.bam",
        map_idx="results/picard/{sample}-{unit}.bam.bai",
        # intervals="<bed_intervals>", # necessary?
    output:
        vcf="results/variant/{sample}-{unit}.vcf",
        bam="results/variant/{sample}-{unit}.bam",
        f1r2="results/counts/{sample}-{unit}.f1r2.tar.gz",
    threads: 1
    resources:
        mem_mb=1024,
    params:
        extra=" --tumor-sample {sample_orig} ",
    log:
        "logs/mutect/{sample}-{unit}.log",
    wrapper:
        "v9.19.3/bio/gatk/mutect"


rule gatk_get_pileup_summaries:
    input:
        bam="results/picard/{sample}-{unit}.bam",
        bai="results/picard/{sample}-{unit}.bam.bai",
        variants="resources/variation.noiupac.vcf.gz", # or "resources/variation.vcf.gz" ?
        variants_tbi="resources/variation.noiupac.vcf.gz.tbi", # or "resources/variation.vcf.gz.tbi" ?
        # intervals="<bed_intervals>", # necessary?
    output:
        temp("results/summaries/{sample}-{unit}.table"),
    threads: 1
    resources:
        mem_mb=1024,
    params:
        extra="",
    log:
        "logs/summary/{sample}-{unit}.log",
    wrapper:
        "v9.19.3/bio/gatk/getpileupsummaries"


rule gatk_calculate_contamination:
    input:
        tumor="results/summaries/{sample}-{unit}.table",
    output:
        temp("results/contamination/{sample}-{unit}.pileups.table"),
    threads: 1
    resources:
        mem_mb=1024,
    log:
        "logs/contamination/{sample}-{unit}.log",
    params:
        extra="",
    wrapper:
        "v9.19.3/bio/gatk/calculatecontamination"


rule gatk_learn_read_orientation_model:
    input:
        f1r2="results/counts/{sample}-{unit}.f1r2.tar.gz",
    output:
        temp("results/artifacts_prior/{sample}-{unit}.tar.gz"),
    threads: 1
    resources:
        mem_mb=1024,
    params:
        extra="",
    log:
        "logs/learnreadorientationbias/{sample}-{unit}.log",
    wrapper:
        "v9.19.3/bio/gatk/learnreadorientationmodel"
