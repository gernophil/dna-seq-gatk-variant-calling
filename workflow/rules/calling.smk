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
