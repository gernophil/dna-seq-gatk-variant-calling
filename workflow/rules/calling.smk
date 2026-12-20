rule mutect2_call:
    input:
        fasta="resources/genome.fasta",
        fasta_dict="resources/genome.dict",
        fasta_fai="resources/genome.fasta.fai",
        map=get_sample_bams,
        map_idx=get_sample_bam_bais,
        germline="resources/germline_reference.renamed.reheadered.vcf.gz",
        germline_tbi="resources/germline_reference.renamed.reheadered.vcf.gz.tbi",  # dependency only
        pon="resources/panel_of_normals.renamed.reheadered.vcf.gz",
        pon_tbi="resources/panel_of_normals.renamed.reheadered.vcf.gz.tbi",  # dependency only
        # intervals="<bed_intervals>", # necessary?
    output:
        vcf="results/variant/{group}.vcf",
        bam="results/variant/{group}.bam",
        f1r2="results/counts/{group}.f1r2.tar.gz",
    threads: 1
    # resources:
    #     mem_mb=1024,
    params:
        extra=lambda w: get_normal_samples(w) + " --genotype-pon-sites", # only flags pon variants, but keeps them
        # extra=get_normal_samples, # deletes pon variants
    log:
        "logs/mutect/{group}.log",
    wrapper:
        "v9.19.3/bio/gatk/mutect"
