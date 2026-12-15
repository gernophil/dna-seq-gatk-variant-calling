rule filter_mutect_calls:
    input:
        vcf="results/variant/{group}.vcf",
        ref="resources/genome.fasta",
        ref_dict="resources/genome.dict",
        ref_fai="resources/genome.fasta.fai",
        bam="results/picard/{group}.bam",
        bam_bai="results/picard/{group}.bam.bai",
        contamination="results/contamination/{group}.pileups.table",
        f1r2="results/artifacts_prior/{group}.tar.gz",
    output:
        vcf="results/variant/{group}.filtered.vcf.gz",
        vcf_idx="results/variant/{group}.filtered.vcf.gz.tbi",
    threads: 1
    resources:
        mem_mb=1024,
    log:
        "logs/gatk/filter/{group}.log",
    params:
        extra="--create-output-variant-index --min-median-mapping-quality 35 --max-alt-allele-count 3",
        java_opts="",
    wrapper:
        "v9.19.3/bio/gatk/filtermutectcalls"
