rule filter_mutect_calls:
    input:
        vcf="results/variant/{sample}-{unit}.vcf",
        ref="resources/genome.fasta",
        ref_dict="resources/genome.dict",
        ref_fai="resources/genome.fasta.fai",
        bam="results/picard/{sample}-{unit}.bam",
        bam_bai="results/picard/{sample}-{unit}.bam.bai",
        contamination="results/contamination/{sample}-{unit}.pileups.table",
        f1r2="results/artifacts_prior/{sample}-{unit}.tar.gz",
    output:
        vcf="results/variant/{sample}-{unit}.filtered.vcf.gz",
        vcf_idx="results/variant/{sample}-{unit}.filtered.vcf.gz.tbi",
    threads: 1
    resources:
        mem_mb=1024,
    log:
        "logs/gatk/filter/{sample}-{unit}.log",
    params:
        extra="--create-output-variant-index --min-median-mapping-quality 35 --max-alt-allele-count 3",
        java_opts="",
    wrapper:
        "v9.19.3/bio/gatk/filtermutectcalls"
