rule get_genome:
    output:
        "resources/genome.fasta",
    log:
        "logs/get-genome.log",
    params:
        species=config["ref"]["species"],
        datatype="dna",
        build=config["ref"]["build"],
        release=config["ref"]["release"],
    cache: True
    wrapper:
        "v9.12.0/bio/reference/ensembl-sequence"


checkpoint genome_faidx:
    input:
        "resources/genome.fasta",
    output:
        "resources/genome.fasta.fai",
    log:
        "logs/genome-faidx.log",
    cache: True
    wrapper:
        "v9.19.5/bio/samtools/faidx"


rule genome_dict:
    input:
        "resources/genome.fasta",
    output:
        "resources/genome.dict",
    log:
        "logs/samtools/create_dict.log",
    conda:
        "../envs/samtools.yaml"
    cache: True
    shell:
        "samtools dict {input} > {output} 2> {log}"


rule get_known_variation:
    input:
        # use fai to annotate contig lengths for GATK BQSR
        fai="resources/genome.fasta.fai",
    output:
        vcf="resources/variation.vcf.gz",
    log:
        "logs/get-known-variants.log",
    params:
        species=config["ref"]["species"],
        build=config["ref"]["build"],
        release=config["ref"]["release"],
        type="all",
    cache: True
    wrapper:
        "v9.19.5/bio/reference/ensembl-variation"


rule remove_iupac_codes:
    input:
        "resources/variation.vcf.gz",
    output:
        "resources/variation.noiupac.vcf.gz",
    log:
        "logs/fix-iupac-alleles.log",
    conda:
        "../envs/rbt.yaml"
    cache: True
    shell:
        "rbt vcf-fix-iupac-alleles < {input} | bcftools view -Oz > {output}"


rule tabix_known_variants:
    input:
        "resources/variation.noiupac.vcf.gz",
    output:
        "resources/variation.noiupac.vcf.gz.tbi",
    log:
        "logs/tabix/known_variation.log",
    params:
        "-p vcf",
    cache: True
    wrapper:
        "v9.19.5/bio/tabix/index"


rule bwa_index:
    input:
        "resources/genome.fasta",
    output:
        multiext("resources/genome.fasta", ".amb", ".ann", ".bwt", ".pac", ".sa"),
    log:
        "logs/bwa_index.log",
    # resources:
    #     mem_mb=369000,
    cache: True
    wrapper:
        "v5.10.0/bio/bwa/index"


rule get_vep_cache:
    output:
        directory("resources/vep/cache"),
    params:
        species=config["ref"]["species"],
        build=config["ref"]["build"],
        release=config["ref"]["release"],
    log:
        "logs/vep/cache.log",
    wrapper:
        "v9.19.4/bio/vep/cache"


rule get_vep_plugins:
    output:
        directory("resources/vep/plugins"),
    log:
        "logs/vep/plugins.log",
    params:
        release=config["ref"]["release"],
    wrapper:
        "v9.19.5/bio/vep/plugins"


rule get_common_variants:
    output:
        vcf=temp("resources/common_variants.vcf.gz"),
    params:
        url=config["ref"]["common"],
    log:
        "logs/curl_common_variants.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "curl -sSfL {params.url} -o {output} 2> {log}"


rule filter_rename_common_variants:
    input:
        "resources/common_variants.vcf.gz",
    output:
        temp("resources/common_variants.renamed.vcf.gz"),
    params:
        map=config["ref"]["rename_map"],
        contigs=get_rename_contigs(),
    log:
        "logs/rename_common_variants.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        """
        (bcftools view -t "{params.contigs}" {input} | \
        bcftools annotate --rename-chrs {params.map} -Oz -o {output}) 2> {log}
        """


rule reheader_common_variants:
    input:
        vcf="resources/common_variants.renamed.vcf.gz",
        fai="resources/genome.fasta.fai",
    output:
        "resources/common_variants.renamed.reheadered.vcf.gz",
    log:
        "logs/reheader_common_variants.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "bcftools reheader --fai {input.fai} -o {output} {input.vcf} 2> {log}"


rule tabix_common_variants:
    input:
        "resources/common_variants.renamed.reheadered.vcf.gz",
    output:
        "resources/common_variants.renamed.reheadered.vcf.gz.tbi",
    log:
        "logs/tabix/common_variants.log",
    params:
        "-p vcf",
    cache: True
    wrapper:
        "v9.19.5/bio/tabix/index"


rule get_panel_of_normals:
    output:
        vcf=temp("resources/panel_of_normals.vcf.gz"),
    params:
        url=config["ref"]["pon"],
    log:
        "logs/curl_panel_of_normals.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "curl -sSfL {params.url} -o {output} 2> {log}"


rule filter_rename_panel_of_normals:
    input:
        "resources/panel_of_normals.vcf.gz",
    output:
        temp("resources/panel_of_normals.renamed.vcf.gz"),
    params:
        map=config["ref"]["rename_map"],
        contigs=get_rename_contigs(),
    log:
        "logs/rename_panel_of_normals.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        """
        (bcftools view -t "{params.contigs}" {input} | \
        bcftools annotate --rename-chrs {params.map} -Oz -o {output}) 2> {log}
        """


rule reheader_panel_of_normals:
    input:
        vcf="resources/panel_of_normals.renamed.vcf.gz",
        fai="resources/genome.fasta.fai",
    output:
        "resources/panel_of_normals.renamed.reheadered.vcf.gz",
    log:
        "logs/reheader_panel_of_normals.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "bcftools reheader --fai {input.fai} -o {output} {input.vcf} 2> {log}"


rule tabix_panel_of_normals:
    input:
        "resources/panel_of_normals.renamed.reheadered.vcf.gz",
    output:
        "resources/panel_of_normals.renamed.reheadered.vcf.gz.tbi",
    log:
        "logs/tabix/panel_of_normals.log",
    params:
        "-p vcf",
    cache: True
    wrapper:
        "v9.19.5/bio/tabix/index"


rule get_germline_reference:
    output:
        vcf=temp("resources/germline_reference.vcf.gz"),
    params:
        url=config["ref"]["germref"],
    log:
        "logs/curl_germline_reference.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "curl -sSfL {params.url} -o {output} 2> {log}"


rule filter_rename_germline_reference:
    input:
        "resources/germline_reference.vcf.gz",
    output:
        temp("resources/germline_reference.renamed.vcf.gz"),
    params:
        map=config["ref"]["rename_map"],
        contigs=get_rename_contigs(),
    log:
        "logs/rename_germline_reference.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        """
        (bcftools view -t "{params.contigs}" {input} | \
        bcftools annotate --rename-chrs {params.map} -Oz -o {output}) 2> {log}
        """


rule reheader_germline_reference:
    input:
        vcf="resources/germline_reference.renamed.vcf.gz",
        fai="resources/genome.fasta.fai",
    output:
        "resources/germline_reference.renamed.reheadered.vcf.gz",
    log:
        "logs/reheader_germline_reference.log",
    conda:
        "../envs/bcftools.yaml"
    shell:
        "bcftools reheader --fai {input.fai} -o {output} {input.vcf} 2> {log}"


rule tabix_germline_reference:
    input:
        "resources/germline_reference.renamed.reheadered.vcf.gz",
    output:
        "resources/germline_reference.renamed.reheadered.vcf.gz.tbi",
    log:
        "logs/tabix/germline_reference.log",
    params:
        "-p vcf",
    cache: True
    wrapper:
        "v9.19.5/bio/tabix/index"
