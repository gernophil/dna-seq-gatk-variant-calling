rule split_multiallelics: # rule added
    input:
        "results/variant/{group}.filtered.vcf.gz",
    output:
        vcf="results/variant/decomposed/{group}.filtered.vcf.gz",
        stats="results/variant/decomposed/{group}.stats.txt"
    log:
        "logs/vt/{group}.decompose.log"
    conda:
        "../envs/vt.yaml"
    shell:
        "vt decompose -s {input} -o {output.vcf} 2> {log} 1> {output.stats}"


rule annotate_variants_decomposed:
    input:
        calls="results/variant/decomposed/{group}.filtered.vcf.gz",
        cache="resources/vep/cache",
        plugins="resources/vep/plugins",
    output:
        calls=report(
            "results/annotated/decomposed/{group}.vcf.gz",
            caption="../report/decomposed/{group}.vcf.rst",
            category="Calls",
        ),
        stats=report(
            "results/stats/decomposed/{group}.stats.html",
            caption="../report/decomposed/{group}.stats.rst",
            category="Calls",
        ),
    params:
        # Pass a list of plugins to use, see https://www.ensembl.org/info/docs/tools/vep/script/vep_plugins.html
        # Plugin args can be added as well, e.g. via an entry "MyPlugin,1,FOO", see docs.
        plugins=config["params"]["vep"]["plugins"],
        extra=config["params"]["vep"]["extra"],
    log:
        "logs/vep/decomposed/{group}.annotate.log",
    threads: 4
    wrapper:
        "v9.16.0/bio/vep/annotate"


rule annotate_variants:
    input:
        calls="results/variant/{group}.filtered.vcf.gz",
        cache="resources/vep/cache",
        plugins="resources/vep/plugins",
    output:
        calls=report(
            "results/annotated/{group}.vcf.gz",
            caption="../report/{group}.vcf.rst",
            category="Calls",
        ),
        stats=report(
            "results/stats/{group}.stats.html",
            caption="../report/{group}.stats.rst",
            category="Calls",
        ),
    params:
        # Pass a list of plugins to use, see https://www.ensembl.org/info/docs/tools/vep/script/vep_plugins.html
        # Plugin args can be added as well, e.g. via an entry "MyPlugin,1,FOO", see docs.
        plugins=config["params"]["vep"]["plugins"],
        extra=config["params"]["vep"]["extra"],
    log:
        "logs/vep/{group}.annotate.log",
    threads: 4
    wrapper:
        "v9.16.0/bio/vep/annotate"
