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
