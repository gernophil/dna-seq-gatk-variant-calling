import pandas as pd
from snakemake.utils import validate
from snakemake.utils import min_version

# min_version("5.18.0") # needs to be determined


report: "../report/workflow.rst"


container: "condaforge/miniforge3:26.9.4-2"


###### Config file and sample sheets #####
configfile: "config/config.yaml"


# validate(config, schema="../schemas/config.schema.yaml") # needs to be adjusted

samples = pd.read_table(config["samples"]).set_index("sample", drop=False)
# validate(samples, schema="../schemas/samples.schema.yaml") # needs to be adjusted

units = pd.read_table(config["units"], dtype=str).set_index(
    ["sample", "unit"], drop=False
)
units.index = units.index.set_levels(
    [i.astype(str) for i in units.index.levels]
)  # enforce str in index
# validate(units, schema="../schemas/units.schema.yaml") # needs to be adjusted


##### Wildcard constraints #####
wildcard_constraints:
    vartype="snvs|indels",
    sample="|".join(samples.index),
    unit="|".join(units["unit"].unique()),
    group="|".join(units["group"].unique()),


##### Helper functions #####

def get_fastq(wildcards):
    """Get fastq files of given sample-unit."""
    fastqs = units.loc[(wildcards.sample, wildcards.unit), ["fq1", "fq2"]].dropna() # does this need to be (wildcards.sample, wildcards.origin, wildcards.group, wildcards.unit)
    if len(fastqs) == 2:
        return {"r1": fastqs.fq1, "r2": fastqs.fq2}
    return {"r1": fastqs.fq1}


def is_single_end(sample, unit):
    """Return True if sample-unit is single end."""
    return pd.isnull(units.loc[(sample, unit), "fq2"]) # does this need to be (wildcards.sample, wildcards.origin, wildcards.group, wildcards.unit)


def get_read_group(wildcards):
    """Read group for bwa mem, unique per sample-unit."""
    read_group = f"{wildcards.sample}-{wildcards.unit}"
    platform = units.loc[(wildcards.sample, wildcards.unit), "platform"]
    return rf"-R '@RG\tID:{read_group}\tSM:{read_group}\tLB:{read_group}\tPL:{platform}\tPU:{read_group}'"


def get_trimmed_reads(wildcards):
    """Get trimmed reads of given sample-unit."""
    if not is_single_end(**wildcards):
        # paired-end sample
        return expand(
            "results/trimmed/{sample}-{unit}.{end}.fastq.gz",
            end=[1, 2],
            **wildcards
        )
    # single end sample
    return "results/trimmed/{sample}-{unit}.fastq.gz".format(**wildcards)


def get_group_units(group):
    """helper function to group groups"""
    return units[units["group"] == group]


def get_sample_bams(wildcards):
    """Get all aligned reads of given group."""
    group_bam_df = get_group_units(wildcards.group)
    return expand("results/recal/{sample}-{unit}.bam", zip,
                  sample=group_bam_df["sample"].tolist(),
                  unit=group_bam_df["unit"].tolist())


def get_sample_bam_bais(wildcards):
    """Get all aligned reads of given group."""
    group_bam_df = get_group_units(wildcards.group)
    return expand("results/recal/{sample}-{unit}.bam.bai", zip,
                  sample=group_bam_df["sample"].tolist(),
                  unit=group_bam_df["unit"].tolist())


def get_normal_samples(wildcards):
    """Get all normal samples for a group"""
    normal = get_group_units(wildcards.group)
    normal = normal[normal["origin"] == "germline"]
    return "".join(
        f" --normal-sample {sample}-{unit} " for sample, unit in zip(normal["sample"], normal["unit"])
    )


def get_regions_param(regions=config["processing"].get("restrict-regions"), default=""):
    if regions:
        params = "--intervals '{}' ".format(regions)
        padding = config["processing"].get("region-padding")
        if padding:
            params += "--interval-padding {}".format(padding)
        return params
    return default


def get_recal_input(bai=False):
    # case 1: no duplicate removal
    f = "results/mapped/{sample}-{unit}.sorted.bam"
    if config["processing"]["remove-duplicates"]:
        # case 2: remove duplicates
        f = "results/dedup/{sample}-{unit}.bam"
    if bai:
        if config["processing"].get("restrict-regions"):
            # case 3: need an index because random access is required
            f += ".bai"
            return f
        else:
            # case 4: no index needed
            return []
    else:
        return f
