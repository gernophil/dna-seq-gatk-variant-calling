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
    if not config["params"]["trimmomatic"]["use"]:
        return list(get_fastq(wildcards).values())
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


def get_group_of_unit(sample, unit):
    """Return the group a sample-unit belongs to."""
    sample_units = units[(units["sample"] == sample) & (units["unit"] == unit)]
    if len(sample_units) != 1: # this does not mean one unit per sample, but no duplicated sample-unit pairs
        raise ValueError(f"expected exactly one row for {sample}-{unit}, found {len(sample_units)}")
    return sample_units["group"].item()


def get_normal_units(group):
    """(sample, unit) pairs of all germline (normal) units of a group."""
    normal_sample_units = get_group_units(group)
    normal_sample_units = normal_sample_units[normal_sample_units["origin"] == "germline"]
    return list(zip(normal_sample_units["sample"], normal_sample_units["unit"]))


def get_tumor_units(group):
    """(sample, unit) pairs of all non-germline (tumor) units of a group."""
    tumor_sample_units = get_group_units(group)
    tumor_sample_units = tumor_sample_units[tumor_sample_units["origin"] != "germline"]
    return list(zip(tumor_sample_units["sample"], tumor_sample_units["unit"]))


def get_normal_samples(wildcards):
    """Get all normal samples for a group."""
    return "".join(f" --normal-sample {sample}-{unit} " for sample, unit in get_normal_units(wildcards.group))


def get_normal_bams(group):
    """Recalibrated BAMs of all normal units of a group."""
    return [f"results/recal/{sample}-{unit}.bam" for sample, unit in get_normal_units(group)]


def get_matched_normal_pileup(wildcards):
    """Pooled pileup summary of all normals of the group a tumor unit belongs to."""
    group = get_group_of_unit(wildcards.sample, wildcards.unit)
    if not get_normal_units(group):
        return []
    return f"results/summaries/{group}.normal.table"


def get_contamination_tables(wildcards):
    """Contamination tables of all tumor units of a group."""
    return [f"results/contamination/{sample}-{unit}.table" for sample, unit in get_tumor_units(wildcards.group)]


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


def get_rename_contigs(path=config["ref"]["rename_map"]):
    """Comma-separated list of the contigs (first column) of the rename map."""
    with open(path) as rename_map:
        return ",".join(line.split("\t")[0] for line in rename_map if line.strip())
