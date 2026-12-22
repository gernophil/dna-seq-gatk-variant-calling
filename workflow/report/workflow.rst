Somatic small variants (SNVs and indels) were called for each patient group following the `GATK best practices for somatic short variant discovery`_.
Reads were mapped onto {{ snakemake.config["ref"]["species"] }} build {{ snakemake.config["ref"]["build"] }} (Ensembl release {{ snakemake.config["ref"]["release"] }}) with `BWA mem`_, using one read group per sequencing unit.
{% if snakemake.config["params"]["trimmomatic"]["use"] %}
Reads were trimmed with Trimmomatic_ before mapping.
{% else %}
Reads were not trimmed before mapping.
{% endif %}
Duplicates were marked, but not removed, with Picard_, followed by base quality score recalibration (BQSR) with GATK_ using known variants from Ensembl.

All tumor and normal samples of a patient group were analyzed together with the GATK_ Mutect2 caller, with the germline samples declared as normals.
A panel of normals (1000 Genomes) and population allele frequencies (gnomAD) were provided to Mutect2.
Sites of the panel of normals were still called, so that they are visible in the results as filtered (``panel_of_normals``).
Read orientation artifacts were modelled per group (LearnReadOrientationModel), and cross-sample contamination was estimated for each tumor sample (GetPileupSummaries and CalculateContamination), using the pooled normal samples of the group as matched normal.
Calls were filtered with FilterMutectCalls based on these estimates.
Filtered calls are kept in the results and marked in the ``FILTER`` column.

Multiallelic sites were split into one record per alternative allele with vt_ decompose, and variant effects were predicted with VEP_{% if snakemake.config["params"]["vep"]["plugins"] %} (plugins: {{ snakemake.config["params"]["vep"]["plugins"] | join(", ") }}){% endif %}.
In addition, quality control was performed with FastQC_, Samtools_, and Picard_ and aggregated into an interactive report via MultiQC_.

.. _GATK best practices for somatic short variant discovery: https://gatk.broadinstitute.org/hc/en-us/articles/360035894731-Somatic-short-variant-discovery-SNVs-Indels
.. _GATK: https://gatk.broadinstitute.org/
.. _BWA mem: http://bio-bwa.sourceforge.net/
.. _Trimmomatic: http://www.usadellab.org/cms/?page=trimmomatic
.. _Picard: https://broadinstitute.github.io/picard
.. _vt: https://genome.sph.umich.edu/wiki/Vt
.. _VEP: https://www.ensembl.org/info/docs/tools/vep/index.html
.. _MultiQC: http://multiqc.info/
.. _Samtools: http://samtools.sourceforge.net/
.. _FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
