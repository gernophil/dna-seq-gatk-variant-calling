Annotated variant calls (VEP) as gzipped VCF file, one file per patient group.
Multiallelic sites were split into one record per alternative allele (vt decompose).
Calls that do not pass the filters are kept and marked in the ``FILTER`` column with the name of the filter (e.g. ``panel_of_normals``, ``contamination``, ``germline`` or ``strand_bias``) instead of ``PASS``.
