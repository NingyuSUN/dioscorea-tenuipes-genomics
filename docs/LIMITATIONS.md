# Limitations and scope

The [README](../README.md) shows the headline numbers. This page keeps the full quality-control detail and states what each number and each check does and does not establish. Exact values, denominators, thresholds and source-record checksums are in the [QC snapshot](provenance/qc_summary.json).

## Provenance of the reported numbers

- The quality-control values are preserved results from September–October 2026. No analysis was rerun for the documentation.
- Full input and result archives are retained separately and are not included in this repository. Large sequencing data and manuscript drafts are not included either.
- The source-record checksums in the QC snapshot identify preserved small records. They are not a public raw-data release.
- The README banner and the [pipeline diagrams](figures/README.md) are method maps. Arrows do not certify completed runs, biological validity or a causal mechanism.

## Reference assembly and reads

| Metric | Current h2 reference / recorded input |
|---|---:|
| Assembled sequence | 403,772,333 bp |
| Contigs | 9,423 |
| Contig N50 / N90 | 103,611 / 19,037 bp |
| Longest contig | 2,824,417 bp |
| Filtered Nanopore input | 862,169 reads; 19.24 Gb; read N50 36,881 bp |
| Reference Illumina input | 23.32 Gb; reported read count combines R1 and R2 |

- Assembly statistics refer to the original contigs (assembly label `h2`), which also provide the population-analysis coordinates.
- N50 describes sequence continuity; it does not measure consensus accuracy or genome completeness.
- Reference-guided scaffold lengths are evaluated separately, and reference-guided scaffolds remain candidate structures.
- Mitochondrial assembly attempts do not constitute a complete mitochondrial reference.
- The assembly module of the Snakemake workflow (scripts 01–15) is a template. The original runs used an unrecorded environment, so the module documents the chain rather than reproducing the original assembly.

## Population panels and filter sensitivity

The source dataset contains **16 study individuals and three public comparators**. Two study individuals are excluded from every panel, leaving **14 study individuals** in the main analysis. The QC snapshot and the filtering script record one reason for each: a very low supported-genotype fraction and exceptional heterozygosity. The script also marks both as user-authorized exclusions. The [population-analysis notes](RUN_POPULATION_ANALYSIS.md) state the reason differently: the original reads/BAM of the two samples could not be recovered for inspection. These are two recorded sample-specific exclusions, not a universal sample-missingness cutoff. The supplementary panel contains the 14 retained individuals plus the three public comparators.

Passing biallelic SNPs are retained. Low-quality or partial genotypes, including calls with missing required quality values, are masked as missing. Allele counts are recalculated after masking and sample selection. DP is read depth; GQ is genotype quality; MAC is minor allele count.

| Panel — same 14 study individuals | Genotype thresholds | Maximum missing calls per site | Retained SNPs | LD-pruned PCA SNPs |
|---|---|---:|---:|---:|
| Main | DP 5–100; GQ ≥20 | 10% | 5,564,311 | 37,566 |
| Strict | DP 8–60; GQ ≥30 | 10% | 3,969,581 | 32,805 |
| Complete-call | DP 5–100; GQ ≥20 | 0% | 3,367,199 | 34,908 |

- All three site panels require **MAC ≥1**. The 10% rule is per site, permitting at most one missing individual among 14.
- PCA additionally uses **MAC ≥2**, 1-kb within-contig spacing and PLINK `--indep-pairwise 50kb 1 0.2` to reduce linkage disequilibrium (LD) within contigs. See [filtering](../scripts/32_filter_population_variants.py) and [PCA preparation](../scripts/33_run_population_structure.py).
- Compared with the main analysis, first-two-PC pairwise-distance correlations are **0.99984** for stricter filtering, **0.99993** for complete calls and **0.99949** for the separate **7,829-SNP, one-per-contig** panel. These describe consistency on the same 14 individuals under the tested choices, rather than independent validation or genotype accuracy.
- PCA, ADMIXTURE and FST are descriptive with 4, 4 and 6 individuals per locality. Statistical clusters are not proof of ancestral populations, migration or hybridization, and no all-sites denominator is available for diversity statistics. The full list is under [scope boundaries](RUN_POPULATION_ANALYSIS.md#scope-boundaries).

## Workflow replay and engineering checks

- The [2026-09-24 replay](WORKFLOW_VERIFICATION.md) completed 19 of 19 Snakemake jobs with the software versions of the original runs. The genotype records of all 24 BCF files, all PLINK panels, PCA eigenvectors and eigenvalues, ADMIXTURE Q matrices and CV errors, all FST estimates and all population-report tables were byte-identical to the original runs. Relationship and influence summaries were equal to floating-point precision.
- One substantive difference remained: the Neighbor-Net split weights of one leave-one-out panel differed by up to 7 × 10⁻⁴ because near-ties change the circular ordering. Every locality's own split kept a positive weight under every alternative ordering found.
- The replay started from the population VCF and shows that the computation is reproducible from that VCF with the recorded software. It did not replay the assembly, it is not new biological evidence, and this release does not rerun it.
- The later-analysis targets cover locus trees and concordance, regional and balanced-sample FST, and conditional chloroplast simulation and validation; the bounded chloroplast tree driver is a separate optional target, and the 22 configured historical stages add explicit preparation and comparison chains with a read-only preflight. All of these have engineering checks and dry-run validation only. They do not extend the 2026-09-24 replay claim, and real-data replay of the historical stages remains untested.
- The [source release checks](PUBLIC_CODE_RELEASE_2026-10-16.md) and [historical-script portability checks](PORTABLE_SCRIPTS_2026-10-16.md) cover code, small artificial tests, documentation and dry-run planning. Their 119 tests, 22 entry-point checks and 6 portable dry runs use artificial fixtures, fake executables and planning runs. They establish the configuration and orchestration behavior exercised by the tests, not scientific reproduction or biological validity.
- Paths in the configuration files are examples. `snakemake -n` needs local copies of the study inputs (population VCF, sample manifest and audit package), which are not distributed here; `workflow/tests/dryrun.sh` plans the same rules on placeholder inputs. The population scripts assert this dataset's 19 samples and panel sizes, so they do not run unchanged on other data.
- The workflow does not wrap the organelle scripts (16–20, 35–43), the historical variant-calling and audit scripts (21–31) or the public-data probes (48, 50–52). The input audit (scripts 30–31) is therefore run separately; the workflow's report step reads a sample-QC table from the configured audit package.

## Nuclear-marker and plastid checks

- **Nuclear markers:** the 173-locus, 12-taxon panel uses BUSCO complete single-copy candidates, proteins ≥50 amino acids with ≥95% canonical residues and no internal stops, ≥80% taxon/column occupancy, ≥50 retained alignment columns and ≥50% coverage for each present sequence. The [matrix builder](../scripts/research/nuclear/build_busco_matrices.py) also records the `2661at3193` exclusion.
- **Protein–genome correspondence:** extraction and translation of mapped CDS reproduced **149 of 173** marker proteins exactly. All **24 non-exact or partial matches were retained**. This is an internal sequence-correspondence check at aligner-selected coordinates, not independent read validation or a genome-wide accuracy estimate. See the [CDS audit implementation](../scripts/research/nuclear/historical/genomic_cds_translation.py).
- **Plastid checks:** orientation and inverted-repeat normalization, conservative read-backed recovery for selected samples, and alignment, model, masking and source-sensitivity comparisons. Read-backed checks apply to the selected recovered samples, not every public plastome. See the [chloroplast script catalogue](SCRIPT_CATALOG.md#chloroplast-comparison-and-topology-controls).

## Comparative analyses

Nuclear and chloroplast relationships are evaluated separately. Conditional simulations describe outcomes under stated model assumptions; they do not give a calibrated probability of hybridization or prove a single evolutionary mechanism. The nuclear, chloroplast and matched *D. panthaica* panels have distinct taxon, site and evidence requirements and are not interchangeable inputs; see the [later-analysis contracts](../workflow/research/README.md).

## Retained historical scripts

A few older scripts are retained for inspection: **22** relabels chromosomes without a full coordinate transformation; **24** reconstructs incomplete hints and is unsuitable for annotation; **27** is a repeat-analysis template whose resource settings need review. Current contig-coordinate population analyses use **32–55**; transcript-structure evidence uses **29**.

## Software versions

[software_versions.md](../software_versions.md) records the software and package versions actually found in run logs and environment receipts, including stage-specific differences. The [evidence table](provenance/software_versions.tsv) supplies version excerpts and source hashes, and environment templates and this release's code-check environment are identified separately. Exact historical runtime versions were not established for several tools, including Guppy, Flye, Medaka, Hypo and GATK; configuration-template versions must not be substituted for them. The original population analysis used bcftools 1.13, which conda cannot install alongside Python 3.12, so the conda environments resolve to a current bcftools.
