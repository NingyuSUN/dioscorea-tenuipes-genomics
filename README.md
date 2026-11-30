<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="Dioscorea tenuipes reference assembly of 403.8 Mb and a population panel of 5.56M SNPs from 14 individuals. All 19 Snakemake replay jobs completed, with identical genotype records across 24 BCFs and one Neighbor-Net near-tie difference." />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/dioscorea-tenuipes-genomics/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/dioscorea-tenuipes-genomics/ci.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="CI tests" /></a>
  <a href="workflow/README.md"><img src="https://img.shields.io/badge/Snakemake-%E2%89%A58-197A56?labelColor=03522D&amp;style=flat-square" alt="Snakemake 8 or later" /></a>
  <a href="workflow/envs/ci.yaml"><img src="https://img.shields.io/badge/Python-3.12-197A56?labelColor=03522D&amp;style=flat-square" alt="Python 3.12 in CI" /></a>
  <a href="docs/WORKFLOW_VERIFICATION.md"><img src="https://img.shields.io/badge/Snakemake%20replay-19%2F19%20jobs-03522D?labelColor=03522D&amp;style=flat-square" alt="Snakemake replay completed 19 of 19 jobs" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-197A56?labelColor=03522D&amp;style=flat-square" alt="MIT license" /></a>
</p>

Genomics code for *Dioscorea tenuipes* with a replay-checked population workflow: a Snakemake replay from the population
VCF **reproduced the genotype records of all 24 BCF files and the PCA eigenvectors, ADMIXTURE Q matrices and FST estimates
byte for byte**, with one documented Neighbor-Net near-tie difference, and CI runs 119 tests plus dry-run and
frozen-directory guards on every push.
The analysis rests on a Nanopore reference assembly of 403,772,333 bp in 9,423 contigs and extends to annotation,
organelle validation and nuclear–chloroplast comparisons.

<a name="quality-control"></a>

## Assembly & Pipeline Highlights

| Area | Recorded result | Scope |
|---|---|---|
| Reference assembly | **403,772,333 bp** in **9,423** contigs · N50 / N90 **103,611 / 19,037 bp** · longest 2,824,417 bp | Original contigs (assembly label `h2`); continuity, not base accuracy or completeness |
| Sequencing input | Nanopore **862,169** filtered reads, **19.24 Gb**, read N50 36,881 bp · reference Illumina **23.32 Gb** | Illumina yield counts R1 and R2 read ends together |
| Population panels | Main **5,564,311** SNPs · strict 3,969,581 · complete-call 3,367,199 | PASS biallelic SNPs in the same 14 of 16 study individuals |
| PCA input | **37,566** LD-pruned SNPs · strict 32,805 · complete-call 34,908 | MAC ≥2, 1-kb spacing, PLINK `--indep-pairwise 50kb 1 0.2` |
| Filter sensitivity | PCA distance correlations **0.99984** · **0.99993** · **0.99949** against the main panel | Strict, complete-call and 7,829-SNP one-per-contig panels; consistency, not validation |
| Workflow replay | **19/19** Snakemake jobs; genotype records of all **24** BCF files, PCA eigenvectors, ADMIXTURE Q matrices and FST estimates byte-identical | Replay starts from the population VCF, after assembly. One Neighbor-Net near-tie differed. |
| Nuclear-marker check | **149 of 173** marker proteins reproduced exactly from mapped CDS | Internal correspondence check; the other 24 were retained |
| Engineering checks | **119** tests passed · **22/22** entry-point checks · **6/6** portable dry runs | Artificial fixtures and planning runs only |

The [QC snapshot](docs/provenance/qc_summary.json) records exact values, thresholds and source checksums for the assembly,
read, population and marker results. The replay and engineering counts come from the original
[workflow verification record](docs/WORKFLOW_VERIFICATION.md) and [portability checks](docs/PORTABLE_SCRIPTS_2026-10-16.md).
What each number does and does not show is in [docs/LIMITATIONS.md](docs/LIMITATIONS.md).

## 30-Second Quickstart

Plan the population and assembly workflows on placeholder inputs. This needs only Snakemake 8 or later and executes no job.

```bash
git clone https://github.com/NingyuSUN/dioscorea-tenuipes-genomics.git && cd dioscorea-tenuipes-genomics
conda create -y -n snakemake -c conda-forge -c bioconda 'snakemake-minimal>=8'
conda activate snakemake
bash workflow/tests/dryrun.sh
```

The last line should read `Dry run, lint and frozen-directory guard: OK`. A full rerun needs the study's population VCF,
sample manifest and audit package, which are not distributed here. The scripts assert this dataset's samples and panel
sizes, so they do not run unchanged on other data.

```bash
# Edit config/config.yaml: input paths, a new results_dir, and tool locations
snakemake -n                                     # dry run
snakemake --profile workflow/profiles/default    # run (16 cores, 26 GB memory cap)
```

The default target runs population filtering and structure (scripts 32–34), relationships (44–47b and 49) and sample
influence (53–55). Assembly and annotation (01–15) are an optional template; see the [rule map](workflow/README.md).

## What the Code Covers

| Analysis | Scripts | What they do |
|---|---|---|
| Assembly, polishing and annotation | [01–15, 23–29](docs/SCRIPT_CATALOG.md#assembly-annotation-organelles-and-population-analysis) | Basecall, assemble with Flye, polish, assess, annotate genes and repeats, audit scaffolds |
| Population variants and structure | [21–22, 30–34](docs/SCRIPT_CATALOG.md#assembly-annotation-organelles-and-population-analysis) | Call and audit variants, mask genotypes, build panels, estimate PCA, ADMIXTURE and FST |
| Relationships and sensitivity | [44–55](docs/SCRIPT_CATALOG.md#assembly-annotation-organelles-and-population-analysis) · [research/population](docs/SCRIPT_CATALOG.md#later-population-sensitivity) | Relatedness, trees and networks; sample-influence, allele-balance and regional checks |
| Organelle evidence | [16–20, 35–43](docs/SCRIPT_CATALOG.md#assembly-annotation-organelles-and-population-analysis) | Recover candidate organelle sequences, annotate the plastome, check sequence differences against reads |
| Nuclear markers and phylogeny | [research/nuclear](docs/SCRIPT_CATALOG.md#nuclear-markers-and-gene-concordance) · [research/panthaica](docs/SCRIPT_CATALOG.md#d-panthaica-matched-marker-comparison) | BUSCO matrices, gene trees and concordance; matched *D. panthaica* comparison |
| Chloroplast and lineage-sorting models | [research/chloroplast](docs/SCRIPT_CATALOG.md#chloroplast-comparison-and-topology-controls) · [nuclear_ils](docs/SCRIPT_CATALOG.md#nuclear-multispecies-coalescent-simulations) · [chloroplast_ils](docs/SCRIPT_CATALOG.md#conditional-chloroplast-genealogies-and-distance-scenarios) | Plastome panels and topology controls; conditional coalescent simulations |

Later-analysis targets (`research_all`) cover locus trees and concordance, regional and balanced-sample FST, and conditional
chloroplast simulation and validation. They and the [22 configured historical stages](workflow/portable/README.md) are
separate, opt-in workflows with their own [input contracts](workflow/research/README.md).

## Analysis Design

- **Filters were fixed before population results were examined.** Genotype masking, site missingness and allele-count
  thresholds were set first, with strict and complete-call panels as built-in sensitivity checks.
  [Filters and methods](docs/RUN_POPULATION_ANALYSIS.md)
- **Inputs are audited before analysis.** A separate audit (scripts 30–31, outside the Snakemake workflow) uses a compiled
  HTSlib helper to compare alleles and genotypes across the complete joint-call and population VCFs.
  [Audit runbook](docs/POPULATION_AUDIT_RUNBOOK.md)
- **Completed results are guarded.** The workflow stops if an output root overlaps a directory listed in `frozen_dirs`,
  the main population drivers refuse to reuse a non-empty output directory, and the primary population outputs are
  write-protected. [Safety design](workflow/README.md#safety-design)
- **Population coordinates stay on the original contigs.** The current analyses (scripts 32–55) keep every position on
  the 9,423 contigs; reference-guided scaffolds are candidate structures only.
- **Versions come from evidence.** Software versions are taken from run logs and receipts, and unknown versions stay
  marked unknown. [Software versions](software_versions.md)

<details>
<summary>View the population workflow diagram</summary>

![Population filtering, structure, relationships and sensitivity workflow](docs/figures/pipeline_population.svg)

</details>

## Documentation & Artifacts

| Resource | Entry point |
|---|---|
| Script catalogue | [Purpose of every analysis script](docs/SCRIPT_CATALOG.md) · [Dependencies by module](script_dependencies.md) |
| Workflows | [Snakemake rule map and safety design](workflow/README.md) · [Later-analysis contracts](workflow/research/README.md) · [Configured historical stages](workflow/portable/README.md) |
| QC evidence | [Aggregate QC snapshot](docs/provenance/qc_summary.json) · [Population filters and methods](docs/RUN_POPULATION_ANALYSIS.md) · [Input audit runbook](docs/POPULATION_AUDIT_RUNBOOK.md) |
| Verification records | [Workflow replay](docs/WORKFLOW_VERIFICATION.md) · [Code release checks](docs/PUBLIC_CODE_RELEASE_2026-10-16.md) · [Portability checks](docs/PORTABLE_SCRIPTS_2026-10-16.md) · [Network solver audit](docs/NETWORK_SOLVER_AUDIT.md) |
| Software versions | [Recorded versions by stage](software_versions.md) · [Version evidence table](docs/provenance/software_versions.tsv) |
| Pipeline diagrams | [Overview](docs/figures/pipeline_overview.svg) · [Population](docs/figures/pipeline_population.svg) · [Comparative](docs/figures/pipeline_comparative.svg) · [Generator notes](docs/figures/README.md) |
| Limitations | [Full QC detail and what each result does and does not show](docs/LIMITATIONS.md) |
| Project record | [Project index](PROJECT_INDEX.md) · [Source map](workflow/research/SOURCE_MAP.csv) · [Snakefile](Snakefile) |

Large sequencing data and manuscript drafts are not included in this repository. Reference-guided scaffolds remain candidate
structures, and conditional simulations do not prove an evolutionary mechanism ([limitations](docs/LIMITATIONS.md)).
Code is released under the [MIT License](LICENSE).
