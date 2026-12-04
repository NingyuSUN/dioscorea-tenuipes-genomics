<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="Dioscorea tenuipes reference assembly of 403.8 Mb in 9,423 contigs and a population panel of 5.56M SNPs across 14 individuals. All 19 Snakemake replay jobs completed with byte-identical genotype records across 24 BCFs and one Neighbor-Net near-tie difference." />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/dioscorea-tenuipes-genomics/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/dioscorea-tenuipes-genomics/ci.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="CI tests" /></a>
  <a href="workflow/README.md"><img src="https://img.shields.io/badge/Snakemake-%E2%89%A58-197A56?labelColor=03522D&amp;style=flat-square" alt="Snakemake 8 or later" /></a>
  <a href="workflow/envs/ci.yaml"><img src="https://img.shields.io/badge/Python-3.12-197A56?labelColor=03522D&amp;style=flat-square" alt="Python 3.12 in CI" /></a>
  <a href="docs/WORKFLOW_VERIFICATION.md"><img src="https://img.shields.io/badge/Snakemake%20replay-19%2F19%20jobs-03522D?labelColor=03522D&amp;style=flat-square" alt="Snakemake replay completed 19 of 19 jobs" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-197A56?labelColor=03522D&amp;style=flat-square" alt="MIT license" /></a>
</p>

<p align="center"><a href="docs/WORKFLOW_VERIFICATION.md"><strong>19/19 Replay Record</strong></a> · <a href="docs/provenance/qc_summary.json">QC Snapshot</a> · <a href="docs/SCRIPT_CATALOG.md">Script Catalogue</a> · <a href="workflow/README.md">Snakemake Rule Map</a></p>

**Dioscorea tenuipes Genomics** contains the reference genome assembly templates, comparative organelle/nuclear phylogenomics code, and replay-verified population workflow for *Dioscorea tenuipes*. Replayed from the population VCF (`5,564,311` PASS biallelic SNPs across `14` individuals), Snakemake completed **`19/19` jobs** and reproduced the genotype records of all **`24` BCF files**, **PCA eigenvectors**, **ADMIXTURE $Q$ matrices**, and **$F_{\text{ST}}$ estimates byte-for-byte** (with one documented Neighbor-Net near-tie difference). Underlying analyses rest on a Nanopore + Illumina reference assembly of **`403,772,333 bp`** across **`9,423` contigs** (`N50 = 103,611 bp`).

<a name="quality-control"></a>

## Assembly &amp; Replay Highlights

| Area | Recorded result | Scope &amp; verification |
|---|---|---|
| **Reference assembly** | **`403,772,333 bp`** in **`9,423`** contigs · N50 / N90 **`103,611 / 19,037 bp`** · longest `2,824,417 bp` | Original contigs (`h2`); continuity metrics ([`qc_summary.json`](docs/provenance/qc_summary.json)) |
| **Sequencing input** | Nanopore **`862,169`** filtered reads, **`19.24 Gb`**, read N50 `36,881 bp` · Illumina **`23.32 Gb`** | Illumina yield sums R1 and R2 read ends |
| **Population &amp; PCA panels** | Main **`5,564,311`** SNPs (**`37,566`** LD-pruned) · strict `3,969,581` (`32,805`) · complete `3,367,199` (`34,908`) | PASS biallelic SNPs in `14` of `16` individuals (`MAC ≥2`, `1 kb` spacing, PLINK `50kb 1 0.2`) |
| **Filter sensitivity** | PCA distance correlations **`0.99984`** · **`0.99993`** · **`0.99949`** vs main panel | Strict, complete-call, and `7,829`-SNP one-per-contig sensitivity panels |
| **Snakemake VCF replay** | **`19/19`** jobs · **`24`** BCF genotype sets, PCA eigenvectors, ADMIXTURE $Q$, and $F_{\text{ST}}$ byte-identical | Replayed post-assembly from the population VCF; `1` Neighbor-Net near-tie differed |
| **Nuclear-marker check** | **`149 of 173`** marker proteins reproduced exactly from mapped CDS | Internal correspondence audit; remaining `24` retained |
| **CI &amp; portable checks** | **`138`** unit tests (`119` CI core + regressions) · **`22/22`** portable entry points · **`6/6`** dry runs | Synthetic fixtures, provenance SHA-256 checks, and planning guards |

Exact thresholds and source checksums are archived in [docs/provenance/qc_summary.json](docs/provenance/qc_summary.json), [docs/WORKFLOW_VERIFICATION.md](docs/WORKFLOW_VERIFICATION.md), and [docs/PORTABLE_SCRIPTS_2026-10-16.md](docs/PORTABLE_SCRIPTS_2026-10-16.md); scope boundaries are detailed in [docs/LIMITATIONS.md](docs/LIMITATIONS.md).

## 30-Second Quickstart

Verify the unit suite, provenance SHA-256 manifests, and all `22` portable historical entry points immediately on Python 3.10+ with zero third-party installs:

```bash
git clone https://github.com/NingyuSUN/dioscorea-tenuipes-genomics.git && cd dioscorea-tenuipes-genomics
python3 -m unittest discover -s tests -q
python3 workflow/tests/portable_checks.py
```

Expected stdout verification (executes fixture tests, frozen-manifest SHA-256 checks, and CLI `--help` / config safety gates):

```text
Ran 138 tests in 14.9s
OK (skipped=25)
22/22 portable entry points: safe help, explicit execution flag, valid configuration examples. No analysis executed.
```

<details>
<summary>Run Snakemake >=8 DAG dry-run, lint, frozen-directory guard, and full VCF replay</summary>

```bash
conda create -y -n snakemake -c conda-forge -c bioconda 'snakemake-minimal>=8'
conda activate snakemake
bash workflow/tests/dryrun.sh
# Expected final line: Dry run, lint and frozen-directory guard: OK

# Full replay (requires external study VCF, sample manifest, and edited config/config.yaml):
snakemake -n
snakemake --profile workflow/profiles/default    # 16 cores, 26 GB memory cap
```

The default target runs population filtering/structure (`32–34`), relationships (`44–47b`, `49`), and sample influence (`53–55`); assembly/annotation (`01–15`) and `research_all` are opt-in ([workflow/README.md](workflow/README.md) · [workflow/research/README.md](workflow/research/README.md)).

</details>

## How the Pipeline &amp; Safety Guards Work

| Stage / Module | Scripts &amp; Workflow Rules | Reproducibility &amp; Safety Guarantee |
|---|---|---|
| **1. Assembly, Polishing &amp; Organelles** | [`01–20, 23–29, 35–43`](docs/SCRIPT_CATALOG.md#assembly-annotation-organelles-and-population-analysis) · [`workflow/rules/assembly.smk`](workflow/rules/assembly.smk) | Flye Nanopore assembly, Illumina polishing, repeat/gene annotation, and plastome read-backed validation; population coordinates stay strictly on the `9,423` original `h2` contigs. |
| **2. HTSlib Joint-VCF Audit** | [`21–22, 30–31`](docs/SCRIPT_CATALOG.md#assembly-annotation-organelles-and-population-analysis) · [`docs/POPULATION_AUDIT_RUNBOOK.md`](docs/POPULATION_AUDIT_RUNBOOK.md) | Compiled C/HTSlib helper (`compare_population_genotypes.c`) audits allele and genotype concordance between joint-call and population VCFs before downstream filtering. |
| **3. Locked PopGen &amp; Sensitivity** | [`32–34, 44–55`](docs/SCRIPT_CATALOG.md#assembly-annotation-organelles-and-population-analysis) · [`research/population`](docs/SCRIPT_CATALOG.md#later-population-sensitivity) | Fixes genotype masking, missingness, and MAC thresholds prior to PCA, ADMIXTURE, $F_{\text{ST}}$, Neighbor-Net, and leave-one-individual-out sensitivity checks. |
| **4. Nuclear &amp; Plastid Phylogenomics** | [`research/nuclear`](docs/SCRIPT_CATALOG.md#nuclear-markers-and-gene-concordance) · [`panthaica`](docs/SCRIPT_CATALOG.md#d-panthaica-matched-marker-comparison) · [`chloroplast`](docs/SCRIPT_CATALOG.md#chloroplast-comparison-and-topology-controls) · [`nuclear_ils`](docs/SCRIPT_CATALOG.md#nuclear-multispecies-coalescent-simulations) · [`chloroplast_ils`](docs/SCRIPT_CATALOG.md#conditional-chloroplast-genealogies-and-distance-scenarios) | Builds BUSCO locus trees/gCF, matched *D. panthaica* comparisons, plastome topology controls, and conditional multispecies coalescent simulations. |
| **5. Frozen-Dir &amp; Hash Guards** | [`workflow/README.md#safety-design`](workflow/README.md#safety-design) · [`workflow/research/SOURCE_MAP.json`](workflow/research/SOURCE_MAP.json) | Aborts if `results_dir` overlaps `frozen_dirs` or a non-empty output folder; CI verifies SHA-256 digests of tracked scripts and portable helpers. |

<details>
<summary>View the population filtering, structure, relationships, and sensitivity workflow diagram</summary>

![Population filtering, structure, relationships, and sensitivity workflow](docs/figures/pipeline_population.svg)

</details>

## Documentation &amp; Artifacts

| Resource | Entry point |
|---|---|
| Script &amp; workflow maps | [Script catalogue](docs/SCRIPT_CATALOG.md) · [Module dependencies](script_dependencies.md) · [Snakemake rule map](workflow/README.md) · [Later-analysis contracts](workflow/research/README.md) · [22 portable stages](workflow/portable/README.md) |
| QC &amp; audit evidence | [Aggregate QC snapshot](docs/provenance/qc_summary.json) · [Population filter methods](docs/RUN_POPULATION_ANALYSIS.md) · [HTSlib VCF audit runbook](docs/POPULATION_AUDIT_RUNBOOK.md) |
| Replay &amp; release checks | [19/19 workflow replay](docs/WORKFLOW_VERIFICATION.md) · [Public code release checks](docs/PUBLIC_CODE_RELEASE_2026-10-16.md) · [Portability checks](docs/PORTABLE_SCRIPTS_2026-10-16.md) · [Network solver audit](docs/NETWORK_SOLVER_AUDIT.md) |
| Versions, diagrams &amp; scope | [Recorded software versions](software_versions.md) ([TSV](docs/provenance/software_versions.tsv)) · [Pipeline SVGs](docs/figures/README.md) · [Project index](PROJECT_INDEX.md) · [Limitations](docs/LIMITATIONS.md) |

## Scope &amp; License

Raw sequencing reads, large VCFs, and manuscript drafts are not distributed in this repository; reference-guided scaffolds remain candidate structures and conditional coalescent simulations do not establish a single evolutionary mechanism ([limitations](docs/LIMITATIONS.md)). Code is released under the [MIT License](LICENSE).
