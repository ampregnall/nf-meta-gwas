# nf-meta-gwas

A Nextflow pipeline for multi-population GWAS summary statistics processing, meta-analysis, and downstream functional interpretation including fine-mapping, gene prioritisation, heritability estimation, and tissue/cell type enrichment analysis.

## Introduction

**nf-meta-gwas** takes raw GWAS summary statistics from one or more cohorts and populations, harmonises them to a common reference genome (GRCh38), performs LD-score regression (LDSC) intercept correction for genomic inflation, and runs fixed-effects inverse-variance weighted (IVW) meta-analysis within and across populations.

Downstream modules cover the full post-GWAS functional interpretation workflow:

- **Visualisation** — Manhattan and QQ plots for every input GWAS and meta-analysis result, with ggplot-style styling, per-chromosome significance colouring, and nearest-gene annotation for genome-wide significant loci
- **Lead variant extraction** — genome-wide significant loci identified and aggregated across populations
- **ABF fine-mapping** — Approximate Bayes Factor 99% credible sets per locus
- **Gene prioritisation** — MAGMA gene-level analysis, MAGMA tissue expression analysis (GTEx v8), PoPS polygenic priority scores, and FLAMES integrative gene scoring
- **Heritability estimation** — SNP heritability on meta-analysis summary statistics
- **Tissue/cell type enrichment** — LDSC-CTS partitioned heritability

The pipeline is written in [Nextflow](https://www.nextflow.io/) and uses containers to ensure reproducibility, with [Apptainer](https://apptainer.org/) on HPC clusters. All compute-intensive steps are designed to run on an HPC cluster via the LSF scheduler.

### Citation

nf-meta-gwas is currently in active development and has not yet been formally published. If you use this pipeline in your research, please cite the GitHub repository:

> Pregnall, A. (2025). *nf-meta-gwas*. GitHub. https://github.com/ampregnall/nf-meta-gwas

---

## Pipeline overview

```
Raw summary statistics (per cohort × population)
        │
        ▼
┌─────────────────────────────────────────────────────────────┐
│  MUNGE_SUMSTATS                                             │
│  • Build inference and liftover to GRCh38 (if needed)       │
│  • Basic QC, and removal of palindromic SNPs                │
│  • Check SNPs against GRCh38 and dbSNP 155 (MungeSumstats)  │
│  • Remove duplicates                                        │
│  • MAC filter                                               │
└─────────────────────────────────────────────────────────────┘
        │
        ├──────────────────────────────────────────────────────────►  PLOT_INPUT_GWAS
        │                                                              Manhattan + QQ per input GWAS
        ▼
┌─────────────────────────────────────────────────────────────┐
│  LDSC_CORRECTION                                            │
│  • Filter to HapMap3 SNPs                                   │
│  • Estimate h² and LDSC intercept                           │
│  • Correct SE/Z/P if intercept > 1                          │
│  • Export per-cohort h² results                             │
└─────────────────────────────────────────────────────────────┘
        │
        ▼
┌─────────────────────────────────────────────────────────────┐
│  META_ANALYZE (per chromosome)                              │
│  • Fixed-effects IVW meta-analysis                          │
│  • Within-population and across-population                  │
│  • Cochran's Q heterogeneity statistics                     │
│  • MLOG10P computed natively from Z (handles underflow)     │
└─────────────────────────────────────────────────────────────┘
        │
        ├──────────────┬──────────────┬──────────────┬──────────────────────────────┐
        ▼              ▼              ▼              ▼                              ▼
┌──────────────┐ ┌──────────┐ ┌──────────────┐ ┌─────────────────┐   ┌────────────────────┐
│ EXTRACT_LEAD │ │HERITABI- │ │ TISSUE_      │ │ PLOT_META_GWAS  │   │ PREPARE_MAGMA_INPUT│
│ _VARIANTS    │ │LITY      │ │ ENRICHMENT   │ │ Manhattan + QQ  │   │ → MAGMA_GENE       │
│ • GWS loci   │ │ • LDSC   │ │ • LDSC-CTS   │ │ per meta result │   │   ├─ MAGMA_TISSUE  │
│ • nearest    │ │   h² on  │ │ • tissue and │ │                 │   │   │  (GTEx v8)      │
│   gene       │ │   meta   │ │   cell type  │ └─────────────────┘   │   └─ POPS          │
└──────┬───────┘ └──────────┘ └──────────────┘                       └────────┬───────────┘
       │                                                                        │
       ▼                                                                        │
┌─────────────────────────────────────────────────────────────┐                │
│  ABF_FINEMAPPING  (GWS loci only)                           │                │
│  • 99% ABF credible sets per locus                          │                │
│  • SNPID format: CHR:POS:NEA:EA                             │                │
└──────────────────────────┬──────────────────────────────────┘                │
                           │                                                    │
                           ▼                                                    │
┌─────────────────────────────────────────────────────────────┐                │
│  PREPARE_FLAMES_INPUTS                                      │                │
│  • Per-locus credset files                                  │                │
│  • Genomic locus file (±500 kb windows)                     │                │
│  • FLAMES index file (relative paths)                       │                │
└──────────────────────────┬──────────────────────────────────┘                │
                           │◄──────────────────────────────────────────────────┘
                           │  (join: MAGMA genes.out, MAGMA gsa.out, PoPS preds, VEP + CADD)
                           ▼
┌─────────────────────────────────────────────────────────────┐
│  FLAMES                                                     │
│  • Annotate loci with SNP-to-gene evidence, MAGMA-Z, PoPS  │
│  • Score loci with XGBoost + PoPS model                     │
└─────────────────────────────────────────────────────────────┘
```

---

## Requirements

| Tool | Minimum version |
|------|----------------|
| [Nextflow](https://www.nextflow.io/docs/latest/install.html) | 26.10 |
| [Apptainer](https://apptainer.org/docs/user/latest/quick_start.html) | 1.3 (for `voltron` and `apptainer`) |

Container images are pulled automatically from the GitHub Container Registry (`ghcr.io/ampregnall/nf-meta-gwas`) and cached locally. No manual installation of R or Python packages is required.

---

## Quick start

```bash
# Clone the repository
git clone https://github.com/ampregnall/nf-meta-gwas.git
cd nf-meta-gwas

# Run on the Voltron HPC cluster
nextflow run main.nf \
  --input assets/samplesheet.csv \
  -profile voltron
```

For other systems, see [Execution profiles](#execution-profiles).

### Test the workflow wiring

Run every process as a stub, with no containers, reference data, or cluster jobs:

```bash
# All optional modules on
nextflow run main.nf -stub -profile test

# Optional modules off
nextflow run main.nf -stub -profile test -params-file tests/stub/core.json
```

To also check that every phenotype gets its reports and nothing is published, run `tests/stub/check.sh`. To check where every result is published, run `tests/stub/check_outputs.sh`, which publishes stub files to a temporary folder. To check the samplesheet rules, and that each row uses the right file, run `tests/stub/check_samplesheet.sh`. If you add, rename, or move an output on purpose, update `tests/stub/expected_outputs_*.txt`. To check that each meta-analysis task gets its chromosome from the right cohorts, run `tests/stub/check_chromosomes.sh`. To check the run reports, run `tests/stub/check_reports.sh`. CI runs lint, these checks, the parameter checks, and the tests below on every pull request.

The tests in `tests/R` and `tests/python` check the calculations, using made-up data with known answers. CI runs them in the production containers. To run them yourself, you need the same packages:

```bash
Rscript -e 'testthat::test_dir("tests/R", stop_on_failure = TRUE)'
python -m pytest tests/python
```

The harmonization tests in `tests/munge` use real SNPs, so they need the genome and dbSNP from the `mungesumstats` image:

```bash
docker run --rm --platform linux/amd64 -v "$PWD:/repo:ro" -w /repo <image> \
  Rscript -e 'testthat::test_dir("tests/munge", stop_on_failure = TRUE)'
```


This checks how the processes connect, not the analysis results. The `test` profile runs locally and doesn't publish outputs or reports. Always use it with `-stub`, and don't combine it with `voltron`.

New modules use static types. See [docs/static-typing.md](docs/static-typing.md).

### Module tests

These use [nf-test](https://www.nf-test.com/) 0.9.5, which needs Java 17 or later, to run one process at a time on made-up data:

```bash
nf-test test --profile docker   # in the production containers, like CI
nf-test test                    # with your own R and Python packages
nf-test test tests/modules/meta_analysis.nf.test
```

- `tests/modules` runs the real scripts and checks their results and the number of output files.
- `tests/wiring` covers the processes that need large reference files. It runs their real commands with fake tools, so it checks the options, inputs, and output names, but **not the results**.

On macOS, the `COLLECT_META_RESULTS` test needs GNU `sort` from Homebrew's `coreutils`, because the built-in `sort -V` uses a different order. The test files come from `tests/data/make_fixtures.py`, except for the ones in `tests/data/text` and `tests/wiring/data`, which you can edit by hand.

---

## Inputs

### Samplesheet

Pass the samplesheet path with `--input`. The file must be a comma-separated CSV with a header row and the following columns:

| Column | Type | Description |
|--------|------|-------------|
| `phenotype` | string | Phenotype identifier (e.g. `inguinal_hernia`) |
| `trait_type` | string | `binary` or `continuous` |
| `population` | string | Population code — one of `eur`, `afr`, `amr`, `eas`, `csa`, `mid` |
| `cohort` | string | Cohort identifier (e.g. `ukbb`) |
| `col_overrides` | string | Optional. Column names, if the file doesn't use [these](#raw-summary-statistics). Put the value in quotes |
| `sumstats` | path | Optional. Path to the summary statistics file. If empty, the pipeline looks in `raw_dir` |

Columns can be in any order. Each combination of phenotype, cohort, and population can only be listed once.

Example, where the second row uses a file in `raw_dir`:

```csv
phenotype,trait_type,population,cohort,sumstats
inguinal_hernia,binary,eur,ukbb,/project/gwas/ukbb_hernia_eur.tsv.gz
inguinal_hernia,binary,afr,ukbb,
```

### Raw summary statistics

If `sumstats` is empty, the file must be at:

```
{raw_dir}/{phenotype}/{cohort}-{phenotype}-{population}.sumstats.txt.gz
```

Rules for `sumstats`:

- **Relative paths start from the folder where you run `nextflow`**, not the samplesheet's folder.
- The file must exist. The pipeline checks every file before starting any tasks.
- The file must be **tab-separated** and end in `.txt`, `.tsv`, `.txt.gz`, or `.tsv.gz`. CSV doesn't work, even if you rename the file. Only compressed files can end in `.gz`.
- The path can't have spaces, backslashes, or the wildcards `* ? { } [ ]`. The file name must start with a letter, number, or `_`, and can only use letters, numbers, and `. _ + = -`.
- The file name can't contain `vcf.gz`, or end in `.sumstats.munged.txt.gz` or `.filter_stats.txt`. A file with the same name as a pipeline output could be overwritten.
- For remote paths, such as `https://` or `s3://`, Nextflow checks that the file exists and copies it to the work folder. You may need to set up plugins and credentials. `s3://`, `gs://`, and `az://` paths haven't been tested.

Rows that share a file must use different `col_overrides`, such as for a file with results for several traits. If they don't, the run stops if the rows are for the same phenotype, because the meta-analysis would count the data twice. For different phenotypes, it only shows a warning. This check needs at least one of the rows to use `sumstats`. It follows symlinks, but can't find copies of a file.

Files must use the column names below, in upper or lower case, or set `col_overrides`. Required columns depend on trait type:

| Column | Description |
|--------|-------------|
| `CHR` | Chromosome |
| `POS` | Base-pair position (any build — liftover to GRCh38 is performed automatically if hg19 is detected) |
| `RSID` | rsID (optional). Only used for indels: SNPs get theirs from dbSNP 155, by position |
| `EA` | Effect allele |
| `NEA` | Non-effect allele |
| `EAF` | Effect allele frequency |
| `BETA` | Effect size estimate |
| `SE` | Standard error |
| `P` | P-value (optional — calculated from `BETA` and `SE` if absent) |
| `N` | Total sample size (optional for binary traits with `N_CONTROL`) |
| `N_CASE` | Case count (binary traits only) |
| `N_CONTROL` | Control count (binary traits only; optional if there's an `N`) |

### Harmonization

`MUNGE_SUMSTATS` uses [MungeSumstats](https://bioconductor.org/packages/MungeSumstats) with the GRCh38 genome and dbSNP 155, which are both in its container. The output has the reference allele as `NEA`. If `EA` is the reference allele, the alleles are swapped, along with `BETA`, `Z`, and `EAF`.

These are removed, and `filter_stats` has the count after each step:

1. **Basic check:** rows without usable values, and chromosomes other than 1–22.
2. **Liftover:** for hg19 files, variants that don't map to one place on the same chromosome and strand.
3. **Indels:** only with `--keep_indels false`.
4. **Palindromic SNPs:** A/T and C/G.
5. **Reference check:** SNPs that aren't in dbSNP 155, or where neither allele is the reference allele.
6. **Duplicates:** the row with the lowest P is kept. SNPs with several alternate alleles are all kept, with one row for each.
7. **MAC filter:** set with `--mac`.

**Reverse-strand SNPs aren't corrected.** The reference check removes most of them. If at least 10% of a file's SNPs don't match the genome in either build, the run stops with an error.

**Indels aren't checked.** MungeSumstats can't compare them with the genome or dbSNP, so kept indels aren't normalized, and their alleles aren't swapped. If two cohorts report the same indel differently, the meta-analysis treats it as two variants. To remove indels, use `--keep_indels false`.

### Reference files

Set these in a profile or params file, or on the command line. `-profile voltron` sets them all in `conf/voltron.config`, and turns on MAGMA, PoPS, FLAMES, and VEP. For another system, copy that file, change its paths and executor settings, and add it as a profile in `nextflow.config`.

Every population in the samplesheet needs a `population_vcf` and an `ldsc_reference` value.

| Parameter | Description |
|-----------|-------------|
| `params.chain` | LiftOver chain file (hg19 → hg38) |
| `params.gtf` | Ensembl GTF for gene annotation (Manhattan plot labelling) |
| `params.population_vcf` | Per-population 1000 Genomes VCF (hg38, 30×) for LD in the locus plots |
| `params.ldsc_reference` | Per-population Pan-UKBB LD score reference panels |
| `params.ldcts` | Cell-type LD score file for LDSC-CTS enrichment analysis |
| `params.ldcts_weights` | LD score weights for LDSC-CTS (HapMap3, no MHC) |
| `params.ldbaseline` | Baseline LD score annotations for LDSC-CTS |
| `params.magma_bfile` | MAGMA 1000G LD reference bfile prefix (`.bed/.bim/.fam`) |
| `params.magma_gene_annot` | MAGMA pre-built gene annotation file (GRCh38 Ensembl) |
| `params.magma_gtex_covar` | GTEx v8 tissue-average expression matrix for MAGMA tissue analysis |
| `params.pops_gene_annot` | PoPS gene annotation file |
| `params.pops_feature_prefix` | PoPS munged feature matrix prefix |
| `params.pops_num_feature_chunks` | Number of PoPS feature chunks (default: `116`) |
| `params.pops_control_features` | PoPS control features file |
| `params.flames_annotation_data` | FLAMES annotation data directory |
| `params.flameschain` | LiftOver chain file (hg38 → hg19) for FLAMES |
| `params.eqtl_catalog_path` | Folder of eQTL `.parquet` files for HyPrColoc |
| `params.vep_cache` | VEP cache folder; its version must match the VEP container |
| `params.cadd_snvs` | CADD scores for GRCh38 SNVs, `whole_genome_SNVs.tsv.gz`, from the [CADD website](https://cadd.gs.washington.edu/download). Keep its `.tbi` index, from the same version, in the same folder. FLAMES' own API calls use CADD v1.6, so use v1.6 to get the same scores as those. `-profile voltron` uses v1.7. CADD is free for non-commercial use |

---

## Parameters

Parameters are declared in `main.nf` and described in `nextflow_schema.json`. To list them:

```bash
nextflow run main.nf --help            # main parameters
nextflow run main.nf --helpFull        # also population-specific parameters
nextflow run main.nf --help magma_bfile  # one parameter
```

The pipeline checks parameters before it starts any tasks. It stops if a parameter name is mistyped on the command line or in a params file, a value has the wrong type, or a required value or file is missing. If the machine that launches Nextflow can't see the reference files, turn off the schema checks with `--validate_params false`.

Optional analyses run when their main parameter is set:

| Analysis | Main parameter | Also required |
|----------|----------------|---------------|
| MAGMA and PoPS | `magma_bfile` | The other `magma_*` parameters, `pops_gene_annot`, `pops_feature_prefix`, and `pops_control_features` |
| FLAMES | `flames_annotation_data` | `flameschain`, MAGMA, PoPS, `vep_cache`, and `cadd_snvs` |
| HyPrColoc | `eqtl_catalog_path` | – |
| VEP | `vep_cache` | – |

To turn off an analysis that a profile turns on, set its main parameter to `null` in a JSON params file, such as `{"vep_cache": null}`, and pass the file with `-params-file`. If you turn off MAGMA and PoPS, or VEP, turn off FLAMES too.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--input` | `null` | Path to samplesheet CSV (required) |
| `--raw_dir` | `data/raw` | Folder with the summary statistics for samplesheet rows with no `sumstats` path |
| `--mac` | `50` | Minimum minor allele count filter |
| `--keep_indels` | `true` | Keep indels. Set to `false` to remove them |
| `--chain` | `null` | LiftOver chain file |
| `--gtf` | `null` | Ensembl GTF file |
| `--ldcts` | `null` | Cell-type LD scores for LDSC-CTS |
| `--ldcts_weights` | `null` | LD score weights for LDSC-CTS |
| `--ldbaseline` | `null` | Baseline LD score annotations for LDSC-CTS |
| `--magma_bfile` | `null` | MAGMA LD reference bfile prefix |
| `--magma_gene_annot` | `null` | MAGMA gene annotation file |
| `--magma_gtex_covar` | `null` | GTEx v8 covariate matrix for MAGMA tissue analysis |
| `--pops_gene_annot` | `null` | PoPS gene annotation |
| `--pops_feature_prefix` | `null` | PoPS feature matrix prefix |
| `--pops_num_feature_chunks` | `116` | Number of PoPS feature chunks |
| `--pops_control_features` | `null` | PoPS control features file |
| `--flames_annotation_data` | `null` | FLAMES annotation data directory |
| `--flameschain` | `null` | LiftOver chain file (hg38 → hg19) |
| `--eqtl_catalog_path` | `null` | eQTL folder for HyPrColoc |
| `--vep_cache` | `null` | VEP cache folder |
| `--cadd_snvs` | `null` | CADD scores for GRCh38 SNVs |
| `--validate_params` | `true` | Check parameters at startup |

---

## Outputs

Results are copied to `results/` in the launch directory. To use a different folder, add `-output-dir` (with one dash, because it's a Nextflow option):

```bash
nextflow run main.nf -profile voltron --input samplesheet.csv -output-dir /path/to/results
```

The `output` block at the end of `main.nf` sets where each result goes. Folders for optional analyses, and for steps that need significant hits, are only created when there are results. In the tree below, `{id}` is `{phenotype}-{population}`.

```
results/
├── sumstats-processed/{phenotype}/   {phenotype}-{cohort}-{population}.sumstats.processed.txt.gz
├── meta-analysis/{phenotype}/        {id}.txt.gz
├── filter_stats/                     {phenotype}.filter_stats.txt
├── ldsc/{phenotype}/                 {phenotype}.ldsc_h2.txt
├── heritability/{phenotype}/         {id}.ldsc_h2.txt
├── enrichment/{phenotype}/           {id}.enrichment.txt
├── lead-variants/{phenotype}/        {id}.lead.variants.txt
│                                     {phenotype}.locus_summary.txt
│                                     {phenotype}.locus_annotated.txt
├── finemapping/{phenotype}/          {id}.credset.txt
├── plots/
│   ├── manhattan/{phenotype}/        *.manhattan.{png,pdf}
│   ├── qc/{phenotype}/               QQ, QC, and credible set size plots (.png, .pdf)
│   └── locus/{phenotype}/            {chr}-{start}-{end}-{gene}.locus.{png,pdf}
├── magma/{phenotype}/                {id}.magma-input.txt, {id}.genes.{raw,out}, {id}-gtex.gsa.out
├── pops/{phenotype}/                 {id}-pops.preds
├── flames/{phenotype}/               {id}.genomic-locus.txt, {id}.index.txt
│   └── {population}/                 flames-annotate/, flames-scores/
├── vep/{phenotype}/                  {id}.vep_annotation.tab, {id}.vep_annotated_credset.txt
├── colocalization/{phenotype}/       {phenotype}.hyprcoloc.tsv, {phenotype}.hyprcoloc.failures.tsv
├── reports/{phenotype}/              {phenotype}.qc.html, {phenotype}.results.html
└── pipeline_info/                    trace, report, and timeline (only with -profile reports)
```

### Key output formats

**Manhattan plots** — ggplot-style (`theme_classic`), 8×5 inches, 300 dpi, PNG and PDF. Odd chromosomes: `#045ea7`; even chromosomes: `#82afd3`; chromosomes with ≥1 genome-wide significant variant: `#990000`. The most significant GWS variant per chromosome is annotated with the nearest Ensembl gene name. No annotations are added when no variants reach the genome-wide significance threshold (5×10⁻⁸). `-log₁₀(p)` is computed natively from BETA/SE using the log-scale survival function to handle p-value underflow.

**QQ plots** — ggplot-style, observed vs expected `-log₁₀(p)`. Points below `-log₁₀(p) = 1` are downsampled to 5% for plotting efficiency while preserving correct expected quantiles.

**Meta-analysis output** (`results/meta-analysis/`) columns: `SNPID`, `CHR`, `POS`, `rsID`, `EA`, `NEA`, `BETA`, `SE`, `P`, `Z`, `MLOG10P`, `EAF`, `N_CONTRIBUTIONS`, `N` (+ `N_CASE`, `N_CONTROL` for binary traits), `Q`, `Q_DF`, `Q_PVAL`, `I2`, `MAF`. The `MLOG10P` column is computed natively from the Z-score using `pnorm(|Z|, lower.tail=FALSE, log.p=TRUE)` to avoid floating-point underflow for highly significant loci.

**`lead.variants.txt`** — genome-wide significant loci annotated with nearest gene (gwaslab format)

**`credset.txt`** columns: `SNPID` (CHR:POS:NEA:EA), `rsID`, `LOCUS`, `CHR`, `POS`, `EA`, `NEA`, `BETA`, `SE`, `NEAREST_GENE`, `BF`, `BF_PIP`

**`{phenotype}-{population}-pops.preds`** — per-gene PoPS scores

**`FLAMES_annotated_{locus}.txt`** — per-locus SNP-to-gene annotation table incorporating MAGMA-Z, PoPS scores, and functional evidence

**`flames-annotate/annotate.log`** and **`annotated.{id}.index.txt`** — how many variants FLAMES couldn't annotate. FLAMES gets VEP and CADD results from the `VEP` step, and makes no API calls. If a variant isn't in those results, its locus is still scored, but the variant doesn't count towards VEP or CADD. The log lists these variants for each locus, with their total PIP, and the index file has the counts: `n_variants`, `n_not_annotated`, and `n_without_CADD`. Indels never have a CADD score, because `cadd_snvs` only covers SNVs. FLAMES only stops if no variant matches at all, which means the files don't belong together.

**`flames-scores/`** — final FLAMES XGBoost gene prioritisation scores per locus

> **Note:** Heritability results are only produced for per-population meta-analysis results. The across-population (`all`) meta uses EUR LD panels by default; update `params.ldsc_reference.all` in your profile as appropriate for your study.

> **Note — optional analyses:** MAGMA, PoPS, FLAMES, HyPrColoc, and VEP only run when their main parameters are set (see [Parameters](#parameters)). The `voltron` profile turns on all of them except HyPrColoc.

> **Note — GWS gating:** FLAMES additionally requires genome-wide significant loci; phenotype-population combinations without GWS hits are automatically skipped by the upstream ABF fine-mapping filter.

---

## Execution profiles

| Profile | What it does |
|---------|--------------|
| `standard` | Default. Runs on this computer **without containers**. Add `docker`, `apptainer`, or `apple` for real runs |
| `docker` | Uses Docker |
| `apptainer` | Uses Apptainer. Set `NXF_APPTAINER_CACHEDIR` to choose where images are saved |
| `apple` | Uses [Apple container](https://github.com/apple/container) on Apple silicon. Untested |
| `voltron` | Runs on Voltron (LSF, `voltron_normal` queue) with Apptainer, and saves run reports. Settings and reference files are in `conf/voltron.config` |
| `slurm` | Example for a SLURM cluster, in `conf/slurm.config`. Add your partition and account with `-c` |
| `reports` | Saves [run reports](#run-reports). Already on for `voltron` |
| `test` | Stub runs only (`-stub`). Uses placeholder files, and publishes no results or reports |

Except for `voltron` and `test`, profiles don't set reference files, so set them yourself.

Use one of these combinations. Except where noted, the order doesn't matter:

| Use | For |
|-----|-----|
| `voltron`, `voltron,apptainer`, or `voltron,reports` | Voltron. All have the same settings |
| `docker`, `apptainer`, or `apple` | A single computer |
| `slurm,apptainer` | A SLURM cluster |
| `test` | Checking the workflow, with `-stub` |
| `test,docker` | Running the stubs in containers, with `-stub`. This downloads the images |
| Any other row above except `test` and `test,docker`, plus `reports` | Also saving run reports |
| `test,reports` | Testing the reports, with `-stub`. Put `test` first, because `test` turns reports off |

Nextflow applies profiles in the order you list them. Don't combine `voltron` with `slurm`, `test`, or another container profile. If you combine `slurm` and `voltron`, the run uses the wrong scheduler or memory settings. Only one container profile can be on at a time.

**Images:** On a cluster, the image folder must be on a shared filesystem. If `NXF_APPTAINER_CACHEDIR` isn't set, the `apptainer` profile saves images in the work folder, so deleting `work/` deletes them too. `voltron` always uses `containers/` in the pipeline folder and ignores `NXF_APPTAINER_CACHEDIR`. With Apptainer, the image path is part of Nextflow's cache key, so moving the image folder makes every container task run again, even with `-resume`.

**Memory:** Each process has a label, such as `mem_48`, for its memory in GB. Every retry asks for more. A task is retried up to 4 times if its exit code is 137–140, which usually means it was killed, such as for using too much memory.

- **`voltron`** uses the labels in `conf/voltron.config` to reserve memory with `rusage`, with **no hard limit (`-M`)**. LSF kills jobs that go over a hard limit, even briefly. Don't set `memory` for Voltron, because Nextflow turns it into `-M`. CI checks this with `tests/lsf/check_lsf.sh`.
- **Other profiles** use `memory`, from `conf/resources.config`. Schedulers and containers can treat this as a hard limit. If a task asks for more memory or CPUs than your computer has, it won't start, so set limits in your own config and add it with `-c`. Tasks that need more than your limit can still fail:

```groovy
process.resourceLimits = [cpus: 8, memory: 32.GB]
```

### Run reports

Run reports are a trace file, an execution report, and a timeline. `voltron` always saves them. For other profiles, add `reports`:

```bash
nextflow run main.nf --input assets/samplesheet.csv -profile docker,reports
```

They're saved in `pipeline_info/` in the output folder (`results/`, or the folder you set with `-output-dir`). Filenames include a timestamp, so later runs, including `-resume`, don't replace them. With `-resume`, cached tasks are listed with the values from the run that created them.

To measure memory, Nextflow needs `ps` in every image, and tasks fail in images without it. All of our pinned images have it, and CI checks them. If you use your own image, make sure it has `ps`.

**Limits of the memory numbers:**

- On Voltron, tasks reserve memory with `clusterOptions`, which Nextflow can't read, so the trace's `memory` column is empty.
- `peak_rss` can miss short spikes. Nextflow checks each running process's peak memory about every second at first, then every 5 seconds, and every 30 seconds after about 10 minutes. A spike is caught if its process is still running at the next check. It's missed if the process, such as a short-lived worker, ends first.
- `peak_rss` can also be too high. It adds up the peak of each process, so memory shared by a process and its workers is counted more than once.
- Tasks killed for using too much memory usually have no `peak_rss`.
- To compare with LSF's numbers, run `bacct -l <native_id>` with the job ID from the trace. LSF also samples memory, so it can miss short spikes too.

**To summarize memory and time for each process**, run this from the same version of the pipeline as the run. It only needs Python 3:

```bash
python3 scripts/summarize_resources.py results/pipeline_info
```

It compares the memory each process requested with the median, 95th percentile, and maximum it used, and suggests a new request: the 95th percentile plus 25%. It also lists times, data read, and how many attempts were killed. Tasks that are in several traces because of `-resume` are counted once. Add `--tsv <file>` to save the table. Treat the suggestions as a starting point, because of the limits above.

---

## Containers

`conf/containers.config` sets the container for every process. Our images are pinned to exact versions, so rebuilding an image doesn't change your results. Processes that aren't listed there use gwaslab, including the `COLLECT_*` steps.

GitHub Actions builds and publishes all of our images as `:latest` when a change to `containers/` is merged to `main`, or when a versioned tag (`{tool}-v*`) is pushed. CI builds and tests changed images before then, without publishing them. **The pipeline doesn't use newly published images until you pin them:**

1. Wait for the build on `main` to finish.
2. Run `containers/pin.sh`. It updates `conf/containers.config` to the published versions.
3. Open a PR, so CI tests those exact versions.

A container's tasks run again when its pinned version changes, along with the tasks that use their results. With Apptainer, each version is saved as a separate file, so you don't need to delete old images.

| Container | Image (pinned in `conf/containers.config`) | Description |
|-----------|-------|-------------|
| gwaslab | `ghcr.io/ampregnall/nf-meta-gwas/gwaslab` | GWASLab, bcftools, tabix, plotnine — LDSC, lead variants, plotting |
| mungesumstats | `ghcr.io/ampregnall/nf-meta-gwas/mungesumstats` | MungeSumstats with GRCh38 and dbSNP 155 — harmonization. About 8 GB |
| meta-analysis | `ghcr.io/ampregnall/nf-meta-gwas/meta-analysis` | R with tidyverse, arrow, box, HyPrColoc — meta-analysis, fine-mapping, colocalization, FLAMES input prep |
| magma | `ghcr.io/ampregnall/nf-meta-gwas/magma` | MAGMA v1.10 static binary + pandas |
| pops | `ghcr.io/ampregnall/nf-meta-gwas/pops` | PoPS pinned to FinucaneLab/pops@76eb86c |
| flames | `ghcr.io/ampregnall/nf-meta-gwas/flames` | FLAMES pinned to ampregnall/FLAMES@b00cde1 |
| reports | `ghcr.io/ampregnall/nf-meta-gwas/reports` | Quarto — HTML reports |
| VEP | `ensemblorg/ensembl-vep:release_113.4` | Not built here. Must match the release in `params.vep_cache` |

---

## References

If you use nf-meta-gwas, please also cite the following tools:

- **GWASLab** — He, Y. et al. (2023). GWASLab: a Python package for processing and visualizing GWAS summary statistics. *Preprint*. https://doi.org/10.1101/2023.01.15.524141
- **LDSC** — Bulik-Sullivan, B. et al. (2015). LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nature Genetics*, 47, 291–295. https://doi.org/10.1038/ng.3211
- **MAGMA** — de Leeuw, C.A. et al. (2015). MAGMA: Generalized gene-set analysis of GWAS data. *PLOS Computational Biology*, 11, e1004219. https://doi.org/10.1371/journal.pcbi.1004219
- **PoPS** — Weeks, E.M. et al. (2023). Leveraging polygenic enrichments of gene features to predict genes underlying complex traits and diseases. *Nature Genetics*, 55, 1267–1276. https://doi.org/10.1038/s41588-023-01443-6
- **FLAMES** — Ulirsch, J.C. et al. (2021). Interrogation of human hematopoiesis at single-cell and single-variant resolution. *Nature Genetics*, 51, 683–693. https://doi.org/10.1038/s41588-019-0362-6
- **HyPrColoc** — Foley, C.N. et al. (2021). A fast and efficient colocalization algorithm for identifying shared genetic risk factors across multiple traits. *Nature Communications*, 12, 764. https://doi.org/10.1038/s41467-020-20885-8

---

## To-do

- [x] Munge and harmonize summary statistics
- [x] LDSC intercept correction
- [x] Fixed-effects IVW meta-analysis (within- and across-population)
- [x] Lead variant extraction
- [x] Manhattan and QQ plots for all input and meta-analysis GWAS
- [x] SNP heritability estimation on meta-analysis summary statistics
- [x] ABF credible set fine-mapping
- [x] Tissue and cell type enrichment analysis with LDSC-CTS
- [x] MAGMA gene-level and tissue expression analysis
- [x] PoPS polygenic priority scores
- [x] FLAMES integrative gene prioritisation
- [ ] eQTL and pQTL colocalization with HyPrColoc
- [ ] Nextflow pipeline tests
- [ ] Summary reports of all results
