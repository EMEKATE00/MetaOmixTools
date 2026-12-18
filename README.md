# MetaOmixTools

**A web suite for meta-analysis of ranked gene lists and functional enrichment results, built with R/Shiny.**

[![Live app](https://img.shields.io/badge/live%20app-bioinfo.cipf.es%2Fmetaomixtools-2c3e50)](https://bioinfo.cipf.es/metaomixtools)
[![DOI](https://img.shields.io/badge/DOI-10.34133%2Fcsbj.0157-blue)](https://doi.org/10.34133/csbj.0157)
![R](https://img.shields.io/badge/R-4.6-276DC3?logo=r)
![Bioconductor](https://img.shields.io/badge/Bioconductor-3.23-1a81c2)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

![MetaOmixTools home page](www/images/metaomixtools_overview.png)

When several studies measure the same biological question, each one produces its own list of genes. MetaOmixTools combines those lists into a single consensus result, either at the **gene level** (MetaRank) or at the **pathway/term level** (MetaEnrich), through a point-and-click interface that requires no programming.

- **Live instance:** <https://bioinfo.cipf.es/metaomixtools> (hosted by the Bioinformatics and Biostatistics Unit, CIPF)
- **Paper:** Computational and Structural Biotechnology Journal, 2026 — [doi:10.34133/csbj.0157](https://doi.org/10.34133/csbj.0157)

## Modules

### MetaRank — consensus ranking of gene lists

Meta-analysis of pre-ranked gene lists coming from different studies or technologies.

- **Weighted input** (gene + statistic, e.g. logFC) → Rank Product ([`RankProd`](https://bioconductor.org/packages/RankProd/))
- **Unweighted input** (ordered gene vectors) → Robust Rank Aggregation ([`RobustRankAggreg`](https://cran.r-project.org/package=RobustRankAggreg))
- Optional over-representation analysis of the top consensus genes
- Outputs: consensus table, heatmap, UpSet plot, excluded-genes report

### MetaEnrich — meta-analysis of functional enrichment

Meta-analysis at the level of functional terms.

- Over-representation analysis (ORA) on each input gene list ([`clusterProfiler`](https://bioconductor.org/packages/clusterProfiler/))
- Annotation sources: GO (BP/CC/MF), KEGG, Reactome, or a user-supplied annotation file
- P-values combined across studies with Fisher, Stouffer, Tippett or Wilkinson methods (via [`metap`](https://cran.r-project.org/package=metap)) to find consistently enriched terms
- Outputs: results table, dot/bar plots, excluded-terms report

### Shared features

- **Organisms:** *Homo sapiens*, *Mus musculus*, *Rattus norvegicus*
- **Gene IDs:** SYMBOL, ENTREZID, ENSEMBL
- **Input:** file upload (`.txt`, `.tsv`, `.csv`) or pasted text, with input validation and explanatory error messages
- **Reproducibility:** export/import of all analysis parameters as JSON (including SHA-256 hashes of the input files), self-contained HTML reports, and a package/database version report (`get_versions.R` → `versions_output.txt`)
- **Example data** for every analysis mode, plus an in-app user guide, FAQ and benchmarking page

### Standalone apps

If you only need one of the tools, each one is also available as a standalone app. Both run the same module code as this suite (`modules/<tool>/` and `modules/shared/`), with a small standalone `app.R`:

- [**MetaRank**](https://github.com/EMEKATE00/MetaRank)
- [**MetaEnrich**](https://github.com/EMEKATE00/MetaEnrichGO) (repository name: MetaEnrichGO)

## Repository structure

```text
app.R                         # Entry point: UI layout, navigation, module wiring
install_dependencies.R         # Installs the missing R packages
modules/
├── shared/                   # Helpers used by both modules
│   ├── download_helpers.R    #   download menus for plots/tables
│   ├── params_helpers.R      #   JSON parameter export/import, input hashes
│   └── report_helpers.R      #   self-contained HTML reports
├── metarank/
│   ├── mod_metarank.R        # Shiny module (UI + server)
│   ├── R/                    # RankProd/RRA wrappers, ORA
│   ├── database_annotations/ # Annotation tables used by this module
│   └── example_data/
└── metaenrichgo/
    ├── mod_metaenrichgo.R    # Shiny module (UI + server)
    ├── R/                    # ORA and p-value meta-analysis
    ├── database_annotations/
    └── example_data/
database_annotations/         # Annotation tables (GO/KEGG/Reactome) + get_annotations.R
*.qmd                         # Quarto sources of the in-app help pages
www/                          # Static assets and rendered help pages
benchmarking.qmd              # Method benchmarking / concordance page
get_versions.R                # Writes software & database versions
tests/                        # Manual test helpers (e.g. upload size limit)
```

Some files are intentionally not in the repository: R session files (`.Rhistory`, `.RData`), server logs, the Shiny `app_cache/` and deployment configuration (`rsconnect/`). The 27 MB upload-limit test file is not stored either; it can be regenerated with `Rscript tests/make_upload_limit_test_file.R`.

## Running locally

Works on Windows, macOS and Linux, from any folder you download it to.

**1. Requirements**

- [R](https://cran.r-project.org/) ≥ 4.6 (the published instance uses R 4.6 / Bioconductor 3.23)
- Optional: [RStudio](https://posit.co/download/rstudio-desktop/)
- Linux only: ImageMagick for the `magick` package, e.g. `sudo apt install libmagick++-dev`

**2. Download the repository**

```bash
git clone https://github.com/EMEKATE00/MetaOmixTools.git
```

or click **Code → Download ZIP** on GitHub and unzip it anywhere.

**3. Install the R packages** (only missing ones are installed; the first time can take a while because of the Bioconductor annotation packages)

```bash
cd MetaOmixTools
Rscript install_dependencies.R
```

**4. Start the app**

```bash
Rscript -e "shiny::runApp('.', launch.browser = TRUE)"
```

Or, in RStudio, open `app.R` and click **Run App**. From any other R session you can also run `shiny::runApp("path/to/MetaOmixTools")`: Shiny switches to the app folder, so all relative paths (annotation tables, example data, help pages) resolve correctly.

The annotation tables are included in the repository. To rebuild them from the current Bioconductor annotation packages, run `Rscript install_dependencies.R --all` and then `database_annotations/get_annotations.R`. The help pages in `www/` are pre-rendered; editing them requires [Quarto](https://quarto.org/) to re-render the `.qmd` sources.

## Tech stack

R · Shiny · bslib · Bioconductor (clusterProfiler, RankProd, ReactomePA, org.*.eg.db) · RobustRankAggreg · metap · ggplot2 · plotly · UpSetR · DT · Quarto

## Citation

If you use MetaOmixTools, please cite:

> Grillo-Risco R, Kupchyk Tiurin M, Perpiñá-Clérigues C, Cordero Felipe FJ, Lozano Juárez S, Iglesia-Vayá M, García-García F. **MetaOmixTools: A User-Friendly Web Suite for Meta-analysis of Ranked Features and Functional Enrichment.** *Computational and Structural Biotechnology Journal*. 2026;35:0157. doi:[10.34133/csbj.0157](https://doi.org/10.34133/csbj.0157)

## Authors

Developed at the **Bioinformatics and Biostatistics Unit, Prince Felipe Research Center (CIPF)**, Valencia, Spain.

Rubén Grillo-Risco, Maksym Kupchyk Tiurin, Carla Perpiñá-Clérigues, Francisco J. Cordero Felipe, Samuel Lozano Juárez, María Iglesia-Vayá, Francisco García-García.

Repository maintained by [Maksym Kupchyk Tiurin](https://github.com/EMEKATE00).

## License

Released under the [MIT License](LICENSE).
