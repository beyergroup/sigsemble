# sigsemble

R package to

1. **derive** consensus transcriptomic signatures from differential-expression results of several studies or disease models, and
2. **score** cells, spots or bulk samples with such signatures (rank-based, AUCell).

It generalises the method behind the podocyte and hepatocyte damage scores (PDS and HDS) in
Padvitski et al., *Cell Genomics* 2026, [doi:10.1016/j.xgen.2026.101337](https://doi.org/10.1016/j.xgen.2026.101337).

Website, with the manual and all help pages: **https://beyergroup.github.io/sigsemble/**

Status: **v0.1.4** (changes: [NEWS.md](https://github.com/beyergroup/sigsemble/blob/main/NEWS.md); code sources:
[docs/SOURCES.md](https://github.com/beyergroup/sigsemble/blob/main/docs/SOURCES.md); the validation of the AUCell settings
is part of the STAR Protocols paper in preparation).

## Installation

```r
install.packages("BiocManager")
BiocManager::install("AUCell")
# install.packages("remotes")
remotes::install_github("beyergroup/sigsemble", build_vignettes = TRUE, dependencies = TRUE)
# a fixed release, as in the STAR Protocols paper: "beyergroup/sigsemble@v0.1.4"
```

## Citation

Please cite the package (the Zenodo DOI of the release you used) and Padvitski et al., *Cell Genomics*
2026; `citation("sigsemble")` gives both. Citation metadata: [CITATION.cff](https://github.com/beyergroup/sigsemble/blob/main/CITATION.cff).
Releases are archived on Zenodo: [doi:10.5281/zenodo.25062132](https://doi.org/10.5281/zenodo.25062132)
(all versions; each release has its own DOI there).

## Manual

The manual has two parts:

1. **[Using sigsemble](https://beyergroup.github.io/sigsemble/articles/sigsemble.html)**, `vignette("sigsemble")`: a complete analysis on simulated
   data, in two parts. Part A builds a signature: preparing DE tables, testing whether the studies share
   a signature, deriving it. Part B scores: choosing a signature (your own or a bundled one), scoring,
   choosing the signature size, checking for a depth bias, and interpreting and reporting the scores.
   It runs in seconds.
2. **[Worked example: podocyte damage](https://beyergroup.github.io/sigsemble/articles/podocyte_example.html)**, `vignette("podocyte_example")`:
   the same steps on real data. It uses the DE tables behind the podocyte damage signature and podocytes
   nuclei of GEO GSE184652 (diabetic kidney disease, independent of the signature), from the example data on Zenodo,
   [doi:10.5281/zenodo.24712393](https://doi.org/10.5281/zenodo.24712393) (about 12 MB). Its results
   and figures are precomputed, so it shows them without the data; you need the data only to run the
   code yourself.

Both are on the [website](https://beyergroup.github.io/sigsemble/), with all help pages and the
changes of every version. It is rebuilt from `main` on every push (`.github/workflows/pkgdown.yaml`);
`Rscript tools/build_site.R` builds it locally into `site/`.

## The package at a glance

| Step | Functions |
|---|---|
| Read DE tables (DESeq2/PyDESeq2, edgeR, limma, Seurat, generic) | `read_de()`, `expressed_genes()` |
| Do the studies share a signature? | `test_signature()` |
| Derive the signature (rank aggregation as published, or meta-analysis) | `derive_signature()`, `study_influence()` |
| Bundled signatures: published PDS and HDS, updated PDS v3 | `get_signature()`, `get_gene_universe()` |
| Score cells, spots or samples (AUCell) | `score_signature()` |
| Check the scores: signature size, depth bias | `sweep_signature()`, `check_depth_bias()` |
| Figures | `plot()` of the results above, `plot_scores()` |

Details are in the help pages (`?derive_signature`) and the manual.

## Example

```r
library(sigsemble)
sim <- simulate_signature_data(n_studies = 8)

# DE tables -> is there a shared signature? -> signature
plot(test_signature(sim$de_list, n_top = 40, n_random = 200, seed = 1))
sig <- derive_signature(sim$de_list)

# expression + signature -> scores
scores <- score_signature(sim$counts, sig, n_top = 40, data_type = "single_cell", seed = 1)
plot_scores(scores, sim$labels)

# how separation changes with the signature size
plot(sweep_signature(sim$counts, sig, sim$labels, sizes = c(5, 10, 20, 40, 80),
                     data_type = "single_cell", seed = 1))
```

Known limitation: in sparse single-cell data the AUCell score depends on sequencing depth
(lower-depth cells get higher scores). Check it with `check_depth_bias()`; the manual explains how to
read it. A fix is planned for a later version.

## Authors and contributions

- **Tsimafei Padvitski** (maintainer): conception, the PDS/HDS method and original code, package design,
  review of all code, validation on real data.
- **Claude** (Anthropic, Claude Opus 5.5): implementation of the package, tests and documentation, under
  the maintainer's direction and review. Commits written by Claude carry a `Co-Authored-By` line.
- **Paula Unger Avila**: co-developed the damage signature and score functions (`SharedFunctions.R`) and
  the hepatocyte damage score.
- **Pavel Grobushkin**: the random-effects consensus method (`derive_signature(method = "meta")`),
  adapted from [NeuronalDamageScore](https://github.com/PavelGrobushkin/NeuronalDamageScore) (MIT).

License: MIT (see `LICENSE`).
