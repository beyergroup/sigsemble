# sigsemble 0.1.4

* `test_signature()`: the tables of a left-out family now share the random genes of each draw (drawn
  from the genes measured in all its tables), so the family null in `held_out_family` is no longer
  narrowed by related tables. Before, each table drew its own random genes and the family averaged
  independent draws, which made family p-values too small for families of correlated tables (a copy
  of a table lowered its family's p-value). Results without `families` are unchanged; with
  `families`, one-table families keep the same null, but their random draws come later in the random
  stream, so their values can differ slightly from 0.1.3.
* The podocyte vignette is re-knitted. GSE146912, its only family with several tables, is unchanged
  (p = 0.001); with the shifted draws, GSE174102_sc moves from p = 0.053 to 0.046 (1,000 random sets),
  so the verdict reads 38 instead of 37 of 43 left-out families.

# sigsemble 0.1.3

* Example data, version 3.0 (Zenodo [doi:10.5281/zenodo.24712393](https://doi.org/10.5281/zenodo.24712393)): the DE tables keep the rows without a p-value (DESeq2's
  independent filtering; 784 rows in 14 tables), which versions 1 and 2 left out. These genes count in
  the direction filter, so `derive_signature()` on the example now reproduces the 747 genes of
  `get_signature("PDS", version = "v3")` (745 before; `St6galnac6` and `Tgfb1` were missing). The
  podocyte vignette is re-knitted with them.

# sigsemble 0.1.2

Includes fixes from a pre-release audit (2026-11-30). Without `families`, scores and test results on
ordinary inputs are unchanged; the published PDS and HDS rankings and scores are reproduced as before.

* `test_signature()` with `families` works at the level of families. Pairs of tables within a family
  are left out of the agreement statistic, and every pair of families weighs the same, so copying a
  table into its own family no longer raises the statistic. Part 2 leaves a family out as a whole
  and gives one result per family (`held_out_family`: mean AUROC of its tables against the mean of
  the same random draws); the random pool uses family-weighted coverage and directions. The verdict
  counts families.
* `test_signature()`: a left-out study without a result (no signature without it, top genes in one
  direction only, too few genes for the random sets) says why in `held_out$status` and is no longer
  counted as a failed replication; invalid `derive_signature()` arguments stop at once instead of
  failing every fold silently; the number of studies needed follows `alpha` (6 for 0.05, 8 for
  0.01); undefined pairwise correlations are counted and warned about; the "genes passing the
  filters" count uses the column `derive_signature()` ranks by.
* Scoring keeps the order a signature was derived with. A signature derived with
  `rank_summary = "median"` used to be re-sorted by mean rank in `score_signature()`,
  `sweep_signature()` and `check_depth_bias()`; `rank_summary` now defaults to `NULL` (the
  signature's own order; bundled tables by mean rank, as before).
* `sweep_signature()` and `check_depth_bias()` match named `labels` and `sample_id` to the column
  names of `x` (they used to be taken by position, names ignored), and stop when the names do not
  match. Columns without a `sample_id` are dropped with a message.
* `score_signature()` scores a single sample (it failed with a dimnames error), and stops with
  advice when the AUCell cutoff would be below 2 genes (it returned `NaN` scores).
* `sweep_signature()` computes its metrics on finite scores only, returns `NA` (not 0) when a group
  is empty, and reports the AUROC when the Welch t-statistic is undefined (it failed when both
  groups were constant).
* `read_de()` converts factor columns by their labels (they became integer codes), and stops on text
  that is not a number, p-values outside [0, 1], infinite fold changes and negative standard errors
  (p-values given as an upper bound, such as "<1e-300" or "< 2.2e-16", are read as that bound);
  a misspelled `gene_col` is named in the error; rows without a gene ID are dropped with a warning.
* Signatures: a gene listed as both up and down is an error; duplicated genes warn and the first
  entry is used.
* `derive_signature(method = "meta", se_from_pvalue = TRUE)`: the standard error is computed from
  the upper tail directly, so p-values below 1e-16 no longer give infinite z and drop the gene;
  p = 0 is set to 1e-300.
* `check_depth_bias()`: matched random sets work when all genes have the same mean (one bin), give a
  warning and no baseline with too few other genes, and report the share of genes drawn outside
  their expression bin.
* The `derive_signature()` help example passed eight family labels for four tables; package checks
  (examples, tests, vignettes) now run on GitHub Actions on R 4.4 and the current R.
* Manuals: the worked example passes the family map (the three GSE146912 tables share controls) to
  `test_signature()`, states that it reproduces the top 42 of the bundled PDS v3 (the full lists
  differ by two genes), labels the three mouse-level tests as exploratory, records the package
  commit, and words the depth check as a sensitivity analysis. The main manual no longer shows a
  p-value for simulated mock samples, and describes biological replication in the DE inputs, the
  genes used for the weights, explicit `data_type` for sparse bulk data, memory use, matching
  metadata by ID, and what to report.
* The worked example (`vignette("podocyte_example")`) now scores podocyte nuclei of GSE184652 (Wu et
  al., Cell Metab 2022; db/db mice with and without renin-AAV against db/m controls) instead of
  GSE146912. GSE184652 contributed none of the 45 DE tables, so the full signature is tested on
  independent data, and the example no longer needs to derive the signature without the scored
  dataset. Example data: Zenodo [doi:10.5281/zenodo.24590352](https://doi.org/10.5281/zenodo.24590352)
  (version 2 of the record; the DE tables are unchanged).
* `derive_signature(method = "rank")` now uses `families`, which it used to accept and silently
  ignore. Studies of one family share one vote: each study weighs `1 / family size`, the detection
  and direction filters count families (as with `method = "meta"`), and the mean or median rank and
  the direction are weighted. The output gains an `n_families` column. Without `families`, or with
  every study in its own family, results are identical to before (the published PDS and HDS
  rankings are unchanged). Use it when several contrasts come from one dataset or experiment, so
  that a dataset with many contrasts does not outvote the others.
* `test_signature()`: the "genes passing the filters" count uses the same family weights, so it
  matches the size of the signature `derive_signature()` returns with the same `families`.

# sigsemble 0.1.1

The version for the STAR Protocols submission; fixes until
publication come as further v0.1.x releases.

* `plot()` methods for `test_signature()`, `derive_signature()` (with `de_list`: a clustered heatmap, with colour bar, of the top
  genes across studies), `sweep_signature()` and `check_depth_bias()` results, and `plot_scores()`
  (per-sample violins of cell scores). Base graphics in the style of the STAR Protocols reports:
  control black, experimental orange. `test_signature()` now keeps its sign-flip null (`$null`), and
  `sweep_signature()` returns class `sigsemble_sweep`. Both vignettes show the figures.

* New vignette "Using sigsemble" (`vignette("sigsemble")`): the user manual, from preparing DE tables
  to interpreting scores, on simulated data. A second vignette, "Worked example: podocyte damage"
  (`vignette("podocyte_example")`), repeats the steps on the PDS DE tables and GSE146912 podocytes
  from the Zenodo example data. It is precomputed (source `vignettes/podocyte_example.Rmd.orig`,
  `tools/precompute_vignettes.R`), so its results and figures show without the data.

* `get_signature("PDS", version = "v3")` returns the updated podocyte damage signature (mouse, 747
  genes), re-derived from 45 podocyte DE tables. The default is still the published PDS.

* `test_signature()` tests whether the studies share a consistent signature, from the DE tables
  alone: agreement between studies against a null of sign flips per study (or family), and
  leave-one-study-out concordance of the signature's top genes in the left-out study's DE table
  against random gene sets. Its smallest possible p-value is `1 / 2^(k - 1)`, so at least 6
  studies (or families) are needed for p < 0.05.
* `get_gene_universe("PDS" | "HDS")` returns the genes expressed in mouse podocytes (9,991) or
  hepatocytes (9,453) within which the published signatures were derived, now bundled with them.
* `simulate_signature_data(shared = FALSE)` gives each study its own planted genes: DE studies
  that share no signature.

# sigsemble 0.1.0

First release.

## Signatures from differential-expression tables

* `read_de()` reads DESeq2/PyDESeq2, edgeR, limma and Seurat `FindMarkers` tables, or generic tables
  with named columns, from data.frames or `.csv`/`.tsv`/`.txt` files, and detects the format from the
  column names.
* `derive_signature()` builds a consensus signature from several DE tables, either by rank aggregation
  (`method = "rank"`, a port of `damage_signature.func()` of the original publication) or by
  random-effects meta-analysis (`method = "meta"`, adapted from Pavel Grobushkin's NeuronalDamageScore
  code: REML/DL/PM, Knapp-Hartung, families of studies that share controls).
* `study_influence()` reruns the derivation without each study in turn and reports how the top list
  changes.
* `get_signature()` returns the published podocyte (PDS, mouse) and hepatocyte (HDS, mouse; human top
  42) damage signatures.

## Scores

* `score_signature()` scores cells, spots or bulk samples with AUCell (a port of `DS_calc.func()`):
  the weighted AUC of the up-genes minus that of the down-genes. Inputs: base matrices, sparse
  `dgCMatrix` and genes x samples `.tsv`/`.csv` files. `data_type` sets the published defaults (1 %
  gene filter and cutoff fraction 0.05 for single-cell data, no filter and 0.2 for bulk).
* `expressed_genes()` lists the genes detected in enough cells, overall or in any group.

## Diagnostics

* `sweep_signature()` scores every signature size in one AUCell ranking and reports the separation of
  two groups (AUROC, Welch's t, Cohen's d), per cell and per sample, or the Spearman correlation with
  a covariate.
* `check_depth_bias()` measures how the score depends on sequencing depth: binomial downsampling of the
  same cells, the correlation with depth, and expression-matched random gene sets as a technical
  baseline.

## Test data and validation

* `simulate_signature_data()` generates synthetic DE tables and counts with a planted signature; the
  examples and tests use only synthetic data.
* Signatures and scores are identical to the original `SharedFunctions.R` code on the same inputs
  (`tests/testthat/test-reference.R`).
* The AUCell settings were validated on 17 single-cell comparisons, four bulk studies and human
  Xenium biopsies (report with the STAR Protocols paper): the published defaults hold.

## Known limitations

* In sparse single-cell data the AUCell score depends on sequencing depth: shallower cells score
  higher. `check_depth_bias()` measures this; a correction (equal-depth downsampling) is planned for
  v0.2.
* AUCell is the only scoring method; UCell, singscore and RBO, SummarizedExperiment and Seurat inputs,
  and ortholog mapping come in v0.2.
