# Code and data sources

Audit of 2026-10-30. Every repository below was read at the commit listed. None of them has a license file.

## Publication

Padvitski T, Unger Avila P, …, Kann M, Beyer A. *Cell-type-specific damage scores reveal kidney and liver
disease trajectories in single-cell and spatial transcriptomics.* Cell Genomics 6(10):101337 (2026).
doi:10.1016/j.xgen.2026.101337 · PMID 42624116 · PMC13689510.

## Repositories

| Repository | Content | Commit |
|---|---|---|
| nevelsk90/SingleCell_DamageScore | PDS analysis and figure scripts; `podocyteDamageSignature.tsv` (381 ranked markers), `SCSN_allPodoGenes.rda` | 201cdbc (2025-07-25) |
| beyergroup/PodocyteDamageScore | GitHub fork of the above, identical; Zenodo 10.5281/zenodo.19916603 (tag v0.1) | 201cdbc |
| PauUng/HepatocyteDamageScore | HDS scripts; `misc/SharedFunctions.R`; `gene_sets_and_tables/HDAG.csv` (2614 ranked genes), `HDAGTop42mappedToHumanGenesManuallyModified`, `GenesExpressedInHepatocytes.csv` | 376b3d2 (2026-05-08) |
| beyergroup/HepatocyteDamageScore | GitHub fork of the above, identical; Zenodo 10.5281/zenodo.20087796 | 376b3d2 |
| nevelsk90/R_scripts | The maintainer's general helpers (`usefulRfunc.r`, `func_analysis.R`), sourced by the PDS scripts | master |

Xenium data and clinical metadata: Zenodo 10.5281/zenodo.15746500.

## Functions to consolidate

| Function | Where | Notes |
|---|---|---|
| `damage_signature.func(DElist, thresh = 0.75, geneFilter)` | `SharedFunctions.R` (single source) | Signature derivation. Ranks p-values with `rank()` defaults, so a gene missing from a study gets a bottom rank there (`na.last = TRUE`). Also returns `median_rank`. |
| `DS_calc.func(expr, DSignature, ntop = 42, ceilThrsh = 0.05, wghtd = TRUE, useOrder)` | `SharedFunctions.R` (single source) | Score = (n_up/ntop)·AUC_up − (n_down/ntop)·AUC_down, where n counts genes present in the matrix; AUCell `aucMaxRank = ceiling(ceilThrsh · nGenes)`. Values used in the papers: ceilThrsh 0.05 / 0.1 / 0.3, ntop 42 / 60 / 150 / 449. |
| `fun_homoTO.FROMmouse` | R_scripts/usefulRfunc.r | Mouse→human via Orthology.eg.db; genes with no ortholog fall back to `toupper(mouse symbol)`; Cd59a→CD59 hard-coded. |
| `fun_homoTO.FROMmouse` | HDS misc/ConvertGeneListHumanToMouseToHuman.R | Same API; genes with no ortholog become NA (matches the paper: omitted). |
| `fun_human_to_mouse` | HDS misc/convert_SHGS_from_human_to_mouse.R | Same as the previous row, plus Cd59a→CD59. |
| Cross-validation, randomization, signature size | PDS `DiseaseScore_Dev_CrossValidation.r` (`rbo_DS.func`), `DiseaseScore_Dev_SigSize.test.r`; HDS `misc/HDS_cross_validation.R`, `misc/HDS_randomization_test.R` (`perturbationTestFunction`) | The same procedures, written twice. |
| Plot and statistics helpers | PDS `PAdotHeatPlot`, `fingerprintPlot`, `hclustfun`; HDS `median_IQR`, `stat_box_data` | Copy-pasted within each repository; not package material. |

## Known issues in the archives

- The PDS scripts load `SharedFunctions.R` from
  `raw.githubusercontent.com/PauUng/HepatocyteDamageScore/master/SharedFunctions.R`, which now returns 404
  (the file is at `main/misc/SharedFunctions.R`).
- The PDS scripts also load files that are in no repository and exist only on the lab workstation
  (`cell-damage-score/AUCell_script.r`, `Universal_Damage_Signature_Tim_Paula_Version.R`, and helpers).
