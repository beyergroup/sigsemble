# Bundled signatures

The published damage signatures from Padvitski et al., *Cell Genomics* 2026
([doi:10.1016/j.xgen.2026.101337](https://doi.org/10.1016/j.xgen.2026.101337)). They are bundled under the
package license with the agreement of the co-authors (Paula Unger Avila, Andreas Beyer; 2026-11-05).
Read them with `get_signature()`. They are rebuilt with `data-raw/signatures.R`.

| File | Signature | Genes | Source (repository, commit, file) |
|---|---|---|---|
| `PDS_mouse.tsv` | podocyte damage signature, mouse | 381, ranked by mean rank (single-cell and bulk ranks kept) | beyergroup/PodocyteDamageScore, 201cdbc, `podocyteDamageSignature.tsv` (Zenodo 10.5281/zenodo.19916603) |
| `HDS_mouse.tsv` | hepatocyte damage signature (HDAG), mouse | 2,614, ranked by mean rank over 18 studies | beyergroup/HepatocyteDamageScore, 376b3d2, `gene_sets_and_tables/HDAG.csv` |
| `HDS_human_top42.tsv` | HDS top 42 mapped to human genes, manually curated | 42, in HDS order | same, `gene_sets_and_tables/HDAGTop42mappedToHumanGenesManuallyModified` |

Columns:
- `gene`;
- `mean_rank` (and `median_rank`, or `rank` for the human table);
- `direction`: +1 = up in damage, −1 = down;
- for the human table, the Ensembl ID.

The source files are unchanged except for the column names and sorting by rank.

## Updated PDS (v3)

Not published. Read it with `get_signature("PDS", version = "v3")`; rebuilt with
`data-raw/signature_pds_v3.R`. Bundled since 2026-11-19.

| File | Signature | Genes | Source (repository, commit, file) |
|---|---|---|---|
| `PDS_v3_mouse.tsv` | updated podocyte damage signature, mouse | 747, ranked by mean rank; `median_rank` and `n_studies` kept | the analysis repository of the STAR Protocols paper, `results/2026-11-18_pds_v3sig_test_signature/derived_signature.tsv` |

It was re-derived with `test_signature()` (n_top 42) from 45 podocyte DE tables in 43 families.
These are the published study set, with the Coq2 single-cell table excluded and 10 tables re-derived
from raw data (listed in that folder's `log.txt`). The derivation was restricted to the PDS gene
universe. Its top 42 has 15 up and 27 down genes and shares 28 genes with the published top 42. The
evidence for it is in the analysis repository of the STAR Protocols paper.

## Gene universes

The genes expressed in the target cell type, within which the signatures were derived (the
`gene_universe` of `derive_signature()`). Read them with `get_gene_universe()`; rebuilt with
`data-raw/gene_universes.R`. Bundled since 2026-11-11, with the signatures they belong to.

| File | Cell type | Genes | Source |
|---|---|---|---|
| `PDS_universe_mouse.tsv` | podocytes, single-cell/single-nucleus RNA-seq | 9,991 | `SCSN_allPodoGenes.rda` (podocyte damage score project, `Code/gene_sets_and_tables/`; an RDS file despite its extension) |
| `HDS_universe_mouse.tsv` | hepatocytes, single-cell RNA-seq | 9,453, with `detection_rate` (share of hepatocytes with a count; all >= 3 %) | beyergroup/HepatocyteDamageScore, `gene_sets_and_tables/GenesExpressedInHepatocytes.csv` |

380 of the 381 PDS genes are in the podocyte universe (not `Cxcl1`); all 2,614 HDS genes are in the
hepatocyte universe.

There is no published human PDS table. The paper mapped the mouse PDS to human orthologs in its
scripts. Ortholog mapping comes with sigsemble v0.2.
