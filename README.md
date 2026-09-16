# Submission repository — status and structure

This is a repository for the analysis behind the
manuscript's coral-reef seasonal-thermal-structure results.

## Notes
- Bulk daily SST series are **not** included here, by design — only
  derived per-site and pooled tables. The two small per-site daily extracts
  under `figures/main/figure2/data/inset_climatology/` are a deliberate
  exception (2 of 81 sites, needed to reproduce one figure panel).

## Structure

```
/
├── README.md                    (this file)
├── manuscript/
│   └── Section2_supplementary.md   Methods S1.1-S1.13, Tables S1-S20, Figure S1-S13 captions
├── figures/
│   ├── main/
│   │   ├── figure1/               conceptual figure — DONE (R code, data, rendered PDF/PNG at 169mm/600dpi, verified portable)
│   │   └── figure2/               empirical figure — DONE (R code, data, rendered PDF/PNG, verified portable)
│   └── supplementary/             Figures S1-S13 — DONE (12 R + 1 Python, styled, verified; see STATUS.md)
├── tables/                        Tables S1-S20 — DONE (built + verified; see STATUS.md)
└── code/                          Methods S1.1-S1.12 pipeline, reorganized — DONE (see README.md)
```

## What's actually done

| Item | Status |
|---|---|
| Figure 2 (R code + data + rendered figure) | **Done**, copied in, re-verified to run from this location |
| Figure 1 (conceptual) | **Done** — finalized (round 2): every in-panel annotation at 8pt+ (GCB minimum), built and exported at true 169x230mm/600dpi + vector PDF, `figures/main/figure1/`, verified portable from this location; caption written |
| Table S2 (full per-site metrics) | **Done** — `tables/Table_S2_site_metrics.csv` (81 x 56), built by `tables/build_table_S2.R`, verified against Tables S3/S6/S8; data dictionary in `tables/Table_S2_data_dictionary.md` |
| Tables S1, S3–S20 | **Done** — all 19 built by `tables/build_tables_S1_S3-S20.R`, verified against the manuscript text (two small flagged discrepancies, see `tables/Tables_S1_S3-S20_notes.md`) |
| Figures S1–S13 | **Done** — all 13 built with consistent styling (12 in R, 1 in Python reusing a validated function), verified against the manuscript text; see `figures/supplementary/STATUS.md` |
| Code (Methods S1.1–S1.13 pipeline) | **Done** — 30 scripts + shared `lib/` reorganized into 12 subsection folders under `code/`; `lib/` verified to import/run standalone, one validation script run end-to-end and reproduced its published numbers; the rest are syntax-checked and path-fixed but need the full working repo's data archive to run (honestly documented in `code/README.md`, not glossed over) |

