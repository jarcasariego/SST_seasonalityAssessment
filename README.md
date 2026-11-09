# Submission repository — status and structure

This is a repository for the analysis behind the manuscript: 
"Reliable timing, unreliable magnitude: seasonal information, environmental memory, and coral resilience in a warming ocean"
Submitted to Global Change Biology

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
│   │   ├── figure1/               conceptual figure (R code, data, rendered PDF/PNG at 169mm/600dpi, verified portable)
│   │   └── figure2/               empirical figure (R code, data, rendered PDF/PNG, verified portable)
│   └── supplementary/          
├── tables/                        
└── code/                          
```

