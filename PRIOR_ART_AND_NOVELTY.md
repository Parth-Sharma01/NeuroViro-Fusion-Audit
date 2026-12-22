# Prior Art and Novelty Assessment

## Search Method
- **Database:** CrossRef REST API (`/works`, `type:journal-article`)
- **Date:** 2026-12-10
- **Queries:** (1) `network medicine SARS-CoV-2 host interactome drug repurposing`, (2) `SARS-CoV-2 protein interaction map reveals targets for drug repurposing`, (3) `neurotropic virus neurodegeneration protein-protein interaction network`, (4) `Walking the interactome for prioritization of candidate disease genes`.

## Prior-Art Comparison Matrix
| Study | DOI | What It Accomplished | What Remained Untested |
| :--- | :--- | :--- | :--- |
| Sadegh et al. (2020), *Nat. Commun.* | `10.1038/s41467-020-17189-2` | Built CoVex network medicine platform for SARS-CoV-2 host interactome & drug repurposing. | Did not focus on AD/PD/ALS cross-disease convergence or leakage-free RWR+sequence ML. |
| Habibi et al. (2021), *Sci. Rep.* | `10.1038/s41598-021-88427-w` | Analyzed SARS-CoV-2 protein interaction network for repurposing. | Lacked degree-matched null models and multi-disease neurodegeneration genetics. |
| Köhler et al. (2008), *Am. J. Hum. Genet.* | `10.1016/j.ajhg.2008.02.013` | Established RWR on PPI networks for disease-gene prioritization. | Did not fuse out-of-fold RWR with protein sequence features for viral-target prediction. |

## Defensible Novelty Conclusion
- **Do NOT claim algorithmic novelty for NeuroViro-Fusion 2.0:** Random Forest (`0.663 / 0.174`) slightly outperforms or matches the soft-voting fusion ensemble (`0.652 / 0.173`). Combining existing RWR, STRING, and Random Forest is not by itself a novel algorithm.
- **Defensible Contribution:** A **rigorous, negative-control-audited benchmark** demonstrating (1) that apparent betweenness centrality enrichment of viral-targeted ND genes disappears under 1,000x degree-matched null modeling, (2) that UniProt sequence composition + out-of-fold RWR provides modest, above-chance ranking (`PR-AUC = 0.174` vs. `0.092` baseline), and (3) exact evidence-separated prioritization of multi-disease candidates (`GSK3B`, `RIPK1`, `GRN`, `APP`, `NDUFB9`, `CDK1`) without overclaiming causality.
