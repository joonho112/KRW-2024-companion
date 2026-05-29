# A Code-Level Companion to Kline, Rose & Walters (2024)

## About

This is a **code-level companion Quarto Book** to:

> Kline, P., Rose, E. K., & Walters, C. R. (2024). A discrimination report card. *American Economic Review*, 114(8), 2472--2525. https://doi.org/10.1257/aer.20210127

The companion walks trained statisticians and econometricians through every script in the publicly available replication archive, connecting each computational step to the paper's theoretical framework.

## Book Structure

The book contains **31 chapters** organized into **7 Parts** (~77,500 words):

| Part | Chapters | Topic |
|:-----|:--------:|:------|
| 1 | 1--2 | Introduction and Overview |
| 2 | 3--5 | The Decision Problem (Theory + DRrank) |
| 3 | 7--11 | Ranking Names |
| 4 | 12--15 | Ranking Firms --- Data and Estimation |
| 5 | 16--20 | Deconvolution and Prior Estimation |
| 6 | 21--27 | Report Cards |
| 7 | 28--31 | Monte Carlo, Conclusion, and Appendix |

## Rendering

### Prerequisites

- [Quarto](https://quarto.org/) 1.4+
- R 4.3+ with packages: `knitr`, `Statamarkdown`, `reticulate`
- Python 3.11+ (conda recommended) with: `numpy`, `scipy`, `pandas`, `matplotlib`, `gurobipy`
- Stata 16+ (for live Stata code blocks)
- Gurobi 9.0+ with academic license

### Render Command

```bash
# Ensure quarto, R, and (for live Stata code blocks) the Stata binary are on your PATH, then:
quarto render
```

The rendered book appears at `_book/index.html`.

### Reproducibility Modes

| Mode | Software Required | Description |
|:-----|:-----------------|:-----------|
| `reader-cached-render` | Python + R + Quarto | Default: uses pre-computed artifacts |
| `author-full-render` | All software + cluster | Full pipeline re-execution |
| `source-audit-only` | None | Read code and commentary only |

## Directory Structure

```
krw-2024-companion/
├── _quarto.yml                  # Book configuration
├── index.qmd + 31 chapters     # Book content
├── references.bib/.qmd         # Bibliography
├── styles.css                   # Custom CSS
├── code/                        # Replication archive scripts
├── data/                        # Experimental data
├── dump/                        # Intermediate outputs
├── figures/                     # Pre-generated figures
├── tables/                      # Pre-generated tables
├── _sources/                    # Reference materials (paper, TeX, slides)
├── _companion/                  # Derived code and outputs
└── _book/                       # Rendered HTML output
```

## Citation

If you find this companion useful, please cite the original paper:

> Kline, P., Rose, E. K., & Walters, C. R. (2024). A discrimination report card. *American Economic Review*, 114(8), 2472--2525.

## Author

JoonHo Lee (jlee296@ua.edu), The University of Alabama

## License

This companion is intended for educational and research purposes.
