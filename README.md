# A Code-Level Companion to Kline, Rose & Walters (2024)

📖 **Read the book online:** <https://joonho112.github.io/KRW-2024-companion/>

## About

A **code-level companion** (a Quarto book) to:

> Kline, P., Rose, E. K., & Walters, C. R. (2024). A discrimination report card. *American Economic Review*, 114(8), 2472–2525. <https://doi.org/10.1257/aer.20230700>

It walks trained statisticians and econometricians through **every script in the paper's publicly available replication archive** (Stata, Python, Matlab, R, and the `drrank` package), connecting each computational step to the empirical-Bayes theory: latent-discrimination estimation, nonparametric deconvolution of the prior, pairwise posterior probabilities, the Bayes-risk grade-optimization integer program, the precision-dependence GMM model, the information–reliability frontier, and the Monte Carlo evaluation of the grades.

## A *verified* companion

The companion does not merely *describe* the replication — it **demonstrates** it. A render-time verification substrate (`_companion/verification/`) recomputes the paper's published quantities from the shipped artifacts and checks them against a ground-truth registry, producing an automatically generated **Replication Scorecard**:

- **111 published quantities re-checked at render time; 110 pass (99%).**
- The single non-matching cell is a documented typo in the published Table 1 (the Black Female Wald statistic; discrepancy B.16), not a replication error.

Appendix A (machine-checked facts) and Appendix B (a discrepancy register that separates archive-vs-paper mismatches from corrected drafting errors) accompany the 31 chapters.

## Book structure

31 chapters + 2 appendices, organized into 8 parts (~77,500 words):

| Part | Chapters | Topic |
|:--|:--:|:--|
| 1 | 1–2 | Introduction and Overview |
| 2 | 3–5 | The Decision Problem (theory + the `drrank` package) |
| 3 | 6–11 | Ranking Names |
| 4 | 12–15 | Ranking Firms — Data and Estimation |
| 5 | 16–20 | Deconvolution and Prior Estimation |
| 6 | 21–27 | Report Cards |
| 7 | 28–31 | Monte Carlo and Conclusion |
| — | A, B | Appendices — machine-checked facts; discrepancy register |

## Reading and building

The rendered book is published via GitHub Pages at <https://joonho112.github.io/KRW-2024-companion/>.

To build it locally:

```bash
quarto render
```

The repository ships the Quarto **freeze cache** (`_freeze/`), so `quarto render` reproduces the book — including the executed verification checks — **using only Quarto**, with no R/Python/Stata/Gurobi environment required. The output appears in `_book/`.

To re-run the computations from scratch instead of using the freeze cache, you need:

- [Quarto](https://quarto.org/) 1.4+
- R 4.3+ with `knitr`, `reticulate`
- Python 3.11+ with `numpy`, `scipy`, `pandas`, `matplotlib`, `ipython` (and `gurobipy` + a Gurobi licence for the grade optimization)
- Stata 16+ for the live Stata code blocks

The raw application-level microdata (`data/data.dta`) is **not** redistributed here; obtain it from the paper's official replication archive. The shipped per-firm and per-name aggregates are sufficient for the book's render-time verification.

## Repository layout

```
KRW-2024-companion/
├── _quarto.yml                  # Book configuration
├── index.qmd, 01–31 *.qmd       # Front matter + 31 chapters
├── A-*.qmd, B-*.qmd             # Appendix A (machine-checked) + B (discrepancy register)
├── parts/                       # Part-opener pages
├── references.bib / .qmd        # Bibliography
├── styles.css                   # Custom CSS
├── _companion/verification/     # Verification substrate: registry + harness + scorecard
├── code/                        # The KRW replication-archive scripts (annotated by the book)
├── data/                        # Firm- and name-level estimate aggregates (raw microdata excluded)
├── dump/, tables/, figures/     # Pre-computed artifacts the book reads and displays
├── _freeze/                     # Quarto freeze cache (renders the book with no R/Python env)
├── requirements.txt, *.sh       # Python dependencies + pipeline driver scripts
├── CHANGELOG.md
└── LICENSE
```

## Citation

This companion is secondary to, and documents, the original article — please cite it:

> Kline, P., Rose, E. K., & Walters, C. R. (2024). A discrimination report card. *American Economic Review*, 114(8), 2472–2525. <https://doi.org/10.1257/aer.20230700>

## Author

JoonHo Lee (jlee296@ua.edu), The University of Alabama

## License

Released under the MIT License — see [`LICENSE`](LICENSE).
