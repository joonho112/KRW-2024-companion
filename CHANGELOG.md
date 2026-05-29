# Changelog

Notable changes to *A Code-Level Companion to Kline, Rose & Walters (2024)*.
The current archive-vs-paper discrepancy state is tracked in Appendix B
(Discrepancy Register); this file records the release history.

## v6.0.1 — 2026-05-29

Reference-accuracy pass following external review.

- Aligned all Online Appendix references to the published lettering
  (A = weighted loss; B = proofs; C = posteriors and between-grade variance;
  D = hierarchical log-spline estimator; E = Monte Carlo; F = additional
  figures and tables).
- Corrected the precision-dependence equation numbering in Chapter 14
  (model = Eq. 8; four moment conditions = Eq. 9; industry additions = Eq. 10).
- Clarified the same-industry posterior likelihood explanation in Chapter 19
  to match the two-level code path, and marked the Python posterior excerpt as
  schematic.
- Corrected the producer-script provenance table in Chapter 27 to name the
  final artifact writers (`sumstats.do`, `decons.m`, `print_results.do`).
- Recorded these corrections as internal-consistency entries B-int.7–B-int.9
  in Appendix B.
- Verified every bibliography entry against Crossref, added DOIs throughout,
  and corrected a misattributed reference (a ranking-procedures citation) to
  the correct author and source.

## v6.0 — 2026-05-28

Publication-readiness release. The central addition is a render-time
verification substrate (`_companion/verification/`) that recomputes the
paper's published quantities from the shipped artifacts and compares them to a
ground-truth registry, producing an automatically generated **Replication
Scorecard** (111 checks; 110 pass). The single non-matching cell is a
documented typo in the published Table 1 (the Black Female Wald statistic;
discrepancy B.16), not a replication error.

- Converted the names, firms, and appendix verification chapters from static
  prose claims into executed, render-time checks.
- Added named-entry checks for the firm-level report cards (Tables F5/F6).
- Strengthened the equation-to-code crosswalk, the verbatim code excerpts, and
  cross-reference integrity throughout.
- Added a front-matter notation glossary, pipeline and dependency diagrams, and
  part-opener pages; standardized terminology (discordance rate, DR).
- Established the Discrepancy Register (Appendix B) and the machine-checked
  facts appendix (Appendix A).

## Earlier history

Earlier revisions (through v5.4) refined the manuscript's structure, code
fidelity, and reference accuracy across successive review and revision cycles.
