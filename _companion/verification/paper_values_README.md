# Ground-truth registry — `paper_values.csv`

`paper_values.csv` is the registry of published values that the render-time
verification harness (`verify.R`, `scorecard.R`) checks the replicated outputs
against. Each row is one published quantity from Kline, Rose & Walters (2024).

## Columns

| Column | Meaning |
|---|---|
| `id` | Unique identifier used by `krw_check()` and the scorecard. |
| `exhibit` | Source exhibit in the paper (e.g., Table 1, Table F4, Section V). |
| `quantity` | Human-readable description of the value. |
| `paper_value` | The value as published in Kline, Rose & Walters (2024). |
| `unit` | Unit / scale (proportion, percent, count, …). |
| `tolerance` | Maximum absolute deviation allowed for a PASS (set to the paper's reporting precision). |
| `paper_locator` | Where the value appears (table / section / page). |
| `likely_artifact` | The shipped artifact the replicated value is read from. |
| `source_status` | Whether the value comes from the main text, the Online Appendix, or is verified directly from data. |
| `confidence` | Confidence in the registry entry. |
| `notes` | Clarifying notes, where applicable. |

## Coverage

The registry holds the published quantities used throughout the book. The
automatically generated Replication Scorecard (Chapter 27) checks a curated
headline subset at render time; the remaining rows are verified in context
within the relevant chapters.
