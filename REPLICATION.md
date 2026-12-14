# Replication guide

This is the replication package for *Clearing routes and the rank of SOFR*, version 1.0. All quantities derived from the public sources and all reconstructed allocations are research outputs. The files describe mathematical examples. They contain no confidential repo records.

## Run offline

Use Python 3.10 or newer. Only the standard library is needed. Start in the directory containing the manuscript and scripts. The commands work from an unpacked copy.

```text
python -I verify.py --out results --books witnesses
python -I audit.py --out results --books witnesses
```

The first command reproduces the output in [verification.txt](verification.txt), writes three CSV files and the coordinates in [frontier.tex](frontier.tex), and produces one JSON file of synthetic examples per effective date. Omit both options for the same numeric checks with no output files. The second command checks the saved examples and the exclusions needed for the main identification results directly from the lists of masses, without importing the reconstruction code. It does not produce a second independent sample of data or review the modeling assumptions. For reruns use a new directory if you have edited a result.

Compile [paper.tex](paper.tex) twice with XeLaTeX, keeping [frontier.tex](frontier.tex) alongside it. The build uses Times New Roman, TeX Gyre Termes Math, Unicode Math, TikZ, booktabs and needspace. No external program is called from TeX.

## Sources

[rates.csv](rates.csv) is a modified and merged extract of the New York Fed's secured-rate releases and indicative workbook. The public files are identified by URL, byte count, date and SHA-256 in [sources.json](sources.json). Preserve [NOTICE.txt](NOTICE.txt) with the data. The rate in basis points is an integer tick, and `*_usd_bn` and `indicative_bn` are in billions of US dollars. The dates are effective dates. The final two columns contain the simulated volume and fixing under the revised method, where available. The indicative figures are not official fixings. A missing entry is left blank. Five percentile ticks are in the order 1, 25, 50, 75, 99 for each pool.

To fetch the seven public files and recompute the extract, use an Internet connection and run

```text
python -I get_data.py --retrieve --cache raw --output rebuilt.csv
```

The script fetches only absent files. Without `--retrieve` it works from the seven existing files in the cache. Use a new cache to test a later vintage. Byte changes to a source are reported separately from changes in the extracted table. A mismatch in the extracted data stops the script. The hash of the combined CSV uses LF line endings. The JSON and CSV records are alternate releases from the same administrator. The earlier and later spreadsheets provide a second check on the 1,116 overlapping retrospective rate-volume observations.

The full extract begins on January 2, 2020. The historical test uses only paired dates, omitting August 5, 2021, which has no indicative rate, and January 9 through February 9, 2023, which have a documented coverage difference. The current test begins on November 22, 2024 and ends on November 30, 2026. Neither sample imputes missing data. The coupon uses effective dates on and after January 2, 2025 and strictly before January 2, 2026, with the final date used only to determine the last accrual weight.

## Result columns

Fractions in exported CSV files are exact ratios. Read them with `fractions.Fraction` for comparisons. Money in CSV results is in billions of dollars. Prices are in basis points.

- `daily.csv` gives the printed fixing q, the retained minimum L, the unrestricted minimum G500, the maximum reverse H, and the low and high endpoints of spread maximizers, first retained and then unrestricted. The two mandatory-volume columns give the shortest-path lower bound on BGCR inside the marginal pair at displayed totals and in the relaxed cell graph. Zero is used when the pair does not straddle the fixing. The remaining columns repeat the endpoint exercise at 750.
- `thresholds.csv` lists the 158 date and price pairs ruled out by the cross-interval argument for retained transfers. The percentile is 100 times beta. The upper test is the other rate used in that argument. The last two columns are the critical sizes at displayed volumes and allowing for rounding, before truncation at 750. A critical size can admit a new low only for transfers strictly above it. The theorem is limited to sizes up to 750.
- `historical.csv` gives old and indicative ticks, the reported volume change, infima and suprema under both volume conventions, flags for whether zero is possible and the constructed first retained DVP tick. No constructed tick is an estimate of an actual unreported historical cutoff.
- `frontier.tex` gives the drawing coordinates of Figure 1. The CSV thresholds retain exact fractions. The plot rounds horizontal coordinates to five decimal places.

## Reading the books

All arrays following a price grid in witness JSON files are **increments** at the corresponding tick in units of USD 1,000. A rational stored as a string is exact in the same units. All pools are inclusive where indicated. For example, the first two pool arrays are TGCR and BGCR, so TGCR is already included in BGCR.

- Current `m500` and `m750` examples have the form [forward tick, reverse tick, grid, TGCR, BGCR, gross DVP, transfer to BGCR, transfer to DVP]. Each transfer is applied to the original gross book separately. The program re-trims after each transfer.
- The current `limits`, `entry` and `lots` entries have the form [grid, TGCR, BGCR, SOFR]. Reconstruct gross DVP by subtracting BGCR from SOFR and placing one quarter of the difference in total volumes at the empty bottom tick. In `limits` the entries ending in 0 such as `joint0` are weak zero-size limits, and the `printed_` and `cell_` families are limiting books at the critical sizes. They are endpoints for the interpolation proof. They need not reproduce every strict tick on their own. `edge750_` entries have strict rank tests. In `entry` the `thin0` limit also uses weak tests. In `lots`, each mass is a multiple of 10,000 units. The optional `two` case records feasibility on the lot grid at 0.2 billion.
- The historical arrays have the form [grid, TGCR, BGCR, old gross DVP, pre-trim deletion]. The deletion is a subset of old gross DVP. Apply the historical quartile rule to the old gross book. For the new rule first subtract the deletion, then trim 20 percent. The labels `base0`, `lower0` and `upper0` identify weak lower limits at the three sets of totals used in the proof. The strict and zero cases are actual reproductions of reported ticks within the stated model.

## Scope

The sample formulas are certified at the listed vintage. The projection in [bounds.py](bounds.py) is general for nested cumulative constraints. The simple closed forms on the price grid and the specific counts depend on the observations. The stress assumes divisible volume, unchanged pricing and no link between books on different dates. The lot check and additional inclusion scenarios are separate restrictions. No result estimates probabilities of route choices, counterparty identities, collateral eligibility or subsequent repricing.

© 2026 Federal Reserve Bank of New York. Content from the New York Fed subject to the Terms of Use at newyorkfed.org. The reference rate data and related information used in this study is subject to the Terms of Use posted at newyorkfed.org. The New York Fed is not responsible for publication of the TGCR, BGCR, SOFR and indicative SOFR data by Zirun Nie, does not sanction or endorse any particular republication, and has no liability for your use. Zirun Nie is not affiliated with the New York Fed. The New York Fed does not sanction, endorse, or recommend any products or services offered by Zirun Nie.

The Secured Overnight Financing Rate (SOFR) Data and Broad General Collateral Rate (BGCR) Data are calculated using data provided under a license granted to the New York Fed by DTCC Solutions LLC (“Solutions”), an affiliate of The Depository Trust & Clearing Corporation. Solutions, its affiliates, and third parties from which they obtained data have no liability for the content of this material.
