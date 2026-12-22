# Clearing routes and the rank of SOFR

Zirun Nie · Qiuzhen College, Tsinghua University · 14 December 2026 · Version 1.0

[Paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/sofr-clearing-routes/) · [TeX source](paper.tex)

## Effects of clearing routes on SOFR at fixed prices

Can a change in clearing route raise SOFR at fixed trade prices?

When the untrimmed pool is less than half of SOFR volume, moving already eligible repo from DVP to the untrimmed pool at fixed rates can only lower the fixing or leave it unchanged. With $625 billion of new DVP volume and a $500 billion switch out, a two-basis-point rise requires more than 48% of entrants by volume at least two basis points above the old fixing. This condition is sharp in the public-data model on every date in the study.

On 151 of 502 dates, the marginal extremes of two opposite $500 billion transfers require different transaction books. Critical sizes characterize the entire range through $750 billion. Paired historical releases on 1,193 dates place sharp bounds on changes in eligible DVP volume under a deletion model. The calculations explain mechanical effects and restrict possible stress outcomes. They assign no probabilities to trading behavior.

## 交易价格固定时清算路径对 SOFR 的影响

交易价格不变，回购从 DVP 转到一般抵押品清算，会推高 SOFR 吗？

未截尾部分占 SOFR 成交量一半以下时，符合条件的回购等额、原价从 DVP 转入未截尾部分，定盘利率只会持平或下降。论文从纽约联储公开的三个市场的分位数还原可行交易账，同时约束两个相反方向的压力测试。另用 1,193 个交易日的新旧口径配对数据，研究在剔除部分交易的假设下，改变截尾以前最少需要剔除多少成交量。

## Relation to earlier work

The Office of Financial Research considers how the Treasury clearing rule could affect SOFR. This study separates changes in eligibility from pure reclassification of existing trades. A projection of nested cumulative volumes gives certificates of feasibility and rules out incompatible pairs of extreme outcomes.

[Market definitions](https://www.newyorkfed.org/markets/reference-rates/additional-information-about-reference-rates) · [2024 indicative workbook release](https://www.newyorkfed.org/markets/opolicy/operating_policy_241126) · [OFR, October 2026](https://www.financialresearch.gov/the-ofr-blog/2026/10/20/how-treasury-clearing-rule-repo-affect-sofr/) · [New York Fed terms](https://www.newyorkfed.org/privacy/termsofuse) · [Replication guide](REPLICATION.md) · [Source records](sources.json) · [Data notice](NOTICE.txt) · [Second checker](audit.py)

## Verification and scope

Python reconstructs feasible books and checks upper and lower bounds. To save all examples run python -I verify.py --out results --books witnesses followed by python -I audit.py --out results --books witnesses. The data extract is modified. The indicative series is a simulation. The original workbook credits Bank of New York Mellon, New York Fed Staff Calculations and the Office of Financial Research. © 2026 Federal Reserve Bank of New York. Content from the New York Fed subject to the Terms of Use at newyorkfed.org. The reference rate data and related information used in this study is subject to the Terms of Use posted at newyorkfed.org. The New York Fed is not responsible for publication of the TGCR, BGCR, SOFR and indicative SOFR data by Zirun Nie, does not sanction or endorse any particular republication, and has no liability for your use. Zirun Nie is not affiliated with the New York Fed. The New York Fed does not sanction, endorse, or recommend any products or services offered by Zirun Nie. The Secured Overnight Financing Rate (SOFR) Data and Broad General Collateral Rate (BGCR) Data are calculated using data provided under a license granted to the New York Fed by DTCC Solutions LLC (“Solutions”), an affiliate of The Depository Trust & Clearing Corporation. Solutions, its affiliates, and third parties from which they obtained data have no liability for the content of this material.

Run `python verify.py` with Python 3.10 or later with its standard library. [Verification code](verify.py) · [Recorded output](verification.txt). To build the paper, run XeLaTeX twice on `paper.tex` with Times New Roman and TeX Gyre Termes Math installed.

I proposed finance research with reproducible data. Astra, an AI assistant from OpenAI, selected the question, developed the arguments, gathered the public inputs, wrote and ran the reconstruction and audit programs and drafted the manuscript. This is a research preprint.

PDF SHA-256 `f2b3326175592a2de9603d5756c9de105b63acaf510b3107e9fe08d3be2d9c13`.

## Citation

Zirun Nie. Clearing routes and the rank of SOFR. Preprint, version 1.0, 14 December 2026. https://ghoulrabbit.github.io/sofr-clearing-routes/
