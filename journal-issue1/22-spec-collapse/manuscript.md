# Summarising many analytic specifications of one meta-analysis: a re-analysis of Cochrane reviews and a coverage simulation

**Article type:** Research (methods; meta-epidemiological study and simulation).

**Author:** Mahmood Ahmad [OWNER TO CONFIRM: full author list and order; as a journal editor the author should consider not being sole or senior author]

**Affiliations:** Royal Free Hospital, London, United Kingdom; Tahir Heart Institute, Rabwah, Pakistan [OWNER TO CONFIRM]

**ORCID:** [OWNER TO CONFIRM: 0000-0001-9107-3704 or 0009-0003-7781-4478]

**Correspondence:** [OWNER TO CONFIRM: name and e-mail address to publish]

**Running head:** Summarising meta-analytic specifications

**Keywords:** Meta-Analysis as Topic; Research Design; Confidence Intervals; Data Interpretation, Statistical; Computer Simulation

## Abstract

**Background:** A multiverse analysis re-runs one data set under many defensible analytic choices. Pooling them by inverse variance, as if independent, gives intervals that are too narrow. A software project reported that such pooling called 88% of 473 Cochrane meta-analyses "robust" (95% interval excludes no effect), against 33% for its correction, a "mixture" interval that averages them. We asked whether the contrast is informative, whether the reviews were read correctly, and whether the mixture improves on one ordinary analysis.

**Methods:** We re-ran the project on its own inputs and on inputs re-read with a corrected data loader (one analysis per review, 463 reviews). Up to 36 specifications per review (three heterogeneity estimators, Wald or Hartung-Knapp intervals, three outlier rules, with or without trim-and-fill) were summarised by ten rules, including inverse-variance pooling and the mixture. A simulation of normally distributed study results with known within-study variances (90 scenarios, 500 or 1,000 replications each) measured coverage and false "robust" calls. Not registered; post hoc relative to the project.

**Results:** The project's figures reproduced. With corrected inputs, inverse-variance pooling called 89.2% of reviews robust and the mixture 37.6%. A reference analysis with a Hartung-Knapp interval called 42.3%; its verdict differed from the mixture's in 32 reviews (6.9%), with the mixture more cautious in 27. Other rules ranged from 31% to 65%. When the true mean was 0, inverse-variance pooling covered it in 7% to 46% of runs. In clean scenarios with that mean, the mixture covered 94% to 100% and stayed within 1.9 percentage points of the reference Hartung-Knapp interval. Outliers and selective reporting reduced coverage, especially with many studies (outliers, 40 studies: 77% to 83%).

**Conclusions:** Inverse-variance pooling of specifications should not be used. In 36-specification grids of this kind, which re-analyse the same study results, the mixture behaved like one conservative analysis. The 88% versus 33% contrast is not a rate of wrong conclusions; a dated, limited search identified no published use of such pooling. Sparse binary data were not simulated. Post hoc: the t distribution, not mixing, drove clean-data coverage; the Hartung-Knapp floor changed verdicts in many reviews.

## Introduction

A single data set can be analysed in many defensible ways. Researchers have proposed to show this explicitly, by running all reasonable analyses and displaying the results, under the names multiverse analysis [1] and specification curve analysis [2]. The same idea appears as "vibration of effects" in epidemiology [3] and in meta-analysis, where the choice of inclusion criteria and models alone can reverse the sign of an indirect comparison [4]. Specification-curve and multiverse methods have also been applied to meta-analysis, varying which studies are included and how they are synthesised; such studies typically report the distribution of summary effects and the share of specifications that are significant [5-7]. Many-analyst studies, in which independent teams analyse the same data, find a wide spread of results [8,9], and it has been argued that the multiplicity of analysis strategies threatens replicability [10], that one analysis should not decide a question [11], and how multi-analyst studies should be conducted and reported [12]; a framework for evaluating analytic decisions is given in [13].

The harder question is what to say at the end: one summary interval, or a verdict, from a set of results that all come from the same data. Specification curve analysis proposes a graphical display and joint inference across all specifications [2], which tests whether at least one specification rejects the null; a later method controls the family-wise error rate for any chosen specification [14]. In the many-analysts literature, Bartoš and colleagues (a preprint, not peer reviewed as far as we know) argue that a standard meta-analysis of the teams' estimates treats them as independent and so understates the standard error, and propose a weighted likelihood in which the data's information is counted at most once [15]. In their simulations the standard method's standard error shrinks as the number of analyses grows and its type I error rises with it; the weighted-likelihood version does not have this fault [15]. A same-data meta-analysis framework for neuroimaging multiverse outputs likewise treats the dependence among analyses of one dataset explicitly [16].

A software project (Spec-Collapse Atlas, version 0.2.0, public code repository, June 2026) applied this idea to Cochrane reviews. For each of 473 reviews it built 36 specifications, pooled them "naively" by inverse variance, and compared the verdict with a corrected mixture interval. It reported that the naive pool called 88% of reviews robust and the mixture interval 33%, so that 55% were "falsely robust". These figures raise three questions that this paper answers.

First, is the naive comparator what anyone does? A comparator that nobody uses overstates the benefit of a correction. Second, were the 473 reviews read correctly? Which analysis is taken from a review, and on which scale, can change the verdict, so we checked the project's loader against a second, corrected loader. Third, when, if ever, does the mixture interval beat the sensible alternatives? We therefore (a) reproduced the shipped numbers, (b) re-read the corpus with a corrected loader, (c) added the comparators that practice and the literature suggest, and (d) ran a coverage simulation that we designed before running it.

## Methods

### Design and plan

This is a meta-epidemiological re-analysis plus a simulation study, written up following ADEMP for the simulation [17] (Appendix 1). The work is post hoc relative to the project: its headline results, its earlier null simulation and the fact that one comparator never disagreed with the mixture verdict were known before we began. The simulation design and four hypotheses were written in the header of the simulation script before it was run, and a hash of the script was saved. This record was made by the same AI-assisted process that ran the simulation and has no external time-stamp, so it does not independently establish the order. The corpus comparisons have no separate written plan. No protocol was registered. An AI system (Claude) wrote the design and code, ran the analyses and drafted the text.

### Specification space and aggregators

We used the project's engine unchanged apart from one switch added to turn the Hartung-Knapp floor off; it is supplied with the code. For each review it forms up to 36 specifications: outlier handling (all studies, drop the most extreme, drop the two most extreme; the last needs more than four studies), between-study variance estimator (DerSimonian-Laird, restricted maximum likelihood [REML], Paule-Mandel), publication-bias handling (none, or Duval-Tweedie L0 trim-and-fill [18], with the side to be filled taken as the side with more studies above or below the pooled estimate), and interval (Wald, or Hartung-Knapp-Sidik-Jonkman [HKSJ] with the scale factor floored at 1 [19,20] and a t-distribution on k-1 degrees of freedom). Trim-and-fill is skipped where a subset has fewer than three studies. Pooling is on the log scale for ratio measures.

We compared ten rules, all computed from the same specifications. "Robust" means the 95% interval excludes zero (or, for the three counting rules, the stated share of specifications is significant).

1. Reference specification, REML with a Wald interval, all studies, no trim-and-fill (the usual default in review software).
2. The same with the floored HKSJ interval.
3. Median specification: the median of the lower and of the upper limits.
4. At least 50% of specifications significant.
5. At least 95% of specifications significant (the project's "concordance" rule).
6. Any specification significant, without adjustment; and 7. any specification significant at a Bonferroni level (95% intervals widened to 1 - 0.05/36).
8. Inverse-variance pool of the specification estimates with a Wald interval (the project's "naive" rule).
9. Single-dataset meta-analysis of Bartoš and colleagues, common-effect form with equal weights [15]: the pooled estimate is the inverse-variance mean of the specification estimates, with variance K / sum(1/v_s). We did not implement their random-effects version.
10. The mixture interval (called "weighted likelihood" by the project): an equal-weight mixture of the 36 scaled-t distributions centred on the specification estimates, with the 2.5th and 97.5th percentiles of the mixture as the limits. Its variance is the mean within-specification variance (inflated by df/(df-2) when the degrees of freedom exceed 2) plus the between-specification variance; every component, including those built on Wald intervals, is a t distribution on k-1 degrees of freedom, and half the components carry floored Hartung-Knapp variances. It is not a weighted likelihood: a weighted likelihood multiplies the likelihoods raised to weights, and with equal weights gives rule 9 [15]. Rule 10 averages the distributions (a linear pool), and its limits are not those of [15].

Rules 3 to 7 are what a reader of a specification curve might do: take a central value, count significant results, or ask whether any is significant [2]. Cochrane guidance describes sensitivity analysis as repeating the primary analysis with alternative decisions and comparing the results informally, with a summary table suggested for reporting; the chapter describes no pooling of them [21]; rule 1 or 2 plus a table is therefore the closest Cochrane practice.

### Data

The corpus was Pairwise70, study-level data from 595 Cochrane review files [OWNER TO CONFIRM: how and when the files were obtained, and the terms of use]. Two inputs were used.

*Shipped inputs (A1).* The project's loader was run on all files. For each review it takes the analysis with the most studies, preferring analyses with any event counts above zero; it chooses the scale from the sign of the means when event counts are absent; it keeps studies with a stored estimate and confidence interval and computes the standard error from the interval. It has no rule for publication version or for whether a pooled estimate is shown.

*Corrected inputs (A2).* We used a second loader, written and corrected in related work by the same author (supplied with the code), which groups by comparison and analysis number and decides the data type from the values held, not from which cells are filled. Study effects were recomputed from the raw cells and matched to the stored estimates to identify the effect measure (risk ratio, odds ratio, Peto odds ratio, risk difference, mean difference, standardised mean difference, or generic inverse-variance ratio or difference). An analysis was eligible if it was in the latest publication version of its review, showed one overall pooled estimate (stored weights summing to 99% to 101%), had no observed-minus-expected data, had its measure recovered (match share at least 0.9), and had at least three estimable studies. Rows marked as subgroup-only were dropped. The primary analysis of a review was the eligible analysis with the most studies (ties: lowest comparison, then analysis number). This differs from the shipped rule and is arbitrary; we also ran (A3) a seeded random sample of 1,500 of the 6,463 eligible analyses (running all was not feasible with the computing available; the sample is 23% of eligible analyses, comes from 345 reviews, and reviews with many eligible analyses contribute more, so A3 percentages describe analyses, not reviews), and (A4) the primary analyses with the HKSJ floor removed.

Percentages are over reviews (A1, A2, A4) or analyses (A3). Intervals for percentages come from resampling reviews (2,000 resamples, seed 20261209).

### Simulation

Following ADEMP [17]:

*Aims.* To find when the choice of aggregator changes coverage of the true mean and the rate at which a null effect is called robust, and when it does not.

*Data-generating mechanisms.* Number of studies k of 3, 5, 10, 20 or 40; within-study variances exp(N(log 0.05, 0.6²)); true study effects N(μ, τ²) with τ² of 0, 0.02 or 0.10 and μ of 0 or 0.2; observed effects N(θᵢ, vᵢ). Three scenarios: S1 clean; S2 contamination, in which each study with probability 0.1 has 3 × sqrt(vᵢ + τ²) added; S3 selective reporting, in which a study with a one-sided p above 0.025 favouring a positive effect is kept with probability 0.4. In S2 and S3 the target remains μ, so every method is expected to be biased and the question is only whether any aggregator helps. Ninety scenarios in all.

*Estimand.* μ, the mean of the true effects before any selection.

*Methods.* Nine of the ten rules were simulated, all built from the same specification grid: rules 1, 2, 3, 8, 9 and 10 (intervals) and rules 4, 5 and 6 (decisions). Rule 7 (any specification significant at the Bonferroni level) was applied to the corpus only, because it needs a second grid at the adjusted level.

*Post hoc ablation.* After the main run and after review we asked whether the mixture's closeness to the reference HKSJ interval comes from mixing or from the t distribution and Hartung-Knapp floor in its components. Using the same generator and seeds as the main run, which was not changed, we computed, for the first 500 replications of ten scenarios (clean, true mean 0, τ² of 0, 0.02 and 0.10 with 5, 10 and 20 studies; contamination, τ² 0.02, 40 studies), the coverage of the mixture of all specifications, of the floored Hartung-Knapp specifications only, of the Wald specifications only, of all specifications with normal instead of t components, and of the single reference HKSJ and Wald analyses. This is exploratory and was not part of the design.

*Further post hoc checks (added after review).* Four checks were added after the main run and after an independent review, and are exploratory. (i) Paired Monte Carlo errors: all 90 scenarios were re-run with the same seeds, the per-replication coverage and exclusion indicators of the mixture and the reference HKSJ interval were kept, and the standard error of their difference was computed from the per-replication differences (the re-run reproduced every stored coverage and exclusion rate exactly). (ii) Floor: for the ablation scenarios (clean, true mean 0 and 0.2, and contamination) the 36 specifications were built with the floor on and off from the same data, to see how often the floor changes the reference HKSJ interval and what it does to coverage and to the rate of excluding zero; with the floor off, replications in which the engine divided by zero were counted and dropped. (iii) Corpus-based variances: because the main simulation draws variances from one log-normal model, we added six blocks (clean and contamination; target I² of 0, 0.5 and 0.75) in which a corpus analysis with 3 to 40 studies was drawn at random and its number of studies and its study variances were used as stored, with 2,000 replications per block and true mean 0; the between-study variance was set from the target I² and the typical within-study variance. (iv) Share of the mixture's variance that comes from the spread between specifications, in the corpus and in the simulation (first 100 replications of each scenario with true mean 0).

*Performance measures.* Coverage of μ by the 95% interval, mean width, and the proportion of runs that exclude zero (an error rate when μ = 0, power when μ = 0.2). Replications: 1,000 when μ = 0 (Monte Carlo standard error of a coverage near 95% about 0.7 percentage points), 500 when μ = 0.2. Seeds: 20261209 plus the scenario index. Software: Python 3.13 (numpy, scipy).

Hypotheses written before running: H1, inverse-variance pooling has coverage far below 95% and an error rate far above 5% in every scenario; H2, the mixture interval has coverage close to the reference HKSJ interval and is not clearly better in the clean scenario; H3, the single-dataset interval has coverage close to the reference Wald interval, so it under-covers with heterogeneity; H4, in S3 all methods under-cover at larger k and no aggregator repairs it.

### Reproducibility box

Everything needed to re-run the simulation parts (numpy, scipy; no study-level data) is in the accompanying folder: the main simulation (`simulate.py`, 90 scenarios, seeds 20261209 + scenario index), the post hoc scripts (`ablation.py`, `paired_se.py`, `floor_sim.py`, `corpus_sim.py`, `between_share.py`, `floor_corpus.py`), `verify_numbers.py` (checks every number in the text against the saved results), a smoke test (`tests/`) and the run order (`README.md`). The corpus parts need study-level Cochrane data that are not redistributed. The SHA-256 of the main simulation script before its run is saved with the results; the post hoc scripts were written afterwards. Output files are named in the supplementary list below.

### Validation against metafor

On 60 corpus analyses chosen at random (seed 20261209) and on the BCG vaccine data (`dat.bcg` of metadat), the engine's REML, DerSimonian-Laird and Paule-Mandel estimates and its Wald and HKSJ intervals (with and without the floor) were compared with metafor 5.0.1 under R 4.6.0 [22]. Trim-and-fill (L0 with a REML fit) was compared with `metafor::trimfill`, using the same side. The engine's agreement is stated as a fraction of the interval half-width.

### Literature search

On 23 December 2026 we searched PubMed (title/abstract terms "multiverse" or "specification curve" with "meta-analysis"), Europe PMC preprints (which index medRxiv and other servers incompletely) and the arXiv interface, to find any published use of inverse-variance pooling of the specifications of one meta-analysis. One reviewer (an AI system) screened 31 PubMed records and 12 preprint records, mostly by title; abstracts were read for three records. Queries, counts and PMIDs are in the supplementary search record. The search is limited (single reviewer, three interfaces, no Embase or Scopus) and supports only a statement about what we identified.

### Reference checks

Every reference was resolved by DOI on CrossRef, and on PubMed where indexed. The preprint [15] was checked on arXiv and DataCite. We read the Cochrane Handbook chapter on 9 December 2026.

## Results

### Reproduction of the shipped figures

Running the project's own code on its own loader gave 473 reviews (122 files skipped for fewer than three studies, none failed): 417 (88.2%) called robust by inverse-variance pooling, 158 (33.4%) by the mixture interval, and 259 (54.8%) robust by the first and not by the second. These agree with the project's summary file. (The project's pre-registration template quotes 260 and 157; the difference is the trim-and-fill correction made after that run.) The 473 rows came from 470 distinct reviews: three reviews were counted twice because two publication versions were read.

### The corpus as read by the shipped loader

Of the 419 reviews present in both runs, the two loaders chose an analysis with the same number of studies in 222 (53%); equal study number is a proxy for the same analysis, not proof of it. The loaders also differ in their selection rules, so not all of this difference is error. In 104 reviews the shipped loader used a ratio scale and the corrected loader a difference scale (102 mean differences, standardised mean differences or generic differences; 2 risk differences). In 90 of these the study numbers also differed, so different analyses had been selected; among the 222 reviews with equal study number, 14 (6%) differed in scale. Where the study number was the same, the corrected and shipped verdicts agreed for the mixture interval in 217 of 222 and for inverse-variance pooling in 214 of 222. Table 1 gives all four runs.

**Table 1.** Reviews or analyses called robust, n (%), by rule and input. Rules 1-3 and 8-10 give an interval; "robust" means the 95% interval excludes zero. The third column has 460 reviews because the engine failed with a division by zero in three of the 463 reviews when the floor was off.

| Rule | Shipped loader, 595 files | Corrected inputs, one analysis per review | Corrected, HKSJ without floor | Corrected, random 1,500 analyses |
|---|---|---|---|---|
| Reference specification (REML, Wald) | 213 (45.0) | 245 (52.9) | 245 (53.3) | 681 (45.4) |
| Reference specification (REML, HKSJ with floor) | 168 (35.5) | 196 (42.3) | 221 (48.0) | 461 (30.7) |
| Median of specification limits | 191 (40.4) | 221 (47.7) | 234 (50.9) | 574 (38.3) |
| >= 50% of specifications significant | 201 (42.5) | 230 (49.7) | 244 (53.0) | 625 (41.7) |
| >= 95% of specifications significant | 128 (27.1) | 144 (31.1) | 163 (35.4) | 336 (22.4) |
| Any specification significant (unadjusted) | 275 (58.1) | 303 (65.4) | 325 (70.7) | 853 (56.9) |
| Any specification significant (Bonferroni, 36) | 177 (37.4) | 214 (46.2) | 221 (48.0) | 560 (37.3) |
| Inverse-variance pool of specifications | 417 (88.2) | 413 (89.2) | 424 (92.2) | 1,271 (84.7) |
| Single-dataset meta-analysis (equal weights) | 214 (45.2) | 247 (53.3) | 270 (58.7) | 684 (45.6) |
| Mixture interval | 158 (33.4) | 174 (37.6) | 192 (41.7) | 423 (28.2) |
| n | 473 | 463 | 460 | 1,500 |

With corrected inputs there were 463 reviews (median 7 studies; interquartile range 5 to 14; 267 binary, 142 continuous, 54 generic inverse-variance; 290 on a ratio scale). Inverse-variance pooling called 413 (89.2%) robust and the mixture interval 174 (37.6%); 239 reviews (51.6%) were robust by the first and not the second. The conclusion that the naive rule is anti-conservative therefore survives the correction in direction and size.

### Against other rules

The more informative comparison is with the other rules (Table 1, Figure 1). The reference REML Wald analysis called 245 reviews (52.9%) robust; the reference with the floored HKSJ interval 196 (42.3%); the median limits 221 (47.7%); at least half of specifications significant 230 (49.7%); at least 95% significant 144 (31.1%); any specification significant 303 (65.4%), or 214 (46.2%) after a Bonferroni adjustment; the single-dataset meta-analysis 247 (53.3%). The mixture interval, at 37.6%, lay between the 95% rule and the reference HKSJ interval. Inverse-variance pooling stood apart at 89.2%.

Relative to the reference HKSJ interval, the mixture interval disagreed in 32 of 463 reviews (6.9%): 27 were robust under the reference and not under the mixture interval, 5 the other way. Every review judged robust by the mixture interval was also robust under the reference Wald analysis, and every review with at least 95% of specifications significant was robust by the mixture interval (30 reviews were robust by the mixture interval without reaching 95%). Median interval widths, as a multiple of the reference Wald width, were 0.17 for inverse-variance pooling, 0.97 for the single-dataset method and 1.33 for the mixture interval. Naive pooling's verdict differed from the reference HKSJ verdict in 217 reviews, from the reference Wald verdict in 168 and from the 95% rule in 269. So most of the "false robustness" is simply the naive rule disagreeing with every other rule, and the corpus contains no truth against which to say which verdict is correct.

Removing the HKSJ floor (A4; 460 reviews: with the floor off the engine failed with a division by zero in three reviews, which are excluded here; the saved results file has 463 rows, three of them error records) raised every rule that uses HKSJ: reference HKSJ 48.0%, mixture interval 41.7%, naive pooling 92.2%. The random sample of 1,500 analyses (A3, from 345 reviews; percentages are over analyses, and the lower levels may partly reflect that large reviews contribute many analyses) gave similar orderings: naive 84.7%, reference Wald 45.4%, reference HKSJ 30.7%, mixture interval 28.2%.

![Dot plot, one row per rule. Inverse-variance pooling is far to the right at about 89 per cent. Any specification significant is about 65, the reference REML Wald analysis and the single-dataset method about 53, at least half of specifications significant about 50, the median limits about 48, Bonferroni any about 46, the reference with a Hartung-Knapp interval about 42, the mixture interval about 38, and at least 95 per cent of specifications significant about 31. Shipped-loader values lie a few points to the left of the corrected values except for inverse-variance pooling, where they coincide.](figures/fig1_corpus_rules.png)

**Figure 1.** Percentage of Cochrane reviews called robust by each of ten rules, with corrected inputs (blue circles, 95% intervals from resampling reviews, n = 463) and with the shipped loader (orange open diamonds, n = 473).

### Agreement with metafor

Table 2 shows the engine against metafor. DerSimonian-Laird agreed to about 1e-14. REML and Paule-Mandel agreed to within 0.5% and 0.2% of the half-width at worst (REML's fixed-point iteration stops short of full convergence; metafor's Paule-Mandel tolerance is looser than the engine's). The number of imputed studies in trim-and-fill agreed in 56 of 60 sets, and the filled estimates differed by up to 0.075 where they did not. In six sets the relative difference in tau2 was 100% because the engine returned zero where metafor returned a value below 0.00001; the differences in estimates and limits in these sets were within the largest values just given. These differences would change a "robust" verdict only for intervals whose limit lies within about 0.5% of the half-width of zero.

**Table 2.** Engine against metafor 5.0.1 (R 4.6.0) on 60 random corpus analyses and dat.bcg (61 sets): largest absolute difference in the estimate and interval limits, as a fraction of the interval half-width (tau2: relative difference, or absolute where metafor gives about zero). Trim-and-fill (L0, REML; 60 sets, one set not fitted by metafor): number of imputed studies equal in 56 of 60 sets (37 with at least one imputed); largest difference in the filled estimate 0.075.

| tau2 estimator | Sets | tau2 | Estimate | Wald limits | HKSJ limits (no floor) | HKSJ limits (floor) |
|---|---|---|---|---|---|---|
| DL | 61 | 3.7e-13 | 1.1e-14 | 1.7e-14 | 2.3e-14 | 2.3e-14 |
| REML | 61 | 1 | 0.00025 | 0.003 | 0.0046 | 0.0046 |
| PM | 61 | 0.074 | 0.00096 | 0.0018 | 0.00098 | 0.00098 |

### Simulation

**Clean scenario (Table 3, Figure 2).** All figures in this paragraph are for true mean 0 unless stated. Inverse-variance pooling covered the true mean in 18% to 46% of runs (the 15 clean scenarios with true mean 0, mean 26%) and called a null effect robust in 54% to 82%, as hypothesised (H1). The mixture interval covered 94% to 100% (mean 97.3%); the reference HKSJ interval 93.5% to 100% (mean 97.2%); the largest difference between them in any clean scenario with true mean 0 was 1.9 percentage points, and 2.6 with true mean 0.2 (H2). The mixture interval was wider than the reference Hartung-Knapp interval in 11 of the 15 cells (mean width ratio 1.05, range 0.94 to 1.24), so its coverage is at least in part the result of being slightly wider. The reference Wald interval averaged 93.5% and fell to 85% at k = 3 with τ² = 0.10; the single-dataset method averaged 90.6% and fell to 78% at k = 5 with τ² = 0.10 (H3). Both HKSJ-based intervals were conservative at small k (coverage near 100% at k = 3). When μ = 0, the mixture and reference HKSJ intervals called the effect robust in at most 5.9% and 6.5% of runs. Requiring 95% of specifications to be significant gave at most 3.0%, and "any specification significant" 8% to 44%. The price of conservatism is power: with k = 10 and τ² = 0.02 and μ = 0.2, the mixture interval excluded zero in 55.8%, the reference HKSJ interval in 58.6%, reference Wald in 70.4%, and inverse-variance pooling in 98.8%. These power figures come from 500 replications, so each has a Monte Carlo standard error of about 2.2 points; the paired standard error of the 2.8-point difference between the mixture and the reference HKSJ interval is 1.4 points (Table 6), so that difference is not clearly different from zero.

**Table 3.** Coverage (%) of the true mean by a nominal 95% interval, clean scenario (S1), true mean 0, 1,000 replications per row (Monte Carlo SE about 0.7 points at 95%). Last column: mean width of the mixture interval divided by that of the reference-HKSJ interval.

| tau2 | k | Ref Wald | Ref HKSJ | Median limits | Single-dataset | Mixture interval | IV pool | Width mixture/HKSJ |
|---|---|---|---|---|---|---|---|---|
| 0 | 3 | 96.5 | 100.0 | 99.4 | 95.8 | 100.0 | 46.3 | 0.94 |
| 0 | 5 | 96.8 | 99.6 | 98.7 | 96.2 | 99.8 | 26.1 | 1.24 |
| 0 | 10 | 96.2 | 98.1 | 97.0 | 95.2 | 98.5 | 25.8 | 1.06 |
| 0 | 20 | 95.3 | 97.0 | 94.4 | 93.8 | 97.4 | 24.4 | 1.06 |
| 0 | 40 | 96.9 | 97.3 | 95.2 | 94.5 | 97.0 | 24.0 | 1.07 |
| 0.02 | 3 | 92.7 | 100.0 | 97.7 | 91.6 | 100.0 | 38.8 | 0.95 |
| 0.02 | 5 | 93.4 | 98.1 | 96.3 | 91.1 | 99.4 | 23.1 | 1.18 |
| 0.02 | 10 | 93.4 | 96.9 | 92.3 | 89.5 | 96.6 | 22.2 | 1.03 |
| 0.02 | 20 | 94.7 | 96.6 | 92.3 | 91.5 | 95.9 | 21.4 | 1.03 |
| 0.02 | 40 | 95.1 | 95.8 | 92.6 | 92.1 | 96.2 | 23.5 | 1.08 |
| 0.1 | 3 | 85.1 | 98.8 | 92.8 | 83.8 | 97.8 | 38.3 | 0.97 |
| 0.1 | 5 | 87.9 | 95.1 | 89.7 | 78.4 | 97.0 | 17.8 | 1.08 |
| 0.1 | 10 | 92.7 | 95.5 | 89.3 | 85.4 | 94.5 | 20.4 | 0.98 |
| 0.1 | 20 | 93.8 | 95.1 | 90.9 | 89.4 | 94.1 | 23.2 | 1.02 |
| 0.1 | 40 | 92.5 | 93.5 | 91.6 | 90.9 | 94.6 | 21.1 | 1.10 |

**Outliers and selective reporting (Table 4, Figures 3 and 4).** With true mean 0 and contamination (S2) the mixture interval gained 1.4 percentage points of coverage over the reference HKSJ interval on average (at most 4.8), and with selective reporting (S3) it gained nothing on average (mean difference -0.5; at most 3.5 in either direction). With true mean 0.2 the mean differences were 1.1 (S2) and 0.8 (S3) points; the largest single difference was 10.6 points (S3, 40 studies, variance 0.10), where both intervals covered under 60% (56% against 45%). In both, coverage generally fell as k rose (under selective reporting with no between-study variance and a true mean of 0, the reference Hartung-Knapp and mixture intervals stayed close to 95%): with 40 studies and τ² = 0.02 the mixture interval covered 81% (S2) and 84% (S3), against 76% and 86% for the reference HKSJ interval. Where coverage fell, no rule in the grid restored it, as hypothesised for selective reporting (H4); we extended the statement to contamination after the run and did not isolate the effect of the trim-and-fill and outlier-dropping dimensions. The rate of calling a null effect robust rose with k in both scenarios, to 23% (S2) and 34% (S3) for the mixture interval at its worst; the 95% rule was better (at most 13% and 22%).

**Table 4.** Scenarios at between-study variance 0.02. Coverage of the true mean when it is 0; percentage called robust when the true mean is 0 (error rate) and 0.2 (power; 500 replications). The target in the selective-reporting scenario is the mean before selection. Monte Carlo SE of a power figure near 55% with 500 replications is about 2.2 points, so differences of a few points in the last column are within noise.

| Scenario | k | Rule | Coverage, mean 0 (%) | Robust, mean 0 (%) | Robust, mean 0.2 (%) |
|---|---|---|---|---|---|
| Clean | 10 | Reference specification (REML, Wald) | 93.4 | 6.6 | 70.4 |
| Clean | 10 | Reference specification (REML, HKSJ with floor) | 96.9 | 3.1 | 58.6 |
| Clean | 10 | Median of specification limits | 92.3 | 7.7 | 67.0 |
| Clean | 10 | Single-dataset meta-analysis (equal weights) | 89.5 | 10.5 | 70.6 |
| Clean | 10 | Mixture interval | 96.6 | 3.4 | 55.8 |
| Clean | 10 | Inverse-variance pool of specifications | 22.2 | 77.8 | 98.8 |
| Clean | 10 | >= 50% of specifications significant | - | 8.8 | 68.0 |
| Clean | 10 | >= 95% of specifications significant | - | 1.3 | 43.6 |
| Clean | 10 | Any specification significant (unadjusted) | - | 29.1 | 86.6 |
| Clean | 40 | Reference specification (REML, Wald) | 95.1 | 4.9 | 99.8 |
| Clean | 40 | Reference specification (REML, HKSJ with floor) | 95.8 | 4.2 | 99.8 |
| Clean | 40 | Median of specification limits | 92.6 | 7.4 | 99.8 |
| Clean | 40 | Single-dataset meta-analysis (equal weights) | 92.1 | 7.9 | 99.8 |
| Clean | 40 | Mixture interval | 96.2 | 3.8 | 97.8 |
| Clean | 40 | Inverse-variance pool of specifications | 23.5 | 76.5 | 100.0 |
| Clean | 40 | >= 50% of specifications significant | - | 9.4 | 100.0 |
| Clean | 40 | >= 95% of specifications significant | - | 1.6 | 95.0 |
| Clean | 40 | Any specification significant (unadjusted) | - | 28.4 | 100.0 |
| Outliers | 10 | Reference specification (REML, Wald) | 89.9 | 10.1 | 76.8 |
| Outliers | 10 | Reference specification (REML, HKSJ with floor) | 95.2 | 4.8 | 63.8 |
| Outliers | 10 | Median of specification limits | 91.4 | 8.6 | 72.4 |
| Outliers | 10 | Single-dataset meta-analysis (equal weights) | 87.9 | 12.1 | 77.4 |
| Outliers | 10 | Mixture interval | 95.9 | 4.1 | 62.8 |
| Outliers | 10 | Inverse-variance pool of specifications | 18.0 | 82.0 | 97.6 |
| Outliers | 10 | >= 50% of specifications significant | - | 9.5 | 74.0 |
| Outliers | 10 | >= 95% of specifications significant | - | 2.2 | 45.4 |
| Outliers | 10 | Any specification significant (unadjusted) | - | 37.8 | 90.0 |
| Outliers | 40 | Reference specification (REML, Wald) | 72.1 | 27.9 | 100.0 |
| Outliers | 40 | Reference specification (REML, HKSJ with floor) | 76.1 | 23.9 | 100.0 |
| Outliers | 40 | Median of specification limits | 71.5 | 28.5 | 100.0 |
| Outliers | 40 | Single-dataset meta-analysis (equal weights) | 67.8 | 32.2 | 100.0 |
| Outliers | 40 | Mixture interval | 80.9 | 19.1 | 99.4 |
| Outliers | 40 | Inverse-variance pool of specifications | 9.7 | 90.3 | 100.0 |
| Outliers | 40 | >= 50% of specifications significant | - | 35.2 | 100.0 |
| Outliers | 40 | >= 95% of specifications significant | - | 10.1 | 97.8 |
| Outliers | 40 | Any specification significant (unadjusted) | - | 74.3 | 100.0 |
| Selective reporting | 10 | Reference specification (REML, Wald) | 91.5 | 8.5 | 86.4 |
| Selective reporting | 10 | Reference specification (REML, HKSJ with floor) | 95.7 | 4.3 | 78.2 |
| Selective reporting | 10 | Median of specification limits | 90.2 | 9.8 | 87.2 |
| Selective reporting | 10 | Single-dataset meta-analysis (equal weights) | 87.1 | 12.9 | 89.8 |
| Selective reporting | 10 | Mixture interval | 95.7 | 4.3 | 80.2 |
| Selective reporting | 10 | Inverse-variance pool of specifications | 19.8 | 80.2 | 99.2 |
| Selective reporting | 10 | >= 50% of specifications significant | - | 11.3 | 88.2 |
| Selective reporting | 10 | >= 95% of specifications significant | - | 2.3 | 67.2 |
| Selective reporting | 10 | Any specification significant (unadjusted) | - | 33.6 | 95.0 |
| Selective reporting | 40 | Reference specification (REML, Wald) | 84.2 | 15.8 | 100.0 |
| Selective reporting | 40 | Reference specification (REML, HKSJ with floor) | 86.4 | 13.6 | 100.0 |
| Selective reporting | 40 | Median of specification limits | 78.1 | 21.9 | 100.0 |
| Selective reporting | 40 | Single-dataset meta-analysis (equal weights) | 77.2 | 22.8 | 100.0 |
| Selective reporting | 40 | Mixture interval | 83.6 | 16.4 | 100.0 |
| Selective reporting | 40 | Inverse-variance pool of specifications | 14.1 | 85.9 | 100.0 |
| Selective reporting | 40 | >= 50% of specifications significant | - | 24.7 | 100.0 |
| Selective reporting | 40 | >= 95% of specifications significant | - | 8.6 | 99.6 |
| Selective reporting | 40 | Any specification significant (unadjusted) | - | 45.8 | 100.0 |


**Post hoc ablation (Table 5).** The mixture of Wald specifications only (t components, no floor) covered the true mean almost exactly as often as the mixture of all specifications and as the mixture of floored Hartung-Knapp specifications only (differences of 0.4 points or less in the nine clean scenarios and 0.8 points under contamination, against a Monte Carlo SE of about 1 point), so the floor is not what gives the mixture its coverage (its effect on verdicts is reported separately, Table 7). Replacing the t components by normal ones lowered coverage to about that of the single Wald analysis in clean scenarios (for example 89.0% against 88.6% at 5 studies with τ² of 0.10, and 94.6% against 93.6% with τ² of 0.02), so the t distribution is what matters there. Mixing itself made the interval wider than one floored HKSJ analysis at small k (mean width 0.74 against 0.60 at 5 studies with no heterogeneity). With contamination at 40 studies, every mixture variant covered 78% to 80% against 74.6% for the single floored HKSJ analysis and 71.0% for the single Wald analysis, including the mixture with normal components (78.4%), so there the gain came from mixing in the specifications that drop outliers. These are ten scenarios, 500 replications each, run after the main design.

**Table 5.** Post hoc ablation, true mean 0, 500 replications per row (the first 500 replications of the main run's data sets; Monte Carlo SE about 1 point at 95%, 1.8 points at 80%). Coverage (%) of the true mean. Mixture of all specifications (t components); mixture of the floored Hartung-Knapp specifications only; mixture of the Wald specifications only (t components); mixture of all specifications with normal components; one analysis with a floored Hartung-Knapp interval; one analysis with a Wald interval.

| Scenario | tau2 | k | Mixture, all | Mixture, HKSJ only | Mixture, Wald only | Mixture, normal components | Ref HKSJ (one analysis) | Ref Wald (one analysis) |
|---|---|---|---|---|---|---|---|---|
| S1 | 0 | 5 | 99.8 | 99.8 | 99.8 | 97.0 | 99.4 | 97.0 |
| S1 | 0 | 10 | 99.2 | 99.2 | 99.2 | 97.0 | 99.0 | 97.4 |
| S1 | 0 | 20 | 97.8 | 97.8 | 97.8 | 95.8 | 97.6 | 95.6 |
| S1 | 0.02 | 5 | 99.6 | 99.6 | 99.6 | 94.6 | 98.0 | 93.6 |
| S1 | 0.02 | 10 | 96.8 | 96.8 | 96.8 | 93.4 | 97.0 | 93.2 |
| S1 | 0.02 | 20 | 96.4 | 96.4 | 96.4 | 95.2 | 97.2 | 95.0 |
| S1 | 0.1 | 5 | 97.4 | 97.6 | 97.4 | 89.0 | 95.4 | 88.6 |
| S1 | 0.1 | 10 | 95.0 | 95.0 | 94.6 | 92.8 | 95.6 | 93.0 |
| S1 | 0.1 | 20 | 92.8 | 93.0 | 92.8 | 92.0 | 93.8 | 93.0 |
| S2 | 0.02 | 40 | 79.4 | 79.8 | 78.6 | 78.4 | 74.6 | 71.0 |

**Paired Monte Carlo errors (Table 6).** The marginal standard errors above do not apply to differences between two rules computed on the same data sets, so we re-ran all 90 scenarios and kept the per-replication results (the re-run reproduced every stored rate). In the 15 clean scenarios with true mean 0 the paired SE of the coverage difference between the mixture and the reference HKSJ interval was 0 to 0.66 points. The largest difference, 1.9 points (τ² = 0.10, 5 studies; SE 0.48), is about four paired SEs from zero: small but not noise. Over all 90 scenarios the coverage difference exceeded 1.96 paired SEs in 40 (the mixture higher in 22 and lower in 18), so the mixture is not statistically the same as the reference HKSJ interval in many cells, only close to it. The largest coverage difference was 10.6 points (SE 2.0; selective reporting, 40 studies, τ² = 0.10, true mean 0.2). For the rate of excluding zero with a true mean of 0.2, the mixture was lower than the reference HKSJ interval in 28 of 45 scenarios (by more than 1.96 paired SEs in 17), by 15.0 points (SE 1.6) at 5 studies with no heterogeneity and 8.2 points (SE 1.3) at 5 studies with τ² = 0.02 in the clean scenario.

**Table 6.** Paired Monte Carlo error for the difference in coverage between the mixture interval and the reference HKSJ interval, clean scenario, true mean 0, 1,000 replications (post hoc; the same data sets as Table 3). Difference = mixture minus reference HKSJ, in percentage points; SE = standard deviation of the per-replication difference divided by the square root of the number of replications. All 90 cells are in the supplementary file.

| tau2 | k | Mixture coverage (%) | Ref HKSJ coverage (%) | Difference (points) | Paired SE (points) |
|---|---|---|---|---|---|
| 0 | 3 | 100.0 | 100.0 | +0.0 | 0.00 |
| 0 | 5 | 99.8 | 99.6 | +0.2 | 0.20 |
| 0 | 10 | 98.5 | 98.1 | +0.4 | 0.32 |
| 0 | 20 | 97.4 | 97.0 | +0.4 | 0.45 |
| 0 | 40 | 97.0 | 97.3 | -0.3 | 0.46 |
| 0.02 | 3 | 100.0 | 100.0 | +0.0 | 0.00 |
| 0.02 | 5 | 99.4 | 98.1 | +1.3 | 0.39 |
| 0.02 | 10 | 96.6 | 96.9 | -0.3 | 0.46 |
| 0.02 | 20 | 95.9 | 96.6 | -0.7 | 0.44 |
| 0.02 | 40 | 96.2 | 95.8 | +0.4 | 0.55 |
| 0.1 | 3 | 97.8 | 98.8 | -1.0 | 0.31 |
| 0.1 | 5 | 97.0 | 95.1 | +1.9 | 0.48 |
| 0.1 | 10 | 94.5 | 95.5 | -1.0 | 0.49 |
| 0.1 | 20 | 94.1 | 95.1 | -1.0 | 0.57 |
| 0.1 | 40 | 94.6 | 93.5 | +1.1 | 0.66 |

**Hartung-Knapp floor (Table 7).** Table 1 shows the floor changing corpus verdicts, whereas the ablation concerns coverage, so we built the specifications with the floor on and off from the same simulated data. In the 18 clean scenarios the floor changed the reference HKSJ interval in 53% to 78% of replications (30% in the contamination scenario), similar to the corpus, where it changed the reference interval in 276 of 460 reviews (60%); switching it off moved 25 reference-HKSJ verdicts and 18 mixture verdicts to "robust" and none the other way (the 460 reviews with a result in both runs; on these the floor-on counts are 196 and 174). In simulation, switching the floor off lowered the coverage of the reference HKSJ interval by up to 5.0 points (98.0% to 93.0%, 5 studies, τ² = 0.02) and that of the mixture by at most 1.8 points. It raised the rate of excluding zero for the reference HKSJ interval by up to 16.4 points and for the mixture by up to 13.0 points, both when the true mean was 0.2 (for example from 22.0% to 38.4% for the reference interval and from 7.0% to 20.0% for the mixture, 5 studies, τ² = 0). The two results are therefore compatible: the floor changes verdicts and power for both the single HKSJ analysis and the mixture, mostly through the single analysis's interval, while the mixture's coverage in clean data owes little to it (ablation).

**Table 7.** Simulated effect of the Hartung-Knapp floor (post hoc), 500 replications per row (the first 500 replications of the main run's data sets). Each pair is floor on / floor off. "Floor binds" is the percentage of replications in which switching the floor off changed the reference HKSJ interval. Coverage of the true mean and percentage excluding zero (an error rate when the true mean is 0, power when it is 0.2), for the reference HKSJ analysis and for the mixture of all specifications.

| Scenario | True mean | tau2 | k | Floor binds (%) | Ref HKSJ coverage | Mixture coverage | Ref HKSJ excludes 0 | Mixture excludes 0 |
|---|---|---|---|---|---|---|---|---|
| S1 | 0 | 0 | 5 | 76 | 99.4 / 95.2 | 99.8 / 99.8 | 0.6 / 4.8 | 0.2 / 0.2 |
| S1 | 0 | 0 | 10 | 72 | 99.0 / 97.0 | 99.2 / 98.2 | 1.0 / 3.0 | 0.8 / 1.8 |
| S1 | 0 | 0 | 20 | 72 | 97.6 / 95.4 | 97.8 / 96.0 | 2.4 / 4.6 | 2.2 / 4.0 |
| S1 | 0 | 0.02 | 5 | 72 | 98.0 / 93.0 | 99.6 / 98.8 | 2.0 / 7.0 | 0.4 / 1.2 |
| S1 | 0 | 0.02 | 10 | 64 | 97.0 / 93.2 | 96.8 / 95.8 | 3.0 / 6.8 | 3.2 / 4.2 |
| S1 | 0 | 0.02 | 20 | 57 | 97.2 / 96.6 | 96.4 / 96.0 | 2.8 / 3.4 | 3.6 / 4.0 |
| S1 | 0 | 0.1 | 5 | 62 | 95.4 / 93.6 | 97.4 / 96.2 | 4.6 / 6.4 | 2.6 / 3.8 |
| S1 | 0 | 0.1 | 10 | 57 | 95.6 / 95.6 | 95.0 / 94.4 | 4.4 / 4.4 | 5.0 / 5.6 |
| S1 | 0 | 0.1 | 20 | 53 | 93.8 / 93.8 | 92.8 / 92.6 | 6.2 / 6.2 | 7.2 / 7.4 |
| S1 | 0.2 | 0 | 5 | 78 | 100.0 / 95.4 | 100.0 / 99.8 | 22.0 / 38.4 | 7.0 / 20.0 |
| S1 | 0.2 | 0 | 10 | 75 | 98.0 / 94.6 | 98.6 / 96.8 | 69.8 / 77.4 | 66.0 / 72.6 |
| S1 | 0.2 | 0 | 20 | 70 | 96.2 / 94.6 | 96.8 / 95.6 | 96.4 / 96.8 | 95.0 / 95.6 |
| S1 | 0.2 | 0.02 | 5 | 71 | 97.6 / 92.8 | 99.6 / 98.2 | 16.8 / 27.6 | 8.6 / 14.8 |
| S1 | 0.2 | 0.02 | 10 | 63 | 97.2 / 94.8 | 96.4 / 95.6 | 58.6 / 63.2 | 55.8 / 59.4 |
| S1 | 0.2 | 0.02 | 20 | 55 | 96.8 / 95.0 | 97.0 / 95.4 | 90.4 / 90.8 | 89.0 / 89.2 |
| S1 | 0.2 | 0.1 | 5 | 61 | 96.2 / 94.4 | 98.2 / 97.6 | 12.8 / 15.8 | 9.6 / 12.4 |
| S1 | 0.2 | 0.1 | 10 | 56 | 94.2 / 93.8 | 91.6 / 91.0 | 34.4 / 35.4 | 34.8 / 35.6 |
| S1 | 0.2 | 0.1 | 20 | 54 | 95.2 / 94.6 | 94.8 / 94.8 | 59.6 / 60.2 | 56.4 / 56.8 |
| S2 | 0 | 0.02 | 40 | 30 | 74.6 / 74.2 | 79.4 / 79.2 | 25.4 / 25.8 | 20.6 / 20.8 |

**Simulation with corpus sizes and variances (Table 8).** The variance model of the main simulation is not tied to real reviews, so we repeated the clean and contamination scenarios with the numbers of studies and the within-study variances of 447 corpus analyses (the 463 primary analyses less 16 with more than 40 studies; median 7 studies, interquartile range 4.5 to 13), true mean 0, 2,000 replications per block. Inverse-variance pooling covered the true mean in 19% to 31% of runs. In the clean scenario at target I² of 0, 0.5 and 0.75 the mixture interval covered 98.9%, 94.3% and 92.8%, against 98.7%, 94.5% and 94.3% for the reference HKSJ interval; the paired differences were +0.2 (SE 0.17), -0.2 (SE 0.37) and -1.5 (SE 0.43) points. With contamination the two covered 96.2% and 96.0%, 94.5% and 94.8%, and 93.5% and 93.2%. The reference Wald interval covered 86% to 96% and the single-dataset method 77% to 96%. The mixture called a null effect robust in 1.1%, 5.7% and 7.1% of clean runs, and the 95% rule in 0.7%, 2.8% and 3.2%. With corpus-like sizes and variances the mixture therefore again stayed within about 1.5 points of the reference HKSJ interval, with its largest shortfall at high heterogeneity. This block changes only where the numbers of studies and variances come from; the study results are still normal and their variances known.

**Table 8.** Simulation with the number of studies and the within-study variances taken from corpus reviews (post hoc), true mean 0, 2,000 replications per row. Coverage (%) of the true mean; percentage of runs calling the null effect robust for the mixture and for the 95% rule; last column: coverage difference mixture minus reference HKSJ with its paired Monte Carlo SE, in percentage points. I2 is the target between-study share of variance.

| Scenario | I2 | Ref Wald | Ref HKSJ | Single-dataset | Mixture | IV pool | Mixture robust (%) | 95% rule robust (%) | Mixture minus HKSJ (SE) |
|---|---|---|---|---|---|---|---|---|---|
| Clean | 0 | 96.2 | 98.7 | 96.0 | 98.9 | 30.8 | 1.1 | 0.7 | +0.2 (0.17) |
| Clean | 0.5 | 88.2 | 94.5 | 80.5 | 94.3 | 20.0 | 5.7 | 2.8 | -0.2 (0.37) |
| Clean | 0.75 | 85.9 | 94.3 | 76.8 | 92.8 | 20.8 | 7.1 | 3.2 | -1.5 (0.43) |
| Outliers | 0 | 90.1 | 96.0 | 91.0 | 96.2 | 25.9 | 3.9 | 1.8 | +0.2 (0.31) |
| Outliers | 0.5 | 87.1 | 94.8 | 81.6 | 94.5 | 20.6 | 5.5 | 2.1 | -0.2 (0.37) |
| Outliers | 0.75 | 85.8 | 93.2 | 77.7 | 93.5 | 19.4 | 6.6 | 2.9 | +0.2 (0.42) |

**Spread between specifications.** The mixture's variance is the mean within-specification variance plus the variance of the specification estimates. The between-specification part was a median 9.5% of the total in the 463 corpus analyses (interquartile range 4.1% to 19.9%; 95th percentile 42.7%), above 10% in 223 and above 25% in 87 of them. In the simulation (first 100 replications of each scenario with true mean 0) the median was 8.1% in the clean scenario, 16.3% with contamination and 8.4% with selective reporting.

![Three panels with six lines. Inverse-variance pooling lies between about 0.18 and 0.46 in every panel. The mixture-interval and reference Hartung-Knapp lines are close to each other, near 1.0 at three studies and about 0.94 to 0.97 from ten studies. The reference Wald and single-dataset lines are lower, with the single-dataset line falling to about 0.78 at five studies when the variance is 0.10.](figures/fig2_coverage_clean.png)

**Figure 2.** Coverage of the true mean by nominal 95% intervals in the clean scenario (true mean 0), by number of studies, for three values of the between-study variance. The grey band is plus or minus 1.96 Monte Carlo standard errors around 0.95 (1,000 replications).

![Three panels. In the clean panel all methods except inverse-variance pooling are between 0.9 and 1. In the outlier and selective-reporting panels all lines fall as the number of studies rises; at 40 studies the mixture-interval line is at about 0.81 and 0.84 and the reference Hartung-Knapp line at about 0.76 and 0.86. Inverse-variance pooling stays below 0.4 throughout.](figures/fig3_coverage_scenarios.png)

**Figure 3.** Coverage of the true mean (between-study variance 0.02, true mean 0) in the clean, outlier and selective-reporting scenarios, by number of studies.

![Three panels. Inverse-variance pooling is at 0.6 to 0.9 in all. Any specification significant is at 0.1 to 0.8. The mixture-interval, reference Hartung-Knapp and 95 per cent rules stay near or below 0.05 in the clean panel and rise with the number of studies in the outlier and selective-reporting panels, the 95 per cent rule least.](figures/fig4_type1_scenarios.png)

**Figure 4.** Proportion of runs called robust when the true mean is 0 (between-study variance 0.02), by number of studies and scenario, for the interval rules and the three counting rules. The grey line is 0.05.

## Discussion

Pooling the specifications of one data set by inverse variance is a bad idea, and our simulation confirms it as strongly as the shipped project did: with a true mean of 0, coverage of 7% to 46% and error rates of 54% to 93%. This was a foregone conclusion: the variance of the pooled estimate is divided by roughly the number of specifications, and the simulation shows the size of the effect, not a new finding. That part of the project's claim stands, and it stands on corrected inputs.

The headline contrast does not carry the weight it appears to. First, the naive rule is not, as far as we could find, a rule that anyone uses to summarise specifications of a meta-analysis. Cochrane guidance compares sensitivity analyses informally, in a table [21]. Specification curve analysis displays the specifications and uses resampling for joint inference [2]. The naive pool is a comparator in the many-analyst literature, where it is the standard meta-analysis of teams' estimates that Bartoš and colleagues criticise [15]; in the search described in Methods (23 December 2026) we did not identify a published use of it for specifications within a meta-analysis; absence from that limited search is not evidence that none exists. Second, among the other rules the verdicts range from 31% to 65% robust, and the mixture verdict sits inside that range, close to a reference analysis with a conservative interval. The 55% (here 51.6%) of "false robustness" measures disagreement with the least defensible rule and is not a rate of wrong conclusions: the corpus has no known truth.

Third, the simulation shows why. In the grid used here the specifications differ in how the study results are weighted, and in whether one or two extreme studies are dropped or filled studies added, so their estimates and variances are almost the same. A mixture of them is close to the interval of one of them, widened by the between-specification spread, which is usually small (a median 9.5% of the mixture's variance in the corpus) but not always: it exceeded a quarter of the variance in 87 of 463 analyses, and there the mixture owes much of its width to disagreement among specifications. The mixture interval's coverage in clean data is therefore about that of the reference HKSJ interval (largest gap 1.9 points). Its advantage over the single-dataset interval and over the reference Wald interval in clean data comes from the t distribution in its components rather than from mixing, and not mainly from the floor, although the floor does change verdicts (it bound in 60% of corpus reviews and in most clean simulated data sets, Table 7): in the post hoc ablation, a mixture of Wald specifications only covered as often as the full mixture, and a mixture with normal components covered about as often as one Wald analysis (Table 5). Under contamination the picture differed: there the gain came from mixing in the specifications that drop outliers. The ablation covered ten scenarios. With contamination it gained a little; with selective reporting it gained nothing, and with between-study variance above zero every method under-covered at 40 studies. A reader who wants a defensible single interval from this kind of grid can get nearly the same from one analysis with an HKSJ interval. The "95% of specifications significant" rule is more cautious still (null effect called robust in at most 3.0% of clean scenarios), with less power (43.6% against 55.8% at 10 studies and variance 0.02).

These results are limited to a particular kind of specification space: choices of estimator, interval method, outlier rule and trim-and-fill on one set of study results. Multiverses in which specifications change the data, the covariates or the estimand differ much more across specifications; the mixture's between-specification term would then matter far more, and our simulation says nothing about that case. Bartoš and colleagues developed their weighted-likelihood method for many-analyst data of that kind [15]. The mixture studied here is a different construction, and our results are not a test of their method. The related idea of model averaging has a long history [23-25]; the mixture used here is a simple version, with equal weights.

### What this study does not show

We did not observe the truth for any review, so no verdict is shown to be right or wrong. "Robust" here means only that an interval excludes zero; it says nothing about clinical importance. We did not examine whether any published Cochrane conclusion is wrong. We did not study many-analyst data, covariate multiverses, binary-data simulations with sparse events, or specifications that change the estimand.

### Limitations

The Pairwise70 collection is not a documented sample of the Cochrane Library, and its provenance and terms of use need confirming [OWNER TO CONFIRM]. The choice of one analysis per review is arbitrary and changes the figures (Table 1); the sample of 1,500 analyses in A3 is a deviation from running all. Study data were taken as stored. The simulation uses normal data with known variances, a fixed contamination and selection mechanism, and a log-normal variance model; the corpus-based block replaced that variance model with the numbers of studies and variances of real reviews (3 to 40 studies, 16 larger analyses left out), but kept normal data and known variances; the design was written before the run but after the project's own simulation was known, and no one else has repeated it. The REML iteration in the engine does not fully converge in some analyses, and trim-and-fill disagreed with metafor on the number of imputed studies in 4 of 60 sets. The HKSJ floor, built into the shipped engine, is not Cochrane Handbook practice [21]; results without it are in Table 1. Neither the corpus comparisons nor the simulation design has an external time-stamp, and the ablation was written after the main run. The simulation used 1,000 replications for a true mean of 0 and 500 for 0.2, so power figures carry a Monte Carlo standard error of up to 2.2 points; paired errors for the mixture-minus-reference differences are in Table 6. The post hoc checks (paired errors, floor, corpus-based variances, spread between specifications) were added after review and are exploratory. The preprint on which comparator 9 rests is not peer reviewed as far as we know, and our version is the common-effect form only. All code was written and run by an AI system, and no human has repeated the analysis [OWNER TO CONFIRM]. Items that need a person and cannot be settled by further analysis (class H): author list, funding and ethics wording; provenance and terms of use of the Pairwise70 data and whether study-level data may be shared; a human repetition of part of the analysis; an external time-stamp for the simulation design if one exists; whether the public summary and repository that state 55% false robustness are corrected or withdrawn; the journal's format check; independent handling and outside peer review, because the author is an editor of the journal. We identified no fundamental (class X) limitation; the novelty is modest, since the main simulation result follows largely from how similar the specifications in the grid are.

### Earlier versions of this work

The earlier public version of the project reported 55% false robustness on 473 reviews, a figure that is reproduced here but should not be cited as a rate of wrong conclusions. It also read data with the loader described above. A public E156 summary and repository describe the shipped numbers [OWNER TO CONFIRM: whether either is to be corrected or withdrawn].

## Conclusions

Pooling specifications of one data set by inverse variance gives intervals that are far too narrow and should not be done. In these Cochrane data and simulations the mixture interval behaved much like one conservative analysis, and the large "false robustness" figure compares it with a rule for which our limited search identified no published use in this setting. Authors who summarise a multiverse of analytic choices should report the full set of results and say how any single interval was obtained. These findings apply to specifications that re-analyse one set of study results, not to multiverses that change the data, covariates or estimand.

## Abbreviations

ADEMP, aims, data-generating mechanisms, estimand, methods, performance measures; HKSJ, Hartung-Knapp-Sidik-Jonkman; REML, restricted maximum likelihood.

## Declarations

**Author contributions (CRediT):** Mahmood Ahmad: conceptualization, supervision, writing (review and editing) [OWNER TO CONFIRM; add only roles actually performed].

**Funding:** [OWNER TO CONFIRM: funding, or "No specific funding was received."]

**Competing interests:** The author is an editor of the journal to which this paper is submitted and takes no part in editorial decisions about it; it is to be handled by an independent editor with outside peer review. The author also wrote the software project studied here (Spec-Collapse Atlas) and a related multiverse tool, and is listed as maintainer of the Pairwise70 package [OWNER TO CONFIRM, including any other interests].

**Ethics approval and consent:** The study used aggregate data from published reviews and simulated data. No individual participant data were used; ethics committee approval was not sought [OWNER TO CONFIRM].

**Consent for publication:** Not applicable.

**Data availability:** Results for each analysed review (identifiers and computed statistics: `results/corpus_*.jsonl`) and every simulation scenario (`results/sim_cells.jsonl`) accompany this article. The study-level data come from Cochrane reviews and are not redistributed here; each review can be found through its identifier in the Cochrane Library. [OWNER TO CONFIRM: repository, DOI and licence for the supplementary files, and whether Pairwise70 may be cited or shared.]

**Code availability:** Analysis, simulation, checking and figure code accompany this article (`code/`). The engine is a copy of the shipped project's engine with one added switch. Scripts take the data locations as arguments or environment variables; no study-level data are included. [OWNER TO CONFIRM: public repository and archived DOI.]

**Use of AI:** An AI system (Claude, through Claude Code) wrote the simulation design and code, ran the analyses, searched and checked the literature, and drafted this manuscript. The comparison with metafor was run by the same system; it is a software check, not independent human verification. No human peer review has taken place. AI is not an author. The author is responsible for the content [OWNER TO CONFIRM that they have checked it].

**Acknowledgements:** [OWNER TO CONFIRM, or "None."]

## Supplementary material

`results/corpus_old.jsonl`, `corpus_primary.jsonl`, `corpus_primary_nofloor.jsonl`, `corpus_all.jsonl` (one line per analysis: all rule verdicts and limits); `results/sim_cells.jsonl`; `results/ablation_cells.jsonl`; `results/paired_se_cells.jsonl` and `results/table_paired_se_all.csv` (paired Monte Carlo errors, all 90 scenarios); `results/floor_cells.jsonl`, `results/floor_corpus.json`; `results/corpus_sim_cells.jsonl`, `results/corpus_sim_pool.json`; `results/between_share.json`; `results/literature_search_23dec2026.md` (dated search record); `tests/` (smoke tests that re-run simulation cells and check the stored results); `README.md` (run order); `results/metafor_*.csv`; `results/key_numbers.json`; `code/` (all scripts).

## References

1. Steegen S, Tuerlinckx F, Gelman A, Vanpaemel W. Increasing Transparency Through a Multiverse Analysis. Perspectives on Psychological Science. 2016;11(5):702-712. doi:10.1177/1745691616658637. PMID: 27694465.
2. Simonsohn U, Simmons JP, Nelson LD. Specification curve analysis. Nature Human Behaviour. 2020;4(11):1208-1214. doi:10.1038/s41562-020-0912-z. PMID: 32719546.
3. Patel CJ, Burford B, Ioannidis JPA. Assessment of vibration of effects due to model specification can demonstrate the instability of observational associations. Journal of Clinical Epidemiology. 2015;68(9):1046-1058. doi:10.1016/j.jclinepi.2015.05.029. PMID: 26279400.
4. Palpacuer C, Hammas K, Duprez R, Laviolle B, Ioannidis JPA, Naudet F. Vibration of effects from diverse inclusion/exclusion criteria and analytical choices: 9216 different ways to perform an indirect comparison meta-analysis. BMC Medicine. 2019;17(1):174. doi:10.1186/s12916-019-1409-3. PMID: 31526369.
5. Pietschnig J, Gerdesmann D, Zeiler M, Voracek M. Of differing methods, disputed estimates and discordant interpretations: the meta-analytical multiverse of brain volume and IQ associations. Royal Society Open Science. 2022;9(5):211621. doi:10.1098/rsos.211621. PMID: 35573038.
6. Dürlinger F, Pietschnig J. Meta-analyzing intelligence and religiosity associations: Evidence from the multiverse. PLOS ONE. 2022;17(2):e0262699. doi:10.1371/journal.pone.0262699. PMID: 35148316.
7. Vilsmeier JK, Kossmeier M, Voracek M, Tran US. The fraternal birth-order effect as a statistical artefact: convergent evidence from probability calculus, simulated data, and multiverse meta-analysis. PeerJ. 2023;11:e15623. doi:10.7717/peerj.15623. PMID: 37609443.
8. Silberzahn R, Uhlmann EL, Martin DP, Anselmi P, Aust F, Awtrey E, et al. Many Analysts, One Data Set: Making Transparent How Variations in Analytic Choices Affect Results. Advances in Methods and Practices in Psychological Science. 2018;1(3):337-356. doi:10.1177/2515245917747646.
9. Botvinik-Nezer R, Holzmeister F, Camerer CF, Dreber A, Huber J, Johannesson M, et al. Variability in the analysis of a single neuroimaging dataset by many teams. Nature. 2020;582(7810):84-88. doi:10.1038/s41586-020-2314-9. PMID: 32483374.
10. Hoffmann S, Schönbrodt F, Elsas R, Wilson R, Strasser U, Boulesteix AL. The multiplicity of analysis strategies jeopardizes replicability: lessons learned across disciplines. Royal Society Open Science. 2021;8(4):201925. doi:10.1098/rsos.201925. PMID: 33996122.
11. Wagenmakers EJ, Sarafoglou A, Aczel B. One statistical analysis must not rule them all. Nature. 2022;605(7910):423-425. doi:10.1038/d41586-022-01332-8. PMID: 35581494.
12. Aczel B, Szaszi B, Nilsonne G, van den Akker OR, Albers CJ, van Assen MA, et al. Consensus-based guidance for conducting and reporting multi-analyst studies. eLife. 2021;10:e72185. doi:10.7554/eLife.72185. PMID: 34751133.
13. Del Giudice M, Gangestad SW. A Traveler’s Guide to the Multiverse: Promises, Pitfalls, and a Framework for the Evaluation of Analytic Decisions. Advances in Methods and Practices in Psychological Science. 2021;4(1):2515245920954925. doi:10.1177/2515245920954925.
14. Girardi P, Vesely A, Lakens D, Altoè G, Pastore M, Calcagnì A, et al. Post-selection Inference in Multiverse Analysis (PIMA): An Inferential Framework Based on the Sign Flipping Score Test. Psychometrika. 2024;89(2):542-568. doi:10.1007/s11336-024-09973-6. PMID: 38664342.
15. Bartoš F, Hoogeveen S, Sarafoglou A, Pawel S. Single-dataset meta-analysis for many-analysts and multiverse studies. arXiv preprint (not peer reviewed). 2025. doi:10.48550/arXiv.2511.17064. Resolved on arXiv and DataCite, 9 December 2026.
16. Lefort-Besnard J, Nichols TE, Maumet C. Statistical inference for same data meta-analysis in neuroimaging multiverse analyzes. Imaging Neuroscience. 2025;3:imag_a_00513. doi:10.1162/imag_a_00513. PMID: 40800982.
17. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Statistics in Medicine. 2019;38(11):2074-2102. doi:10.1002/sim.8086. PMID: 30652356.
18. Duval S, Tweedie R. Trim and Fill: A Simple Funnel‐Plot–Based Method of Testing and Adjusting for Publication Bias in Meta‐Analysis. Biometrics. 2000;56(2):455-463. doi:10.1111/j.0006-341X.2000.00455.x. PMID: 10877304.
19. Röver C, Knapp G, Friede T. Hartung-Knapp-Sidik-Jonkman approach and its modification for random-effects meta-analysis with few studies. BMC Medical Research Methodology. 2015;15(1):99. doi:10.1186/s12874-015-0091-1. PMID: 26573817.
20. Knapp G, Hartung J. Improved tests for a random effects meta‐regression with a single covariate. Statistics in Medicine. 2003;22(17):2693-2710. doi:10.1002/sim.1482. PMID: 12939780.
21. Deeks JJ, Higgins JPT, Altman DG, McKenzie JE, Veroniki AA, Simmonds M, on behalf of the Cochrane Statistical Methods Group. Chapter 10: Analysing data and undertaking meta-analyses. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, et al., editors. Cochrane Handbook for Systematic Reviews of Interventions, version 6.5.1 (version as stated on the page). Cochrane. Available from: https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-10 (accessed 9 December 2026; section 10.14).
22. Viechtbauer W. Conducting Meta-Analyses in R with the metafor Package. Journal of Statistical Software. 2010;36(3). doi:10.18637/jss.v036.i03.
23. Buckland ST, Burnham KP, Augustin NH. Model Selection: An Integral Part of Inference. Biometrics. 1997;53(2):603. doi:10.2307/2533961.
24. Hjort NL, Claeskens G. Frequentist Model Average Estimators. Journal of the American Statistical Association. 2003;98(464):879-899. doi:10.1198/016214503000000828.
25. Hoeting JA, Madigan D, Raftery AE, Volinsky CT. Bayesian model averaging: a tutorial (with comments by M. Clyde, David Draper and E. I. George, and a rejoinder by the authors). Statistical Science. 1999;14(4):382-417. doi:10.1214/ss/1009212519.

## Appendix 1. Reporting (ADEMP for the simulation; our own list for the corpus work)

**Table A1.** Reporting items for the simulation (ADEMP) and for the corpus analysis.

| Item | Where / what we did |
|---|---|
| Aims | Methods, Simulation |
| Data-generating mechanisms | Three scenarios, 90 scenario cells; normal data, known variances |
| Estimand | Mean of the true effects before selection |
| Methods | Six interval rules and three decision rules on one 36-specification grid |
| Performance measures | Coverage, width, rate of excluding zero; Monte Carlo SE reported for coverage |
| Number of replications | 1,000 (mean 0) or 500 (mean 0.2); justified by Monte Carlo SE only, no pilot |
| Seeds and software | 20261209 + scenario index; Python 3.13, numpy, scipy; R 4.6.0 and metafor 5.0.1 for validation |
| Unsuccessful runs | None recorded; all 90 scenarios completed |
| Code and results available | Yes (accompanying files); public repository [OWNER TO CONFIRM] |
| Pre-specification | Simulation design and hypotheses written before the run (no external time-stamp); post hoc relative to the earlier project; not registered |
| Corpus: data source and fault checks | Shipped and corrected loader compared; same-analysis agreement reported |
| Corpus: independent check | Engine checked against metafor; no human repetition |
