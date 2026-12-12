# Combining many analysts' specifications of one data set: when does a corrected interval matter? A re-analysis of a Cochrane corpus and a coverage simulation

**Article type:** Research (methods; meta-epidemiological study and simulation).

**Author:** Mahmood Ahmad [OWNER TO CONFIRM: full author list and order; as a journal editor the author should consider not being sole or senior author]

**Affiliations:** Royal Free Hospital, London, United Kingdom; Tahir Heart Institute, Rabwah, Pakistan [OWNER TO CONFIRM]

**ORCID:** [OWNER TO CONFIRM: 0000-0001-9107-3704 or 0009-0003-7781-4478]

**Correspondence:** [OWNER TO CONFIRM: name and e-mail address to publish]

**Running head:** Pooling analysts' specifications

**Keywords:** Meta-Analysis as Topic; Research Design; Confidence Intervals; Data Interpretation, Statistical; Computer Simulation

## Abstract

**Background:** A multiverse or specification-curve analysis re-runs one data set under many defensible analytic choices. A recent proposal says that pooling the results by inverse variance, as if they were independent studies, gives intervals that are far too narrow, and offers a corrected weighted-likelihood interval. A software project reported that this naive pooling called 88% of 473 Cochrane meta-analyses "robust" against 33% for the corrected interval. We asked whether the naive rule is a fair comparator, whether the corpus was read correctly, and when the correction matters.

**Methods:** We re-ran the project's code on its own inputs and on inputs re-read after correcting the data loader (one analysis per review, 463 reviews). From the same 36 specifications per review (three between-study variance estimators, Wald or Hartung-Knapp-Sidik-Jonkman intervals, three outlier rules, with or without trim-and-fill) we computed ten rules: a reference specification, the median specification limits, the share of specifications significant (50%, 95%, any), inverse-variance pooling, the single-dataset meta-analysis of Bartoš and colleagues, and the weighted-likelihood interval. A simulation (90 scenarios, 500 to 1,000 replications each; design recorded in the script header, with a file hash, before the run; not registered) measured coverage of the true mean and the rate of calling a null effect robust. The engine was checked against metafor.

**Results:** The shipped numbers reproduced exactly (417 and 158 of 473; 259 "false robust"). With corrected inputs the figures were 413 (89.2%) and 174 (37.6%) of 463; the old loader had picked an analysis with a different number of studies in about half of shared reviews and misread the scale in 104 of 419. Fair comparators called 31% to 65% of reviews robust; the reference specification with a Hartung-Knapp interval called 42.3%, and the weighted-likelihood interval disagreed with it in 32 reviews (6.9%), nearly always more conservatively. In simulation with a true mean of 0, inverse-variance pooling covered the true mean 7% to 46% of the time and called a null effect robust in 54% to 93% of runs. The weighted-likelihood interval covered 94% to 100% in the 15 clean cells with true mean 0 and was within 1.9 percentage points of the reference Hartung-Knapp interval there (within 2.6 points in the 15 clean cells with true mean 0.2). With outliers (true mean 0) it gained 1.4 points on average over the reference interval (at most 4.8); with selective reporting the average difference was -0.5 (range -3.5 to +3.1), though at true mean 0.2, 40 studies and variance 0.10 it covered 56% against 45%. All methods under-covered with outliers or selective reporting at 40 studies.

**Conclusions:** Inverse-variance pooling of specifications is badly anti-conservative, but in a limited search (the Cochrane Handbook chapter and the cited papers) we found no evidence that anyone uses it to summarise specifications; Cochrane guidance compares results informally. In the specification grid studied here, where specifications change only the analysis of the same studies, the corrected interval behaves much like one conservative analysis; its main advantage here is not being the naive rule. The "55% false robustness" should not be read as a rate of wrong conclusions.

## Introduction

A single data set can be analysed in many defensible ways. Researchers have proposed to show this explicitly, by running all reasonable analyses and displaying the results, under the names multiverse analysis [1] and specification curve analysis [2]. The same idea appears as "vibration of effects" in epidemiology [3] and in meta-analysis, where the choice of inclusion criteria and models alone can reverse the sign of an indirect comparison [4]. Many-analyst studies, in which independent teams analyse the same data, find a wide spread of results [5,6], and it has been argued that the multiplicity of analysis strategies threatens replicability [10], that one analysis should not decide a question [7], and how multi-analyst studies should be conducted and reported [12]; a framework for evaluating analytic decisions is given in [11].

The harder question is what to say at the end: one summary interval, or a verdict, from a set of results that all come from the same data. Specification curve analysis proposes a graphical display and joint inference across all specifications [2], which tests whether at least one specification rejects the null; a later method controls the family-wise error rate for any chosen specification [9]. In the many-analysts literature, Bartoš and colleagues (a preprint, not peer reviewed as far as we know) argue that a standard meta-analysis of the teams' estimates treats them as independent and so understates the standard error, and propose a weighted likelihood in which the data's information is counted at most once [8]. In their simulations the standard method's standard error shrinks as the number of analyses grows and its type I error rises with it; the weighted-likelihood version does not have this fault [8].

A software project (Spec-Collapse Atlas, version 0.2.0, public code repository, June 2026) applied this idea to Cochrane reviews. For each of 473 reviews it built 36 specifications, pooled them "naively" by inverse variance, and compared the verdict with a corrected mixture interval. It reported that the naive pool called 88% of reviews robust and the corrected interval 33%, so that 55% were "falsely robust". These figures raise three questions that this paper answers.

First, is the naive comparator what anyone does? A comparator that nobody uses overstates the benefit of a correction. Second, were the 473 reviews read correctly? The loader family used for the Cochrane collection has been found to read many continuous and generic inverse-variance analyses as binary, and to merge comparisons [author's own findings, unpublished: OWNER TO CONFIRM how to cite]. Third, when, if ever, does the corrected interval beat the sensible alternatives? We therefore (a) reproduced the shipped numbers, (b) re-read the corpus with a corrected loader, (c) added the comparators that practice and the literature suggest, and (d) ran a coverage simulation that we designed before running it.

## Methods

### Design and plan

This is a meta-epidemiological re-analysis plus a simulation study, written up following ADEMP for the simulation [21] (Appendix 1). The work is post hoc relative to the shipped project: its headline results, its earlier null simulation, and the fact that one of its comparators (the share of specifications significant) never disagreed with the corrected interval were known to us before we began. The simulation design, including four hypotheses, is written in the header of `code/simulate.py`; the SHA-256 hashes of `simulate.py` and `rules.py` were written to `results/sim_script_sha256_before_run.txt` and still match both files. This is weaker evidence than it sounds. It was produced by the same AI-assisted process that ran the simulation, no external time-stamp exists (no registry entry, e-mail or commit), and the evidence for order is file-system modification times, which can be altered: the script and the hash file were last modified at 15:41 on 9 December 2026, the first simulation log was last written at 15:55, and the script header gives a clock time of 15:45, which does not agree with the file times by a few minutes. The hash shows that the script that ran is the script described; it does not independently show that the design preceded the run. The corpus comparators (`rules.py`, last modified 15:40) preceded the corrected-input corpus run, but the written plan for that part could not be saved as a separate file in this environment, so it has no separate record. No protocol was registered.

### Specification space and aggregators

We used the project's engine unchanged, copied into `code/spec_collapse` (one switch added to turn the Hartung-Knapp floor off). For each review it forms up to 36 specifications: outlier handling (all studies, drop the most extreme, drop the two most extreme; the last needs more than four studies), between-study variance estimator (DerSimonian-Laird, restricted maximum likelihood [REML], Paule-Mandel), publication-bias handling (none, or Duval-Tweedie L0 trim-and-fill [18], with the side to be filled taken as the side with more studies above or below the pooled estimate), and interval (Wald, or Hartung-Knapp-Sidik-Jonkman [HKSJ] with the scale factor floored at 1 [19,20] and a t-distribution on k-1 degrees of freedom). Trim-and-fill is skipped where a subset has fewer than three studies. Pooling is on the log scale for ratio measures.

We compared ten rules, all computed from the same specifications. "Robust" means the 95% interval excludes zero (or, for the three counting rules, the stated share of specifications is significant).

1. Reference specification, REML with a Wald interval, all studies, no trim-and-fill (the usual default in review software).
2. The same with the floored HKSJ interval.
3. Median specification: the median of the lower and of the upper limits.
4. At least 50% of specifications significant.
5. At least 95% of specifications significant (the project's "concordance" rule).
6. Any specification significant, without adjustment; and 7. any specification significant at a Bonferroni level (95% intervals widened to 1 - 0.05/36).
8. Inverse-variance pool of the specification estimates with a Wald interval (the project's "naive" rule).
9. Single-dataset meta-analysis of Bartoš and colleagues, common-effect form with equal weights [8]: the pooled estimate is the inverse-variance mean of the specification estimates, with variance K / sum(1/v_s). We did not implement their random-effects version.
10. The project's weighted-likelihood interval: an equal-weight mixture of the 36 scaled-t distributions centred on the specification estimates, with the 2.5th and 97.5th percentiles of the mixture as the limits. Its variance is the mean within-specification variance (inflated by df/(df-2) when the degrees of freedom exceed 2) plus the between-specification variance; every component, including those built on Wald intervals, is a t distribution on k-1 degrees of freedom, and half the components carry floored Hartung-Knapp variances. It is related to, but not the same as, the construction in [8], whose variance is the harmonic mean of the specification variances.

Rules 3 to 7 are what a reader of a specification curve might do: take a central value, count significant results, or ask whether any is significant [2]. Cochrane guidance describes sensitivity analysis as repeating the primary analysis with alternative decisions and comparing the results informally, with a summary table suggested for reporting; the chapter describes no pooling of them [13]; rule 1 or 2 plus a table is therefore the closest Cochrane practice.

### Data

The corpus was Pairwise70, study-level data from 595 Cochrane review files [OWNER TO CONFIRM: how and when the files were obtained, and the terms of use]. Two inputs were used.

*Shipped inputs (A1).* The project's loader (`fragility-atlas/src/loader.py`, read only) was run on all files. For each review it takes the analysis with the most studies, preferring analyses with any event counts above zero; it chooses the scale from the sign of the means when event counts are absent; it keeps studies with a stored estimate and confidence interval and computes the standard error from the interval. It has no rule for publication version or for whether a pooled estimate is shown.

*Corrected inputs (A2).* We used the metaaudit loader after correction (commit 18a3559, copy in `code/loader_p15.py`), which groups by comparison and analysis number and decides the data type from the values held, not from which cells are filled. Study effects were recomputed from the raw cells and matched to the stored estimates to identify the effect measure (risk ratio, odds ratio, Peto odds ratio, risk difference, mean difference, standardised mean difference, or generic inverse-variance ratio or difference), as in an earlier paper from this project on a related question (paper 15 of this series; same code, copied). An analysis was eligible if it was in the latest publication version of its review, showed one overall pooled estimate (stored weights summing to 99% to 101%), had no observed-minus-expected data, had its measure recovered (match share at least 0.9), and had at least three estimable studies. Rows marked as subgroup-only were dropped. The primary analysis of a review was the eligible analysis with the most studies (ties: lowest comparison, then analysis number). This differs from the shipped rule and is arbitrary; we also ran (A3) a seeded random sample of 1,500 of the 6,463 eligible analyses (a deviation from the plan to run every analysis, made because the full run was too slow on a shared machine; the sample is 23% of eligible analyses, comes from 345 reviews, and reviews with many eligible analyses contribute more, so A3 percentages describe analyses, not reviews), and (A4) the primary analyses with the HKSJ floor removed.

Percentages are over reviews (A1, A2, A4) or analyses (A3). Intervals for percentages come from resampling reviews (2,000 resamples, seed 20261209).

### Simulation

Following ADEMP [21]:

*Aims.* To find when the choice of aggregator changes coverage of the true mean and the rate at which a null effect is called robust, and when it does not.

*Data-generating mechanisms.* Number of studies k of 3, 5, 10, 20 or 40; within-study variances exp(N(log 0.05, 0.6²)); true study effects N(μ, τ²) with τ² of 0, 0.02 or 0.10 and μ of 0 or 0.2; observed effects N(θᵢ, vᵢ). Three scenarios: S1 clean; S2 contamination, in which each study with probability 0.1 has 3 × sqrt(vᵢ + τ²) added; S3 selective reporting, in which a study with a one-sided p above 0.025 favouring a positive effect is kept with probability 0.4. In S2 and S3 the target remains μ, so every method is expected to be biased and the question is only whether any aggregator helps. Ninety scenarios in all.

*Estimand.* μ, the mean of the true effects before any selection.

*Methods.* Rules 1, 2, 3, 8, 9, 10 (intervals) and 4, 5, 6 (decisions), built from the same specification grid.

*Performance measures.* Coverage of μ by the 95% interval, mean width, and the proportion of runs that exclude zero (an error rate when μ = 0, power when μ = 0.2). Replications: 1,000 when μ = 0 (Monte Carlo standard error of a coverage near 95% about 0.7 percentage points), 500 when μ = 0.2. Seeds: 20261209 plus the scenario index; each scenario stored separately so the run could restart. The simulation ran in Python 3.13 (numpy, scipy) with two worker processes.

Hypotheses written before running: H1, inverse-variance pooling has coverage far below 95% and an error rate far above 5% in every scenario; H2, the weighted-likelihood interval has coverage close to the reference HKSJ interval and is not clearly better in the clean scenario; H3, the single-dataset interval has coverage close to the reference Wald interval, so it under-covers with heterogeneity; H4, in S3 all methods under-cover at larger k and no aggregator repairs it.

### Validation against metafor

On 60 corpus analyses chosen at random (seed 20261209) and on the BCG vaccine data (`dat.bcg` of metadat), the engine's REML, DerSimonian-Laird and Paule-Mandel estimates and its Wald and HKSJ intervals (with and without the floor) were compared with metafor 5.0.1 under R 4.6.0 [17]. Trim-and-fill (L0 with a REML fit) was compared with `metafor::trimfill`, using the same side. The engine's agreement is stated as a fraction of the interval half-width.

### Reference checks

Every reference was resolved by DOI on CrossRef, and on PubMed where indexed (`code/resolve_refs.py`). The preprint [8] was checked on arXiv and DataCite. We read the Cochrane Handbook chapter on 9 December 2026.

## Results

### Reproduction of the shipped figures

Running the project's own code on its own loader gave 473 reviews (122 files skipped for fewer than three studies, none failed): 417 (88.2%) called robust by inverse-variance pooling, 158 (33.4%) by the weighted-likelihood interval, and 259 (54.8%) robust by the first and not by the second. These agree with the project's summary file. (The project's pre-registration template quotes 260 and 157; the difference is the trim-and-fill correction made after that run.) The 473 rows came from 470 distinct reviews: three reviews were counted twice because two publication versions were read.

### The corpus as read by the shipped loader

Of the 419 reviews present in both runs, the shipped and the corrected loader chose an analysis with the same number of studies in 222 (53%); equal study number is a proxy for the same analysis, not proof of it. The shipped loader assigned a ratio scale (log transform) to 104 reviews that the corrected loader identifies as non-ratio measures: 102 mean differences, standardised mean differences or generic differences, and 2 risk differences. Where the study number was the same, the corrected and shipped verdicts agreed for the weighted-likelihood interval in 217 of 222 and for inverse-variance pooling in 214 of 222. Table 1 gives all four runs.

**Table 1.** Reviews or analyses called robust, n (%), by rule and input. Rules 1-2 and 8-10 give an interval; "robust" means the 95% interval excludes zero.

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
| Weighted-likelihood mixture | 158 (33.4) | 174 (37.6) | 192 (41.7) | 423 (28.2) |
| n | 473 | 463 | 460 | 1,500 |

With corrected inputs there were 463 reviews (median 7 studies; interquartile range 5 to 14; 267 binary, 142 continuous, 54 generic inverse-variance; 290 on a ratio scale). Inverse-variance pooling called 413 (89.2%) robust and the weighted-likelihood interval 174 (37.6%); 239 reviews (51.6%) were robust by the first and not the second. The conclusion that the naive rule is anti-conservative therefore survives the correction in direction and size.

### Against fair comparators

The more informative comparison is with the other rules (Table 1, Figure 1). The reference REML Wald analysis called 245 reviews (52.9%) robust; the reference with the floored HKSJ interval 196 (42.3%); the median limits 221 (47.7%); at least half of specifications significant 230 (49.7%); at least 95% significant 144 (31.1%); any specification significant 303 (65.4%), or 214 (46.2%) after a Bonferroni adjustment; the single-dataset meta-analysis 247 (53.3%). The weighted-likelihood interval, at 37.6%, lay between the 95% rule and the reference HKSJ interval. Inverse-variance pooling stood apart at 89.2%.

Relative to the reference HKSJ interval, the weighted-likelihood interval disagreed in 32 of 463 reviews (6.9%): 27 were robust under the reference and not under the weighted-likelihood interval, 5 the other way. Every review judged robust by the weighted-likelihood interval was also robust under the reference Wald analysis, and every review with at least 95% of specifications significant was robust by the weighted-likelihood interval (30 reviews were robust by the weighted-likelihood interval without reaching 95%). Median interval widths, as a multiple of the reference Wald width, were 0.17 for inverse-variance pooling, 0.97 for the single-dataset method and 1.33 for the weighted-likelihood interval. Naive pooling's verdict differed from the reference HKSJ verdict in 217 reviews, from the reference Wald verdict in 168 and from the 95% rule in 269. So most of the "false robustness" is simply the naive rule disagreeing with every other rule, and the corpus contains no truth against which to say which verdict is correct.

Removing the HKSJ floor (A4; 460 reviews: the engine failed with a division by zero in three reviews, which are excluded here, when the floor was off) raised every rule that uses HKSJ: reference HKSJ 48.0%, weighted-likelihood 41.7%, naive pooling 92.2%. The random sample of 1,500 analyses (A3, from 345 reviews; percentages are over analyses, and the lower levels may partly reflect that large reviews contribute many analyses) gave similar orderings: naive 84.7%, reference Wald 45.4%, reference HKSJ 30.7%, weighted-likelihood 28.2%.

![Dot plot, one row per rule. Inverse-variance pooling is far to the right at about 89 per cent. Any specification significant is about 65, the reference REML Wald analysis and the single-dataset method about 53, at least half of specifications significant about 50, the median limits about 48, Bonferroni any about 46, the reference with a Hartung-Knapp interval about 42, the weighted-likelihood interval about 38, and at least 95 per cent of specifications significant about 31. Shipped-loader values lie a few points to the left of the corrected values except for inverse-variance pooling, where they coincide.](figures/fig1_corpus_rules.png)

**Figure 1.** Percentage of Cochrane reviews called robust by each of ten rules, with corrected inputs (blue circles, 95% intervals from resampling reviews, n = 463) and with the shipped loader (orange open diamonds, n = 473).

### Agreement with metafor

Table 2 shows the engine against metafor. DerSimonian-Laird agreed to about 1e-14. REML and Paule-Mandel agreed to within 0.5% and 0.2% of the half-width at worst (REML's fixed-point iteration stops short of full convergence; metafor's Paule-Mandel tolerance is looser than the engine's). The number of imputed studies in trim-and-fill agreed in 56 of 60 sets, and the filled estimates differed by up to 0.075 where they did not. These differences would change a "robust" verdict only for intervals whose limit lies within about 0.5% of the half-width of zero.

**Table 2.** Engine against metafor 5.0.1 (R 4.6.0) on 60 random corpus analyses and dat.bcg (61 sets): largest absolute difference in the estimate and interval limits, as a fraction of the interval half-width (tau2: relative difference, or absolute where metafor gives about zero). Trim-and-fill (L0, REML; 60 sets, one set not fitted by metafor): number of imputed studies equal in 56 of 60 sets (37 with at least one imputed); largest difference in the filled estimate 0.075.

| tau2 estimator | Sets | tau2 | Estimate | Wald limits | HKSJ limits (no floor) | HKSJ limits (floor) |
|---|---|---|---|---|---|---|
| DL | 61 | 3.7e-13 | 1.1e-14 | 1.7e-14 | 2.3e-14 | 2.3e-14 |
| REML | 61 | 1 | 0.00025 | 0.003 | 0.0046 | 0.0046 |
| PM | 61 | 0.074 | 0.00096 | 0.0018 | 0.00098 | 0.00098 |

### Simulation

**Clean scenario (Table 3, Figure 2).** All figures in this paragraph are for true mean 0 unless stated. Inverse-variance pooling covered the true mean in 18% to 46% of runs (the 15 clean scenarios with true mean 0, mean 26%) and called a null effect robust in 54% to 82%, as hypothesised (H1). The weighted-likelihood interval covered 94% to 100% (mean 97.3%); the reference HKSJ interval 93.5% to 100% (mean 97.2%); the largest difference between them in any clean scenario with true mean 0 was 1.9 percentage points, and 2.6 with true mean 0.2 (H2). The weighted-likelihood interval was wider than the reference Hartung-Knapp interval in 11 of the 15 cells (mean width ratio 1.05, range 0.94 to 1.24), so its coverage is at least in part the result of being slightly wider. The reference Wald interval averaged 93.5% and fell to 85% at k = 3 with τ² = 0.10; the single-dataset method averaged 90.6% and fell to 78% at k = 5 with τ² = 0.10 (H3). Both HKSJ-based intervals were conservative at small k (coverage near 100% at k = 3). When μ = 0, the weighted-likelihood and reference HKSJ intervals called the effect robust in at most 5.9% and 6.5% of runs. Requiring 95% of specifications to be significant gave at most 3.0%, and "any specification significant" 8% to 44%. The price of conservatism is power: with k = 10 and τ² = 0.02 and μ = 0.2, the weighted-likelihood interval excluded zero in 55.8%, the reference HKSJ interval in 58.6%, reference Wald in 70.4%, and inverse-variance pooling in 98.8%.

**Table 3.** Coverage (%) of the true mean by a nominal 95% interval, clean scenario (S1), true mean 0, 1,000 replications per row (Monte Carlo SE about 0.7 points at 95%). Last column: mean width of the weighted-likelihood interval divided by that of the reference-HKSJ interval.

| tau2 | k | Ref Wald | Ref HKSJ | Median limits | Single-dataset | Weighted likelihood | IV pool | Width WL/HKSJ |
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

**Outliers and selective reporting (Table 4, Figures 3 and 4).** With true mean 0 and contamination (S2) the weighted-likelihood interval gained 1.4 percentage points of coverage over the reference HKSJ interval on average (at most 4.8), and with selective reporting (S3) it gained nothing on average (mean difference -0.5; at most 3.5 in either direction). With true mean 0.2 the mean differences were 1.1 (S2) and 0.8 (S3) points; the largest single difference was 10.6 points (S3, 40 studies, variance 0.10), where both intervals covered under 60% (56% against 45%). In both, every method under-covered at larger k: with 40 studies and τ² = 0.02 the weighted-likelihood interval covered 81% (S2) and 84% (S3), against 76% and 86% for the reference HKSJ interval. No aggregator in the grid repaired this, which was hypothesised for selective reporting (H4); we extended the statement to contamination after the run and did not isolate the effect of the trim-and-fill and outlier-dropping dimensions. The rate of calling a null effect robust rose with k in both scenarios, to 23% (S2) and 34% (S3) for the weighted-likelihood interval at its worst; the 95% rule was better (at most 13% and 22%).

**Table 4.** Scenarios at between-study variance 0.02. Coverage of the true mean when it is 0; percentage called robust when the true mean is 0 (error rate) and 0.2 (power; 500 replications). The target in the selective-reporting scenario is the mean before selection.

| Scenario | k | Rule | Coverage, mean 0 (%) | Robust, mean 0 (%) | Robust, mean 0.2 (%) |
|---|---|---|---|---|---|
| Clean | 10 | Reference specification (REML, Wald) | 93.4 | 6.6 | 70.4 |
| Clean | 10 | Reference specification (REML, HKSJ with floor) | 96.9 | 3.1 | 58.6 |
| Clean | 10 | Median of specification limits | 92.3 | 7.7 | 67.0 |
| Clean | 10 | Single-dataset meta-analysis (equal weights) | 89.5 | 10.5 | 70.6 |
| Clean | 10 | Weighted-likelihood mixture | 96.6 | 3.4 | 55.8 |
| Clean | 10 | Inverse-variance pool of specifications | 22.2 | 77.8 | 98.8 |
| Clean | 10 | >= 50% of specifications significant | - | 8.8 | 68.0 |
| Clean | 10 | >= 95% of specifications significant | - | 1.3 | 43.6 |
| Clean | 10 | Any specification significant (unadjusted) | - | 29.1 | 86.6 |
| Clean | 40 | Reference specification (REML, Wald) | 95.1 | 4.9 | 99.8 |
| Clean | 40 | Reference specification (REML, HKSJ with floor) | 95.8 | 4.2 | 99.8 |
| Clean | 40 | Median of specification limits | 92.6 | 7.4 | 99.8 |
| Clean | 40 | Single-dataset meta-analysis (equal weights) | 92.1 | 7.9 | 99.8 |
| Clean | 40 | Weighted-likelihood mixture | 96.2 | 3.8 | 97.8 |
| Clean | 40 | Inverse-variance pool of specifications | 23.5 | 76.5 | 100.0 |
| Clean | 40 | >= 50% of specifications significant | - | 9.4 | 100.0 |
| Clean | 40 | >= 95% of specifications significant | - | 1.6 | 95.0 |
| Clean | 40 | Any specification significant (unadjusted) | - | 28.4 | 100.0 |
| Outliers | 10 | Reference specification (REML, Wald) | 89.9 | 10.1 | 76.8 |
| Outliers | 10 | Reference specification (REML, HKSJ with floor) | 95.2 | 4.8 | 63.8 |
| Outliers | 10 | Median of specification limits | 91.4 | 8.6 | 72.4 |
| Outliers | 10 | Single-dataset meta-analysis (equal weights) | 87.9 | 12.1 | 77.4 |
| Outliers | 10 | Weighted-likelihood mixture | 95.9 | 4.1 | 62.8 |
| Outliers | 10 | Inverse-variance pool of specifications | 18.0 | 82.0 | 97.6 |
| Outliers | 10 | >= 50% of specifications significant | - | 9.5 | 74.0 |
| Outliers | 10 | >= 95% of specifications significant | - | 2.2 | 45.4 |
| Outliers | 10 | Any specification significant (unadjusted) | - | 37.8 | 90.0 |
| Outliers | 40 | Reference specification (REML, Wald) | 72.1 | 27.9 | 100.0 |
| Outliers | 40 | Reference specification (REML, HKSJ with floor) | 76.1 | 23.9 | 100.0 |
| Outliers | 40 | Median of specification limits | 71.5 | 28.5 | 100.0 |
| Outliers | 40 | Single-dataset meta-analysis (equal weights) | 67.8 | 32.2 | 100.0 |
| Outliers | 40 | Weighted-likelihood mixture | 80.9 | 19.1 | 99.4 |
| Outliers | 40 | Inverse-variance pool of specifications | 9.7 | 90.3 | 100.0 |
| Outliers | 40 | >= 50% of specifications significant | - | 35.2 | 100.0 |
| Outliers | 40 | >= 95% of specifications significant | - | 10.1 | 97.8 |
| Outliers | 40 | Any specification significant (unadjusted) | - | 74.3 | 100.0 |
| Selective reporting | 10 | Reference specification (REML, Wald) | 91.5 | 8.5 | 86.4 |
| Selective reporting | 10 | Reference specification (REML, HKSJ with floor) | 95.7 | 4.3 | 78.2 |
| Selective reporting | 10 | Median of specification limits | 90.2 | 9.8 | 87.2 |
| Selective reporting | 10 | Single-dataset meta-analysis (equal weights) | 87.1 | 12.9 | 89.8 |
| Selective reporting | 10 | Weighted-likelihood mixture | 95.7 | 4.3 | 80.2 |
| Selective reporting | 10 | Inverse-variance pool of specifications | 19.8 | 80.2 | 99.2 |
| Selective reporting | 10 | >= 50% of specifications significant | - | 11.3 | 88.2 |
| Selective reporting | 10 | >= 95% of specifications significant | - | 2.3 | 67.2 |
| Selective reporting | 10 | Any specification significant (unadjusted) | - | 33.6 | 95.0 |
| Selective reporting | 40 | Reference specification (REML, Wald) | 84.2 | 15.8 | 100.0 |
| Selective reporting | 40 | Reference specification (REML, HKSJ with floor) | 86.4 | 13.6 | 100.0 |
| Selective reporting | 40 | Median of specification limits | 78.1 | 21.9 | 100.0 |
| Selective reporting | 40 | Single-dataset meta-analysis (equal weights) | 77.2 | 22.8 | 100.0 |
| Selective reporting | 40 | Weighted-likelihood mixture | 83.6 | 16.4 | 100.0 |
| Selective reporting | 40 | Inverse-variance pool of specifications | 14.1 | 85.9 | 100.0 |
| Selective reporting | 40 | >= 50% of specifications significant | - | 24.7 | 100.0 |
| Selective reporting | 40 | >= 95% of specifications significant | - | 8.6 | 99.6 |
| Selective reporting | 40 | Any specification significant (unadjusted) | - | 45.8 | 100.0 |

![Three panels with six lines. Inverse-variance pooling lies between about 0.18 and 0.46 in every panel. The weighted-likelihood and reference Hartung-Knapp lines are close to each other, near 1.0 at three studies and about 0.94 to 0.97 from ten studies. The reference Wald and single-dataset lines are lower, with the single-dataset line falling to about 0.78 at five studies when the variance is 0.10.](figures/fig2_coverage_clean.png)

**Figure 2.** Coverage of the true mean by nominal 95% intervals in the clean scenario (true mean 0), by number of studies, for three values of the between-study variance. The grey band is plus or minus 1.96 Monte Carlo standard errors around 0.95 (1,000 replications).

![Three panels. In the clean panel all methods except inverse-variance pooling are between 0.9 and 1. In the outlier and selective-reporting panels all lines fall as the number of studies rises; at 40 studies the weighted-likelihood line is at about 0.81 and 0.84 and the reference Hartung-Knapp line at about 0.76 and 0.86. Inverse-variance pooling stays below 0.4 throughout.](figures/fig3_coverage_scenarios.png)

**Figure 3.** Coverage of the true mean (between-study variance 0.02, true mean 0) in the clean, outlier and selective-reporting scenarios, by number of studies.

![Three panels. Inverse-variance pooling is at 0.6 to 0.9 in all. Any specification significant is at 0.1 to 0.8. The weighted-likelihood, reference Hartung-Knapp and 95 per cent rules stay near or below 0.05 in the clean panel and rise with the number of studies in the outlier and selective-reporting panels, the 95 per cent rule least.](figures/fig4_type1_scenarios.png)

**Figure 4.** Proportion of runs called robust when the true mean is 0 (between-study variance 0.02), by number of studies and scenario, for the interval rules and the three counting rules. The grey line is 0.05.

## Discussion

Pooling the specifications of one data set by inverse variance is a bad idea, and our simulation confirms it as strongly as the shipped project did: with a true mean of 0, coverage of 7% to 46% and error rates of 54% to 93%. This was a foregone conclusion: the variance of the pooled estimate is divided by roughly the number of specifications, and the simulation shows the size of the effect, not a new finding. That part of the project's claim stands, and it stands on corrected inputs.

The headline contrast does not carry the weight it appears to. First, the naive rule is not, as far as we could find, a rule that anyone uses to summarise specifications of a meta-analysis. Cochrane guidance compares sensitivity analyses informally, in a table [13]. Specification curve analysis displays the specifications and uses resampling for joint inference [2]. The naive pool is a comparator in the many-analyst literature, where it is the standard meta-analysis of teams' estimates that Bartoš and colleagues criticise [8]; we did not find a published use of it for specifications within a meta-analysis. The author's own multiverse tool did display a pooled summary of this kind (MultiverseMA, which was changed to show a corrected interval; [OWNER TO CONFIRM: describe exactly]). Second, among the fair comparators the verdicts range from 31% to 65% robust, and the weighted-likelihood verdict sits inside that range, close to a reference analysis with a conservative interval. The 55% (here 51.6%) of "false robustness" measures disagreement with the least defensible rule and is not a rate of wrong conclusions: the corpus has no known truth.

Third, the simulation shows why. In the grid used here the specifications differ in how the same studies are weighted and trimmed, so their estimates and variances are almost the same. A mixture of them is close to the interval of one of them, widened by the between-specification spread, which is small. The corrected interval's coverage in clean data is therefore about that of the reference HKSJ interval (largest gap 1.9 points). Its advantage over the single-dataset interval and over the reference Wald interval probably comes mostly from its use of the t-distribution and the HKSJ floor (half its components carry floored Hartung-Knapp variances, so agreement with the reference HKSJ interval is partly built in), not from the mixture; we did not run an ablation to separate these. With contamination it gained a little; with selective reporting it gained nothing, and every method under-covered at 40 studies. A reader who wants a defensible single interval from this kind of grid can get nearly the same from one analysis with an HKSJ interval, or from the "95% of specifications significant" rule, which in our data called a null effect robust at most 3.0% of the time in clean scenarios, at a cost in power (43.6% against 55.8% for the weighted-likelihood interval at 10 studies and variance 0.02).

These results are limited to a particular kind of specification space: choices of estimator, interval method, outlier rule and trim-and-fill on one set of study results. Multiverses in which specifications change the data, the covariates or the estimand differ much more across specifications; the mixture's between-specification term would then matter far more, and our simulation says nothing about that case. The weighted-likelihood idea of Bartoš and colleagues was developed for many-analyst data of that kind [8]; we did not test it there, and ours is not a test of their method. The related idea of model averaging has a long history [14-16]; the mixture used here is a simple version, with equal weights.

### What this study does not show

We did not observe the truth for any review, so no verdict is shown to be right or wrong. "Robust" here means only that an interval excludes zero; it says nothing about clinical importance. We did not examine whether any published Cochrane conclusion is wrong. We did not study many-analyst data, covariate multiverses, binary-data simulations with sparse events, or specifications that change the estimand.

### Limitations

The Pairwise70 collection is not a documented sample of the Cochrane Library, and its provenance and terms of use need confirming [OWNER TO CONFIRM]. The choice of one analysis per review is arbitrary and changes the figures (Table 1); the sample of 1,500 analyses in A3 is a deviation from running all. Study data were taken as stored. The simulation uses normal data with known variances, one distribution of variances, and a fixed contamination and selection mechanism; the design was written before the run but after the project's own simulation was known, and no one else has repeated it. The REML iteration in the engine does not fully converge in some analyses, and trim-and-fill disagreed with metafor on the number of imputed studies in 4 of 60 sets. The HKSJ floor, built into the shipped engine, is not Cochrane Handbook practice [13; paper 15 of this series]; results without it are in Table 1. The written plan for the corpus comparators could not be saved as a separate file, and the time-stamp for the simulation design is a file hash and file-system times produced within the same process, not an external record. The preprint on which the comparator 9 rests is not peer reviewed as far as we know, and our version is the common-effect form only. All code was written and run by an AI system, and no human has repeated the analysis [OWNER TO CONFIRM].

### Earlier versions of this work

The shipped project reported 55% false robustness on 473 reviews, a figure that is reproduced here but should not be cited as a rate of wrong conclusions. It also read data with the loader described above. A public E156 summary and repository describe the shipped numbers [OWNER TO CONFIRM: whether either is to be corrected or withdrawn].

## Conclusions

Pooling specifications of one data set by inverse variance is anti-conservative, and a corrected interval fixes it. But in Cochrane data and in simulation the corrected interval behaves much like one conservative analysis, and the large "false robustness" figure compares it with a rule that is not used in practice. Authors who summarise a multiverse of analytic choices should report the full set of results, say which interval was used, and avoid pooling the specifications as if they were independent studies. Where specifications change only the analysis of the same studies, a conservative single analysis does almost as well as the corrected mixture.

## Abbreviations

ADEMP, aims, data-generating mechanisms, estimand, methods, performance measures; HKSJ, Hartung-Knapp-Sidik-Jonkman; REML, restricted maximum likelihood.

## Declarations

**Author contributions (CRediT):** Mahmood Ahmad: conceptualization, supervision, writing (review and editing) [OWNER TO CONFIRM; add only roles actually performed].

**Funding:** [OWNER TO CONFIRM: funding, or "No specific funding was received."]

**Competing interests:** The author is an editor of the journal to which this paper is submitted. The paper must be handled by an independent editor, with outside peer review, and the author must take no part in editorial decisions about it. The author also wrote the software project (Spec-Collapse Atlas) and the multiverse tool described above, and is listed as maintainer of the Pairwise70 package [OWNER TO CONFIRM, including any other interests].

**Ethics approval and consent:** The study used aggregate data from published reviews and simulated data. No individual participant data were used; ethics committee approval was not sought [OWNER TO CONFIRM].

**Consent for publication:** Not applicable.

**Data availability:** Results for each analysed review (identifiers and computed statistics: `results/corpus_*.jsonl`) and every simulation scenario (`results/sim_cells.jsonl`) accompany this article. The study-level data come from Cochrane reviews and are not redistributed here; each review can be found through its identifier in the Cochrane Library. [OWNER TO CONFIRM: repository, DOI and licence for the supplementary files, and whether Pairwise70 may be cited or shared.]

**Code availability:** Analysis, simulation, checking and figure code accompany this article (`code/`). The engine is a copy of the shipped project's engine with one added switch. [OWNER TO CONFIRM: public repository and archived DOI.]

**Use of AI:** An AI system (Claude, through Claude Code) wrote the simulation design and code, ran the analyses, searched and checked the literature, and drafted this manuscript. The comparison with metafor was run by the same system; it is a software check, not independent human verification. No human peer review has taken place. AI is not an author. The author is responsible for the content [OWNER TO CONFIRM that they have checked it].

**Acknowledgements:** [OWNER TO CONFIRM, or "None."]

## Supplementary material

`results/corpus_old.jsonl`, `corpus_primary.jsonl`, `corpus_primary_nofloor.jsonl`, `corpus_all.jsonl` (one line per analysis: all rule verdicts and limits); `results/sim_cells.jsonl`; `results/metafor_*.csv`; `results/key_numbers.json`; `code/` (all scripts); `CHECKS.md` (each number to its source).

## References

1. Steegen S, Tuerlinckx F, Gelman A, Vanpaemel W. Increasing Transparency Through a Multiverse Analysis. Perspectives on Psychological Science. 2016;11(5):702-712. doi:10.1177/1745691616658637. PMID: 27694465.
2. Simonsohn U, Simmons JP, Nelson LD. Specification curve analysis. Nature Human Behaviour. 2020;4(11):1208-1214. doi:10.1038/s41562-020-0912-z. PMID: 32719546.
3. Patel CJ, Burford B, Ioannidis JPA. Assessment of vibration of effects due to model specification can demonstrate the instability of observational associations. Journal of Clinical Epidemiology. 2015;68(9):1046-1058. doi:10.1016/j.jclinepi.2015.05.029. PMID: 26279400.
4. Palpacuer C, Hammas K, Duprez R, Laviolle B, Ioannidis JPA, Naudet F. Vibration of effects from diverse inclusion/exclusion criteria and analytical choices: 9216 different ways to perform an indirect comparison meta-analysis. BMC Medicine. 2019;17(1):174. doi:10.1186/s12916-019-1409-3. PMID: 31526369.
5. Silberzahn R, Uhlmann EL, Martin DP, Anselmi P, Aust F, Awtrey E, et al. Many Analysts, One Data Set: Making Transparent How Variations in Analytic Choices Affect Results. Advances in Methods and Practices in Psychological Science. 2018;1(3):337-356. doi:10.1177/2515245917747646.
6. Botvinik-Nezer R, Holzmeister F, Camerer CF, Dreber A, Huber J, Johannesson M, et al. Variability in the analysis of a single neuroimaging dataset by many teams. Nature. 2020;582(7810):84-88. doi:10.1038/s41586-020-2314-9. PMID: 32483374.
7. Wagenmakers EJ, Sarafoglou A, Aczel B. One statistical analysis must not rule them all. Nature. 2022;605(7910):423-425. doi:10.1038/d41586-022-01332-8. PMID: 35581494.
8. Bartoš F, Hoogeveen S, Sarafoglou A, Pawel S. Single-dataset meta-analysis for many-analysts and multiverse studies. arXiv preprint (not peer reviewed). 2025. doi:10.48550/arXiv.2511.17064. Resolved on arXiv and DataCite, 9 December 2026.
9. Girardi P, Vesely A, Lakens D, Altoè G, Pastore M, Calcagnì A, et al. Post-selection Inference in Multiverse Analysis (PIMA): An Inferential Framework Based on the Sign Flipping Score Test. Psychometrika. 2024;89(2):542-568. doi:10.1007/s11336-024-09973-6. PMID: 38664342.
10. Hoffmann S, Schönbrodt F, Elsas R, Wilson R, Strasser U, Boulesteix AL. The multiplicity of analysis strategies jeopardizes replicability: lessons learned across disciplines. Royal Society Open Science. 2021;8(4):rsos.201925. doi:10.1098/rsos.201925. PMID: 33996122.
11. Del Giudice M, Gangestad SW. A Traveler’s Guide to the Multiverse: Promises, Pitfalls, and a Framework for the Evaluation of Analytic Decisions. Advances in Methods and Practices in Psychological Science. 2021;4(1):2515245920954925. doi:10.1177/2515245920954925.
12. Aczel B, Szaszi B, Nilsonne G, van den Akker OR, Albers CJ, van Assen MA, et al. Consensus-based guidance for conducting and reporting multi-analyst studies. eLife. 2021;10:e72185. doi:10.7554/eLife.72185. PMID: 34751133.
13. Deeks JJ, Higgins JPT, Altman DG, McKenzie JE, Veroniki AA, Simmonds M, on behalf of the Cochrane Statistical Methods Group. Chapter 10: Analysing data and undertaking meta-analyses. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, et al., editors. Cochrane Handbook for Systematic Reviews of Interventions, version 6.5.1 (page text states an update in November 2026). Cochrane. https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-10. Section 10.14 read 9 December 2026.
14. Buckland ST, Burnham KP, Augustin NH. Model Selection: An Integral Part of Inference. Biometrics. 1997;53(2):603. doi:10.2307/2533961.
15. Hjort NL, Claeskens G. Frequentist Model Average Estimators. Journal of the American Statistical Association. 2003;98(464):879-899. doi:10.1198/016214503000000828.
16. Hoeting JA, Madigan D, Raftery AE, Volinsky CT. Bayesian model averaging: a tutorial (with comments by M. Clyde, David Draper and E. I. George, and a rejoinder by the authors. Statistical Science. 1999;14(4):382-417. doi:10.1214/ss/1009212519.
17. Viechtbauer W. Conducting Meta-Analyses in R with the metafor Package. Journal of Statistical Software. 2010;36(3). doi:10.18637/jss.v036.i03.
18. Duval S, Tweedie R. Trim and Fill: A Simple Funnel‐Plot–Based Method of Testing and Adjusting for Publication Bias in Meta‐Analysis. Biometrics. 2000;56(2):455-463. doi:10.1111/j.0006-341X.2000.00455.x. PMID: 10877304.
19. Röver C, Knapp G, Friede T. Hartung-Knapp-Sidik-Jonkman approach and its modification for random-effects meta-analysis with few studies. BMC Medical Research Methodology. 2015;15(1):99. doi:10.1186/s12874-015-0091-1. PMID: 26573817.
20. Knapp G, Hartung J. Improved tests for a random effects meta‐regression with a single covariate. Statistics in Medicine. 2003;22(17):2693-2710. doi:10.1002/sim.1482. PMID: 12939780.
21. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Statistics in Medicine. 2019;38(11):2074-2102. doi:10.1002/sim.8086. PMID: 30652356.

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
| Pre-specification | Simulation design and hypotheses in the script header, with a file hash and file-system times from before the run (no external time-stamp; header clock time disagrees with file times by minutes); post hoc relative to the shipped project; not registered |
| Corpus: data source and fault checks | Shipped and corrected loader compared; same-analysis agreement reported |
| Corpus: independent check | Engine checked against metafor; a second AI-assisted review re-implemented the grid and rules and reproduced all verdicts in 45 reviews and several simulation cells (REVIEW.md); no human repetition |
