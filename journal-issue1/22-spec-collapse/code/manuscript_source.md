# Summarising many analytic specifications of one meta-analysis: a re-analysis of Cochrane reviews and a coverage simulation

**Article type:** Research (methods; meta-epidemiological study and simulation).

**Author:** Mahmood Ahmad [OWNER TO CONFIRM: full author list and order; as a journal editor the author should consider not being sole or senior author]

**Affiliations:** Royal Free Hospital, London, United Kingdom; Tahir Heart Institute, Rabwah, Pakistan [OWNER TO CONFIRM]

**ORCID:** [OWNER TO CONFIRM: 0000-0001-9107-3704 or 0009-0003-7781-4478]

**Correspondence:** [OWNER TO CONFIRM: name and e-mail address to publish]

**Running head:** Summarising meta-analytic specifications

**Keywords:** Meta-Analysis as Topic; Research Design; Confidence Intervals; Data Interpretation, Statistical; Computer Simulation

## Abstract

**Background:** A multiverse analysis re-runs one data set under many defensible analytic choices. Pooling those results by inverse variance, as if they were independent studies, gives intervals that are too narrow. A software project reported that such pooling called 88% of 473 Cochrane meta-analyses "robust", against 33% for its correction, a "mixture" interval that averages them. We asked whether this contrast is informative, whether the reviews were read correctly, and whether the mixture improves on one ordinary analysis.

**Methods:** We re-ran the project on its own inputs and on inputs re-read with a corrected data loader (one analysis per review, 463 reviews). Up to 36 specifications per review (three heterogeneity estimators; Wald or Hartung-Knapp intervals; three outlier rules; with or without trim-and-fill) were summarised by ten rules, including a reference random-effects analysis, counts of significant specifications, inverse-variance pooling and the mixture interval. A simulation (90 scenarios, 500 or 1,000 replications) measured coverage and false "robust" calls. The work was not registered and was post hoc relative to the project.

**Results:** The project's figures reproduced exactly. With corrected inputs, inverse-variance pooling called 89.2% of reviews robust and the mixture 37.6%. A reference analysis with a Hartung-Knapp interval called 42.3%; its verdict differed from the mixture's in 32 reviews (6.9%), with the mixture more cautious in 27. The other rules ranged from 31% to 65%. When the true mean was 0, inverse-variance pooling covered it in 7% to 46% of runs. In clean scenarios with that mean, the mixture covered 94% to 100% and stayed within 1.9 percentage points of the reference Hartung-Knapp interval. Outliers and selective reporting reduced coverage of both, especially with many studies; with outliers, 40 studies and that mean, the mixture covered 77% to 83%.

**Conclusions:** Inverse-variance pooling of specifications should not be used. When specifications re-analyse the same study results, as here, the mixture behaved much like one conservative analysis. The contrast between 88% and 33% is not a rate of wrong conclusions; in a limited search we found no published use of such pooling for specifications of one meta-analysis.

## Introduction

A single data set can be analysed in many defensible ways. Researchers have proposed to show this explicitly, by running all reasonable analyses and displaying the results, under the names multiverse analysis [@steegen] and specification curve analysis [@simonsohn]. The same idea appears as "vibration of effects" in epidemiology [@patel] and in meta-analysis, where the choice of inclusion criteria and models alone can reverse the sign of an indirect comparison [@palpacuer]. Specification-curve and multiverse methods have also been applied to meta-analysis, varying which studies are included and how they are synthesised; such studies typically report the distribution of summary effects and the share of specifications that are significant [@pietschnig,@duerlinger,@vilsmeier]. Many-analyst studies, in which independent teams analyse the same data, find a wide spread of results [@silberzahn,@botvinik], and it has been argued that the multiplicity of analysis strategies threatens replicability [@hoffmann], that one analysis should not decide a question [@wagenmakers22], and how multi-analyst studies should be conducted and reported [@aczel]; a framework for evaluating analytic decisions is given in [@delgiudice].

The harder question is what to say at the end: one summary interval, or a verdict, from a set of results that all come from the same data. Specification curve analysis proposes a graphical display and joint inference across all specifications [@simonsohn], which tests whether at least one specification rejects the null; a later method controls the family-wise error rate for any chosen specification [@girardi]. In the many-analysts literature, Bartoš and colleagues (a preprint, not peer reviewed as far as we know) argue that a standard meta-analysis of the teams' estimates treats them as independent and so understates the standard error, and propose a weighted likelihood in which the data's information is counted at most once [@BARTOS]. In their simulations the standard method's standard error shrinks as the number of analyses grows and its type I error rises with it; the weighted-likelihood version does not have this fault [@BARTOS].

A software project (Spec-Collapse Atlas, version 0.2.0, public code repository, June 2026) applied this idea to Cochrane reviews. For each of 473 reviews it built 36 specifications, pooled them "naively" by inverse variance, and compared the verdict with a corrected mixture interval. It reported that the naive pool called 88% of reviews robust and the mixture interval 33%, so that 55% were "falsely robust". These figures raise three questions that this paper answers.

First, is the naive comparator what anyone does? A comparator that nobody uses overstates the benefit of a correction. Second, were the 473 reviews read correctly? Which analysis is taken from a review, and on which scale, can change the verdict, so we checked the project's loader against a second, corrected loader. Third, when, if ever, does the mixture interval beat the sensible alternatives? We therefore (a) reproduced the shipped numbers, (b) re-read the corpus with a corrected loader, (c) added the comparators that practice and the literature suggest, and (d) ran a coverage simulation that we designed before running it.

## Methods

### Design and plan

This is a meta-epidemiological re-analysis plus a simulation study, written up following ADEMP for the simulation [@morris] (Appendix 1). The work is post hoc relative to the project: its headline results, its earlier null simulation and the fact that one comparator never disagreed with the mixture verdict were known before we began. The simulation design and four hypotheses were written in the header of the simulation script before it was run, and a hash of the script was saved. This record was made by the same AI-assisted process that ran the simulation and has no external time-stamp, so it does not independently establish the order. The corpus comparisons have no separate written plan. No protocol was registered. An AI system (Claude) wrote the design and code, ran the analyses and drafted the text.

### Specification space and aggregators

We used the project's engine unchanged apart from one switch added to turn the Hartung-Knapp floor off; it is supplied with the code. For each review it forms up to 36 specifications: outlier handling (all studies, drop the most extreme, drop the two most extreme; the last needs more than four studies), between-study variance estimator (DerSimonian-Laird, restricted maximum likelihood [REML], Paule-Mandel), publication-bias handling (none, or Duval-Tweedie L0 trim-and-fill [@duval], with the side to be filled taken as the side with more studies above or below the pooled estimate), and interval (Wald, or Hartung-Knapp-Sidik-Jonkman [HKSJ] with the scale factor floored at 1 [@rover,@knapp] and a t-distribution on k-1 degrees of freedom). Trim-and-fill is skipped where a subset has fewer than three studies. Pooling is on the log scale for ratio measures.

We compared ten rules, all computed from the same specifications. "Robust" means the 95% interval excludes zero (or, for the three counting rules, the stated share of specifications is significant).

1. Reference specification, REML with a Wald interval, all studies, no trim-and-fill (the usual default in review software).
2. The same with the floored HKSJ interval.
3. Median specification: the median of the lower and of the upper limits.
4. At least 50% of specifications significant.
5. At least 95% of specifications significant (the project's "concordance" rule).
6. Any specification significant, without adjustment; and 7. any specification significant at a Bonferroni level (95% intervals widened to 1 - 0.05/36).
8. Inverse-variance pool of the specification estimates with a Wald interval (the project's "naive" rule).
9. Single-dataset meta-analysis of Bartoš and colleagues, common-effect form with equal weights [@BARTOS]: the pooled estimate is the inverse-variance mean of the specification estimates, with variance K / sum(1/v_s). We did not implement their random-effects version.
10. The mixture interval (called "weighted likelihood" by the project): an equal-weight mixture of the 36 scaled-t distributions centred on the specification estimates, with the 2.5th and 97.5th percentiles of the mixture as the limits. Its variance is the mean within-specification variance (inflated by df/(df-2) when the degrees of freedom exceed 2) plus the between-specification variance; every component, including those built on Wald intervals, is a t distribution on k-1 degrees of freedom, and half the components carry floored Hartung-Knapp variances. It is not a weighted likelihood: a weighted likelihood multiplies the likelihoods raised to weights, and with equal weights gives rule 9 [@BARTOS]. Rule 10 averages the distributions (a linear pool), and its limits are not those of [@BARTOS].

Rules 3 to 7 are what a reader of a specification curve might do: take a central value, count significant results, or ask whether any is significant [@simonsohn]. Cochrane guidance describes sensitivity analysis as repeating the primary analysis with alternative decisions and comparing the results informally, with a summary table suggested for reporting; the chapter describes no pooling of them [@HANDBOOK]; rule 1 or 2 plus a table is therefore the closest Cochrane practice.

### Data

The corpus was Pairwise70, study-level data from 595 Cochrane review files [OWNER TO CONFIRM: how and when the files were obtained, and the terms of use]. Two inputs were used.

*Shipped inputs (A1).* The project's loader was run on all files. For each review it takes the analysis with the most studies, preferring analyses with any event counts above zero; it chooses the scale from the sign of the means when event counts are absent; it keeps studies with a stored estimate and confidence interval and computes the standard error from the interval. It has no rule for publication version or for whether a pooled estimate is shown.

*Corrected inputs (A2).* We used a second loader, written and corrected in related work by the same author (supplied with the code), which groups by comparison and analysis number and decides the data type from the values held, not from which cells are filled. Study effects were recomputed from the raw cells and matched to the stored estimates to identify the effect measure (risk ratio, odds ratio, Peto odds ratio, risk difference, mean difference, standardised mean difference, or generic inverse-variance ratio or difference). An analysis was eligible if it was in the latest publication version of its review, showed one overall pooled estimate (stored weights summing to 99% to 101%), had no observed-minus-expected data, had its measure recovered (match share at least 0.9), and had at least three estimable studies. Rows marked as subgroup-only were dropped. The primary analysis of a review was the eligible analysis with the most studies (ties: lowest comparison, then analysis number). This differs from the shipped rule and is arbitrary; we also ran (A3) a seeded random sample of 1,500 of the 6,463 eligible analyses (running all was not feasible with the computing available; the sample is 23% of eligible analyses, comes from 345 reviews, and reviews with many eligible analyses contribute more, so A3 percentages describe analyses, not reviews), and (A4) the primary analyses with the HKSJ floor removed.

Percentages are over reviews (A1, A2, A4) or analyses (A3). Intervals for percentages come from resampling reviews (2,000 resamples, seed 20261209).

### Simulation

Following ADEMP [@morris]:

*Aims.* To find when the choice of aggregator changes coverage of the true mean and the rate at which a null effect is called robust, and when it does not.

*Data-generating mechanisms.* Number of studies k of 3, 5, 10, 20 or 40; within-study variances exp(N(log 0.05, 0.6²)); true study effects N(μ, τ²) with τ² of 0, 0.02 or 0.10 and μ of 0 or 0.2; observed effects N(θᵢ, vᵢ). Three scenarios: S1 clean; S2 contamination, in which each study with probability 0.1 has 3 × sqrt(vᵢ + τ²) added; S3 selective reporting, in which a study with a one-sided p above 0.025 favouring a positive effect is kept with probability 0.4. In S2 and S3 the target remains μ, so every method is expected to be biased and the question is only whether any aggregator helps. Ninety scenarios in all.

*Estimand.* μ, the mean of the true effects before any selection.

*Methods.* Rules 1, 2, 3, 8, 9, 10 (intervals) and 4, 5, 6 (decisions), built from the same specification grid.

*Performance measures.* Coverage of μ by the 95% interval, mean width, and the proportion of runs that exclude zero (an error rate when μ = 0, power when μ = 0.2). Replications: 1,000 when μ = 0 (Monte Carlo standard error of a coverage near 95% about 0.7 percentage points), 500 when μ = 0.2. Seeds: 20261209 plus the scenario index; each scenario stored separately so the run could restart. The simulation ran in Python 3.13 (numpy, scipy) with two worker processes.

Hypotheses written before running: H1, inverse-variance pooling has coverage far below 95% and an error rate far above 5% in every scenario; H2, the mixture interval has coverage close to the reference HKSJ interval and is not clearly better in the clean scenario; H3, the single-dataset interval has coverage close to the reference Wald interval, so it under-covers with heterogeneity; H4, in S3 all methods under-cover at larger k and no aggregator repairs it.

### Validation against metafor

On 60 corpus analyses chosen at random (seed 20261209) and on the BCG vaccine data (`dat.bcg` of metadat), the engine's REML, DerSimonian-Laird and Paule-Mandel estimates and its Wald and HKSJ intervals (with and without the floor) were compared with metafor 5.0.1 under R 4.6.0 [@viechtbauer]. Trim-and-fill (L0 with a REML fit) was compared with `metafor::trimfill`, using the same side. The engine's agreement is stated as a fraction of the interval half-width.

### Reference checks

Every reference was resolved by DOI on CrossRef, and on PubMed where indexed (`code/resolve_refs.py`). The preprint [@BARTOS] was checked on arXiv and DataCite. We read the Cochrane Handbook chapter on 9 December 2026.

## Results

### Reproduction of the shipped figures

Running the project's own code on its own loader gave 473 reviews (122 files skipped for fewer than three studies, none failed): 417 (88.2%) called robust by inverse-variance pooling, 158 (33.4%) by the mixture interval, and 259 (54.8%) robust by the first and not by the second. These agree with the project's summary file. (The project's pre-registration template quotes 260 and 157; the difference is the trim-and-fill correction made after that run.) The 473 rows came from 470 distinct reviews: three reviews were counted twice because two publication versions were read.

### The corpus as read by the shipped loader

Of the 419 reviews present in both runs, the two loaders chose an analysis with the same number of studies in 222 (53%); equal study number is a proxy for the same analysis, not proof of it. The loaders also differ in their selection rules, so not all of this difference is error. In 104 reviews the shipped loader used a ratio scale and the corrected loader a difference scale (102 mean differences, standardised mean differences or generic differences; 2 risk differences). In 90 of these the study numbers also differed, so different analyses had been selected; among the 222 reviews with equal study number, 14 (6%) differed in scale. Where the study number was the same, the corrected and shipped verdicts agreed for the mixture interval in 217 of 222 and for inverse-variance pooling in 214 of 222. Table 1 gives all four runs.

{{T1}}

With corrected inputs there were 463 reviews (median 7 studies; interquartile range 5 to 14; 267 binary, 142 continuous, 54 generic inverse-variance; 290 on a ratio scale). Inverse-variance pooling called 413 (89.2%) robust and the mixture interval 174 (37.6%); 239 reviews (51.6%) were robust by the first and not the second. The conclusion that the naive rule is anti-conservative therefore survives the correction in direction and size.

### Against other rules

The more informative comparison is with the other rules (Table 1, Figure 1). The reference REML Wald analysis called 245 reviews (52.9%) robust; the reference with the floored HKSJ interval 196 (42.3%); the median limits 221 (47.7%); at least half of specifications significant 230 (49.7%); at least 95% significant 144 (31.1%); any specification significant 303 (65.4%), or 214 (46.2%) after a Bonferroni adjustment; the single-dataset meta-analysis 247 (53.3%). The mixture interval, at 37.6%, lay between the 95% rule and the reference HKSJ interval. Inverse-variance pooling stood apart at 89.2%.

Relative to the reference HKSJ interval, the mixture interval disagreed in 32 of 463 reviews (6.9%): 27 were robust under the reference and not under the mixture interval, 5 the other way. Every review judged robust by the mixture interval was also robust under the reference Wald analysis, and every review with at least 95% of specifications significant was robust by the mixture interval (30 reviews were robust by the mixture interval without reaching 95%). Median interval widths, as a multiple of the reference Wald width, were 0.17 for inverse-variance pooling, 0.97 for the single-dataset method and 1.33 for the mixture interval. Naive pooling's verdict differed from the reference HKSJ verdict in 217 reviews, from the reference Wald verdict in 168 and from the 95% rule in 269. So most of the "false robustness" is simply the naive rule disagreeing with every other rule, and the corpus contains no truth against which to say which verdict is correct.

Removing the HKSJ floor (A4; 460 reviews: the engine failed with a division by zero in three reviews, which are excluded here, when the floor was off) raised every rule that uses HKSJ: reference HKSJ 48.0%, mixture interval 41.7%, naive pooling 92.2%. The random sample of 1,500 analyses (A3, from 345 reviews; percentages are over analyses, and the lower levels may partly reflect that large reviews contribute many analyses) gave similar orderings: naive 84.7%, reference Wald 45.4%, reference HKSJ 30.7%, mixture interval 28.2%.

![Figure 1](figures/fig1_corpus_rules.png)

### Agreement with metafor

Table 2 shows the engine against metafor. DerSimonian-Laird agreed to about 1e-14. REML and Paule-Mandel agreed to within 0.5% and 0.2% of the half-width at worst (REML's fixed-point iteration stops short of full convergence; metafor's Paule-Mandel tolerance is looser than the engine's). The number of imputed studies in trim-and-fill agreed in 56 of 60 sets, and the filled estimates differed by up to 0.075 where they did not. In six sets the relative difference in tau2 was 100% because the engine returned zero where metafor returned a value below 0.00001; the differences in estimates and limits in these sets were within the largest values just given. These differences would change a "robust" verdict only for intervals whose limit lies within about 0.5% of the half-width of zero.

{{T4}}

### Simulation

**Clean scenario (Table 3, Figure 2).** All figures in this paragraph are for true mean 0 unless stated. Inverse-variance pooling covered the true mean in 18% to 46% of runs (the 15 clean scenarios with true mean 0, mean 26%) and called a null effect robust in 54% to 82%, as hypothesised (H1). The mixture interval covered 94% to 100% (mean 97.3%); the reference HKSJ interval 93.5% to 100% (mean 97.2%); the largest difference between them in any clean scenario with true mean 0 was 1.9 percentage points, and 2.6 with true mean 0.2 (H2). The mixture interval was wider than the reference Hartung-Knapp interval in 11 of the 15 cells (mean width ratio 1.05, range 0.94 to 1.24), so its coverage is at least in part the result of being slightly wider. The reference Wald interval averaged 93.5% and fell to 85% at k = 3 with τ² = 0.10; the single-dataset method averaged 90.6% and fell to 78% at k = 5 with τ² = 0.10 (H3). Both HKSJ-based intervals were conservative at small k (coverage near 100% at k = 3). When μ = 0, the mixture and reference HKSJ intervals called the effect robust in at most 5.9% and 6.5% of runs. Requiring 95% of specifications to be significant gave at most 3.0%, and "any specification significant" 8% to 44%. The price of conservatism is power: with k = 10 and τ² = 0.02 and μ = 0.2, the mixture interval excluded zero in 55.8%, the reference HKSJ interval in 58.6%, reference Wald in 70.4%, and inverse-variance pooling in 98.8%.

{{T2}}

**Outliers and selective reporting (Table 4, Figures 3 and 4).** With true mean 0 and contamination (S2) the mixture interval gained 1.4 percentage points of coverage over the reference HKSJ interval on average (at most 4.8), and with selective reporting (S3) it gained nothing on average (mean difference -0.5; at most 3.5 in either direction). With true mean 0.2 the mean differences were 1.1 (S2) and 0.8 (S3) points; the largest single difference was 10.6 points (S3, 40 studies, variance 0.10), where both intervals covered under 60% (56% against 45%). In both, coverage generally fell as k rose (under selective reporting with no between-study variance and a true mean of 0, the reference Hartung-Knapp and mixture intervals stayed close to 95%): with 40 studies and τ² = 0.02 the mixture interval covered 81% (S2) and 84% (S3), against 76% and 86% for the reference HKSJ interval. Where coverage fell, no rule in the grid restored it, as hypothesised for selective reporting (H4); we extended the statement to contamination after the run and did not isolate the effect of the trim-and-fill and outlier-dropping dimensions. The rate of calling a null effect robust rose with k in both scenarios, to 23% (S2) and 34% (S3) for the mixture interval at its worst; the 95% rule was better (at most 13% and 22%).

{{T3}}

![Figure 2](figures/fig2_coverage_clean.png)

![Figure 3](figures/fig3_coverage_scenarios.png)

![Figure 4](figures/fig4_type1_scenarios.png)

## Discussion

Pooling the specifications of one data set by inverse variance is a bad idea, and our simulation confirms it as strongly as the shipped project did: with a true mean of 0, coverage of 7% to 46% and error rates of 54% to 93%. This was a foregone conclusion: the variance of the pooled estimate is divided by roughly the number of specifications, and the simulation shows the size of the effect, not a new finding. That part of the project's claim stands, and it stands on corrected inputs.

The headline contrast does not carry the weight it appears to. First, the naive rule is not, as far as we could find, a rule that anyone uses to summarise specifications of a meta-analysis. Cochrane guidance compares sensitivity analyses informally, in a table [@HANDBOOK]. Specification curve analysis displays the specifications and uses resampling for joint inference [@simonsohn]. The naive pool is a comparator in the many-analyst literature, where it is the standard meta-analysis of teams' estimates that Bartoš and colleagues criticise [@BARTOS]; we did not find a published use of it for specifications within a meta-analysis. Second, among the other rules the verdicts range from 31% to 65% robust, and the mixture verdict sits inside that range, close to a reference analysis with a conservative interval. The 55% (here 51.6%) of "false robustness" measures disagreement with the least defensible rule and is not a rate of wrong conclusions: the corpus has no known truth.

Third, the simulation shows why. In the grid used here the specifications differ in how the study results are weighted, and in whether one or two extreme studies are dropped or filled studies added, so their estimates and variances are almost the same. A mixture of them is close to the interval of one of them, widened by the between-specification spread, which is small. The mixture interval's coverage in clean data is therefore about that of the reference HKSJ interval (largest gap 1.9 points). Its advantage over the single-dataset interval and over the reference Wald interval probably comes mostly from its use of the t-distribution and the HKSJ floor (half its components carry floored Hartung-Knapp variances, so agreement with the reference HKSJ interval is partly built in), not from the mixture; we did not run an ablation to separate these. With contamination it gained a little; with selective reporting it gained nothing, and with between-study variance above zero every method under-covered at 40 studies. A reader who wants a defensible single interval from this kind of grid can get nearly the same from one analysis with an HKSJ interval. The "95% of specifications significant" rule is more cautious still (null effect called robust in at most 3.0% of clean scenarios), with less power (43.6% against 55.8% at 10 studies and variance 0.02).

These results are limited to a particular kind of specification space: choices of estimator, interval method, outlier rule and trim-and-fill on one set of study results. Multiverses in which specifications change the data, the covariates or the estimand differ much more across specifications; the mixture's between-specification term would then matter far more, and our simulation says nothing about that case. Bartoš and colleagues developed their weighted-likelihood method for many-analyst data of that kind [@BARTOS]. The mixture studied here is a different construction, and our results are not a test of their method. The related idea of model averaging has a long history [@buckland,@hjort,@hoeting]; the mixture used here is a simple version, with equal weights.

### What this study does not show

We did not observe the truth for any review, so no verdict is shown to be right or wrong. "Robust" here means only that an interval excludes zero; it says nothing about clinical importance. We did not examine whether any published Cochrane conclusion is wrong. We did not study many-analyst data, covariate multiverses, binary-data simulations with sparse events, or specifications that change the estimand.

### Limitations

The Pairwise70 collection is not a documented sample of the Cochrane Library, and its provenance and terms of use need confirming [OWNER TO CONFIRM]. The choice of one analysis per review is arbitrary and changes the figures (Table 1); the sample of 1,500 analyses in A3 is a deviation from running all. Study data were taken as stored. The simulation uses normal data with known variances, one distribution of variances, and a fixed contamination and selection mechanism; the design was written before the run but after the project's own simulation was known, and no one else has repeated it. The REML iteration in the engine does not fully converge in some analyses, and trim-and-fill disagreed with metafor on the number of imputed studies in 4 of 60 sets. The HKSJ floor, built into the shipped engine, is not Cochrane Handbook practice [@HANDBOOK]; results without it are in Table 1. Neither the corpus comparisons nor the simulation design has an external time-stamp. The preprint on which comparator 9 rests is not peer reviewed as far as we know, and our version is the common-effect form only. All code was written and run by an AI system, and no human has repeated the analysis [OWNER TO CONFIRM].

### Earlier versions of this work

The earlier public version of the project reported 55% false robustness on 473 reviews, a figure that is reproduced here but should not be cited as a rate of wrong conclusions. It also read data with the loader described above. A public E156 summary and repository describe the shipped numbers [OWNER TO CONFIRM: whether either is to be corrected or withdrawn].

## Conclusions

Pooling specifications of one data set by inverse variance gives intervals that are far too narrow and should not be done. In these Cochrane data and simulations the mixture interval behaved much like one conservative analysis, and the large "false robustness" figure compares it with a rule for which we found no published use in this setting. Authors who summarise a multiverse of analytic choices should report the full set of results and say how any single interval was obtained. These findings apply to specifications that re-analyse one set of study results, not to multiverses that change the data, covariates or estimand.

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

`results/corpus_old.jsonl`, `corpus_primary.jsonl`, `corpus_primary_nofloor.jsonl`, `corpus_all.jsonl` (one line per analysis: all rule verdicts and limits); `results/sim_cells.jsonl`; `results/metafor_*.csv`; `results/key_numbers.json`; `code/` (all scripts).

## Figure legends and alt text

{{FIGURES}}

## References

{{REFS}}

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
