# Question SD: stability degradation

Status: section 1 is a completed scoping study; section 2 is the method plan; section 3 is the literature review, organized by rung of the sampling ladder. The research question and applications A, B and C are in [dc_placement_lit.md](dc_placement_lit.md) (sections 1 and 2).

## 1. Scoping campaigns

Purpose: fix the datacenter bus and size for the main CCT-tail study, and find which factors move CCT. This is scoping, not a main experiment.

**Provisional choice:** bus 108 at 200 MW. Sample or stratify the fault location, and keep simulation failures as an outcome.

### 1.1 What the campaigns were made of

| | aleatoric4_ap08_qlim | scoping5_ap08_qlim |
|---|---|---|
| datacenter placements | buses 158, 38 | buses 108, 158, 6, 118, 120, 148 |
| datacenter sizes (MW) | 100, 150, 200 | 50, 100, 150, 200 |
| operating conditions | 180 (60 hours × 3 commitment fractions) | 300 (60 hours × 5 commitment fractions) |
| fault buses | 17 | 40 |
| runs | 42,840 | 300,000 |

aleatoric4 is kept only for bus 38, which is not in scoping5 (item 6). Its other placement and fault buses are in scoping5. aleatoric3 is fully contained in scoping5 and is not used.

Common settings: `alphaP` 0.8, Q-limit switching on, fault duration 0.1 s, 60 hours in five net-load bins. The pilot campaigns (aleatoric-1, aleatoric-2, faultscreen-2) are not in the table; they are described in [pilot report §7.0](datacenter_pilot_report.md#70-sampling-space-and-the-campaigns). Rerun commands: [dc_campaign_pipeline.md §1](dc_campaign_pipeline.md#rerunning-the-scoping-campaigns).

### 1.2 Findings

CCT statistics use ok runs with a CCT value, censored at 0.5 s, unless stated.

1. **Fault location dominates CCT.** One-way eta-squared on scoping5 ok runs: fault bus 0.605, hour 0.026, commitment 0.013, datacenter arm 0.006.
   **Takeaway:** sample or stratify faults. The datacenter effect is small next to fault location, so compare arms per fault.

2. **8 of the 40 scoping5 fault buses are informative.** The 40 are the fault buses of the scoping5 campaign (300,000 runs), not all buses screened. The all-bus baseline screen (item 7) covered 200 fault buses, but without CCT. Median CCT is below 0.5 s at buses 5, 48, 51, 66, 68, 94, 181 and 187, all within the 40.
   **Takeaway:** stratify on these eight and keep the other 32 as a check.

3. **Dropping failed runs hides the tail.** Ok-run statistics make bus 158 look close to baseline. In the paired check (176 operating-fault pairs with baseline CCT below 0.25 s), 140 to 156 of them fail in simulation for bus 158 at 100 to 200 MW. Bus 120 at 200 MW keeps none (138 fail in simulation).
   **Takeaway:** count simulation failures in the denominator, and judge each arm on paired cases, not ok-run statistics.

4. **Bus 108 at 200 MW has the most tail signal, but the signal is small.** The ok-run share with CCT below 0.25 s is 0.031 for bus 108, against 0.024 for bus 148, 0.021 for bus 118 and 0.015 at baseline. In the paired check, 132 of 176 short-baseline pairs stay ok at bus 108 (2 fail in simulation). Buses 118 and 148 also keep their short cases (135 of 176 each). Bus 108 has a high simulation failure share at 200 MW (0.277, against 0.084 at bus 118 and 0.201 at bus 148).
   **Takeaway:** we pick bus 108 at 200 MW because it has the highest share of short-CCT ok runs (0.031, against 0.024 at bus 148, 0.021 at bus 118 and 0.015 at baseline). The costs: it has the highest simulation-failure share (0.277, against 0.201 at bus 148 and 0.084 at bus 118), 42 of its 176 short-baseline pairs drop out at dispatch, and the tail signal is small. Bus 118 is the alternate if the failure share matters more than the signal.

5. **Simulation failures are IDA initial-condition failures from folds (H1).** Scoping5 has 300,000 runs. 52,880 (17.6%) fail at dispatch and never reach simulation. Of the 247,120 that reach simulation, 26,475 (10.7%) fail there, which is 8.8% of all runs. Of those 26,475, 21,762 (82.2%) are IDACalcIC failures (no consistent initial condition at fault onset) and 4,713 (17.8%) are IDASolve failures (integration fails near a fold). The IDA fold scan ([ida_ic_issue.md §10.12](ida_ic_issue.md)) classified 2,377 IC rows: 90.4% are folds at fault-on (t = 1.0 s) and 9.6% fail at fault clearing (t = 1.1 s). That is far fewer than the 21,762 IDACalcIC runs, so the split for the full set is not yet known. At bus 108 and 200 MW, 3,325 runs fail in simulation (2,990 IDACalcIC, 335 IDASolve). Folded buses match the IDACalcIC failures on the 200-bus case at alphaP 0.2, 0.8 and 1.0.
   **Takeaway:** adding a constant-power datacenter can remove the fault-on operating branch (a fold). Then no post-fault steady state exists and IDA has no initial condition. This is a physical no-outcome, not a solver error. It is hypothesis H1 in [ida_ic_issue.md §11](ida_ic_issue.md). The clearing-time class is reproducible and not explained by folds. Do not count any of these runs as stable.

6. **Fixed-UC adequacy caps the sizes and excludes two buses.** Bus 6 has no feasible dispatch at 100 MW or more (all 36,000 runs). Bus 38 fails dispatch at every size (18,360 runs). In the aleatoric-1 pilot, 273 of 356 dispatch failures are at 300 or 400 MW.
   **Takeaway:** scoping stops at 200 MW and drops buses 6 and 38. Sizes above 200 MW need a re-commit adequacy screen first (option C in [uc_distribution.md](uc_distribution.md)).

7. **The all-bus base screen finds the failure-heavy fault buses.** 60,000 runs (200 fault buses × 300 operating conditions, baseline only, no CCT) give 373 simulation failures (0.6%). Failures concentrate at buses 64 (40% of runs), 146 (32%), 147 (20%) and 65 (17%), and 140 of 300 dispatches have at least one. On the 12,000 runs that overlap scoping5 baseline, all statuses match.
   **Takeaway:** buses 64, 65, 146 and 147 are not among the 40 scoping fault buses (scoping5 baseline shows no failures there), so the scoping set missed the worst baseline fault buses. Choose the main fault set from the full screen.

### 1.3 Decisions carried forward

- **Bus:** 108, provisional. Buses 118 and 148 are alternates.
- **Size:** 200 MW, the largest size with fixed-UC dispatch. Bus 120 and bus 158 at 200 MW are excluded from the tail study, since their short cases fail in simulation.
- **Faults:** stratify on the eight informative buses and keep the rest as a check. Test whether the four screen failure buses belong in the set.
- **Failures:** a separate outcome, counted per arm in the denominator. Do not treat them as censored or stable. The fold scan is done ([ida_ic_issue.md §10.12](ida_ic_issue.md)). In the fold scan, fault-on folds (90%) and clearing-time failures (10%) are separate classes. Open decision: whether folds count as no-outcome or as unstable at every clearing time, and how the clearing-time class is counted.
- **Fixed inputs:** duration 0.1 s, `alphaP` 0.8, `h_scale` 1.0. The estimate is conditional on the sampled hours.

### 1.4 Caveats

- Eta-squared is a rough screen, and most CCT values are censored at 0.5 s. Medians of censored data are not tail estimates, so use the share with CCT below 0.25 s.
- All results are ACTIVSg200 only, at `alphaP` 0.8 with Q-limits on.
- Dispatch failures are still high at bus 108 (42 of 176 pairs at 200 MW), so the usable sample is smaller than the design.

### 1.5 Scoping on the 2000-bus grid

Not started. Costs on 2000 buses are unmeasured. The first step is to time one dispatch and one CCT run at 200 MW.

## 2. Method: the CCT tail

### 2.1 Estimand and estimator

The CCT tail is the lower end of the CCT distribution over sampled conditions, where clearing times are shortest. The planning quantity is a tail probability $P(\text{CCT} < t_c)$ for a clearing time $t_c$, or a low quantile $q_\alpha$ of CCT.

Why plain sampling is costly: most draws have CCT well above $t_c$, so many runs are needed to observe enough tail events. CCT is also censored at 0.5 s, and some runs have no outcome.

Practical point: at a fixed $t_c$, each sample needs one time-domain run (stable or not at $t_c$), not a full bisection. Bisection on [0.05, 0.5] s to 0.01 s takes about 6 runs per case ([verify] against `find_cct`).

Weighted estimator, with $p$ the operating and fault distribution of interest and $q$ the proposal:

$$\hat{P} = \frac{1}{N}\sum_{i=1}^{N} w_i\,\mathbf{1}\{\mathrm{CCT}(x_i) < t_c\}, \qquad x_i \sim q, \qquad w_i = \frac{p(x_i)}{q(x_i)}$$

The estimate is unbiased if $q > 0$ wherever $p$ places tail mass. A surrogate may shape $q$, but the weights and indicators must use the true solver outcome. A poor surrogate then costs variance, not bias.

Link to SD: the CCT tail is the degradation measure. The hypothesis is that it grows as inertia falls, net load rises, or the fault moves closer to the datacenter bus.

Application C (worst-case screening, the first application): the same estimator, with $q$ tilted toward the faults and conditions that are most vulnerable. The goal is the worst-case fault and condition set for a given bus and size. Biased tilts are acceptable for ranking, but any reported probability must use the unbiased weights.

Target: the full survival curve $S(t) = P(\text{CCT} > t)$ for $t$ in $[0.05, 0.5]$ s, with no-outcome runs censored at the 0.5 s cap. Precision is concentrated on $t < t_c$, where $t_c$ is set by the application. Application C comes first; A and B reuse the same design afterwards.

Estimator: one weighted sample gives the whole curve. Use a defensive mixture proposal $q = \alpha\,p + (1-\alpha)\,q_{t_c}$, where $q_{t_c}$ is tilted toward short CCT for the chosen $t_c$. The weights $w_i = p(x_i)/q(x_i)$ are then bounded by $1/\alpha$. The curve is a weighted Kaplan-Meier estimate with these weights, using the interval-censored CCT from the bisection (tolerance 0.01 s).

Adjustable $t_c$: fix $q$ after adaptation. The same sample then gives the estimate at any threshold, but precision falls away from the tilt target. A different $t_c$ far from that target needs a new adaptation round.

Conditions and aleatoric UQ. The random inputs are $x = (f, c)$: the fault $f$ (location and clearing) and the conditions $c$ (load level and pattern, IBR output and share, inertia). The datacenter bus and size are fixed by the question, so the estimate is conditional on them:

$$P(\text{CCT} < t_c \mid b, s) = \int P(\text{CCT} < t_c \mid b, s, f, c)\, p(f, c)\, df\, dc$$

Three effects follow. First, the answer depends on the assumed $p(c)$: a different load or IBR mix gives a different $P$, so $p(c)$ must be reported with the result and varied as a scenario. Second, if infeasible draws (dispatch or power-flow failure) are dropped, $p$ is redefined on the feasible set; state that choice and report the rejection rate. Third, the tail may sit in one regime (for example, low inertia with high IBR share). Report the curve by regime as well as pooled. A proposal $q$ that tilts $c$ must keep $p(c)/q(c)$ bounded, or the weights inflate. Epistemic UQ (ZIP composition, datacenter model, controller settings, and the choice of $p(c)$) comes after this study, as an outer loop over model and parameter sets.

### 2.2 Sampling ladder

Options, from simplest to most complex. Move down the list only when the level above leaves the error or the bias too large. Literature for each rung is in section 3.

| Level | Option | Idea | Needs | Main risk |
|---|---|---|---|---|
| 1 | Baseline Monte Carlo | Plain estimate over the existing campaigns, with a confidence interval | Existing runs | Few tail events, wide interval |
| 2 | Stratified by fault, Neyman allocation | Stratify by fault bus and condition; allocate runs by the within-stratum standard deviation of the indicator; Latin hypercube or Sobol inside strata (McKay et al., 1979 [verify]) | Fault screen; a sampler | Strata too coarse for the tail unless refined |
| 3 | Random-forest zoom (stand-alone, no reweighting by the forest) | Fit a random forest to $\mathbf{1}\{\mathrm{CCT} < t_c\}$ on existing runs; high-failure leaves define sub-regions where more runs are placed; each leaf is weighted by its mass under $p$, found by sampling $p$ itself (no solver call) (Breiman, 2001 [verify]) | Existing runs; a held-out split | Piecewise-constant tail; leaves need enough tail events |
| 4 | Cross-entropy IS, defensive mixture | Tilt load level, inertia and fault bus toward short CCT; update the tilt from weighted tail samples (Almada et al., arXiv:2602.12293; Rubinstein and Kroese, 2004 [verify]); mix with $p$ | A parametric family and a few adaptive rounds | Parametric family may miss a failure mode |
| 5 | GNN application | (a) Surrogate-guided design: a GNN predicts the variance of each stratum (fault bus, condition) and sets the level 2 allocation; weights stay from $p$. (b) Control variate: $\hat P = \bar g_M + \overline{(\mathbf{1}\{\mathrm{CCT} < t_c\} - g)}_N$, with $g$ the GNN score and $M \gg N$ samples from $p$ for $\bar g_M$; unbiased. (c) Cost-function IS: $q_\lambda(x) \propto p(x)\exp(\lambda\,\hat c(x))$, where $\hat c$ comes from a message-passing GNN on the grid graph (bus, load, inertia and fault bus as node features); weights from true outcomes | A graph dataset with CCT labels; GNN training; comparison with level 3 plus hand features | (a) and (b) need no adaptive loop; (c) does, and is data hungry. Topology note: the bus 66 effect is local (7 leaf generators, 1 hop from the fault), so an MPNN should capture it. Test a hand feature (generation behind the faulted bus, hop distance) on held-out fault buses first; the GNN must beat it |
| 6 | Graph transformer variant of the winning level 5 option | Level 5 with a graph transformer as the score $g$ or $\hat c$ (global attention, gt_ideas section 3.3); epistemic uncertainty chooses the next batch when the winner is (c) | Level 5 result; MPNN comparison on the same split | Benefit for dynamics unproven; an MPNN may match it on 37 buses. Global attention helps only for wide-area effects, none seen yet |
| 7 | Subset simulation | Split the rare event into nested CCT levels with MCMC moves inside each level (Au and Beck, 2001 [verify]); gives probabilities at each level | Sequential runs and MCMC moves | Less parallel; overkill unless $p$ is very small |
| Reference | PCE surrogate | Probabilistic CCT from a polynomial chaos expansion, no tail weights (Liu et al., arXiv:2206.04244) | Input distributions | Smoothness assumption in the tail |

Factor screen before level 3. Sobol' indices of the indicator over $f$, load, IBR and inertia (Saltelli design) give each factor's share of the variance of $\hat{P}$. Permutation importance from a forest is a cheaper proxy, but it ranks predictive power, not variance. The Sobol' design needs independent inputs, so check the sampler first.

When sampling pays off. The relative standard error of plain Monte Carlo is about $\sqrt{(1-p)/(pN)}$, for $p = P(\text{CCT} < t_c)$. For 10% relative error, $N \approx 100(1-p)/p$: about 100 runs at $p = 0.5$, 2,000 at $p = 0.05$, 10,000 at $p = 0.01$ and 100,000 at $p = 0.001$. The value of $p$ depends on $t_c$ and is not yet known, so level 1 comes first.

Recommended order, starting with application C. Level 1 gives the baseline $p$ and the first curve. Level 2, using the fault screen, sets the design. Level 3 zooms on the same runs; its estimate uses stratum weights from $p$, not from the forest. Level 4 is used if $p$ is below about 0.01 or the error target is missed. Level 5 is tried only if a GNN beats levels 3 and 4 on held-out tail metrics (Brier score and calibration near $t_c$). Within level 5, try (a), then (b), then (c), and stop at the first variant that meets the error target. Level 6 is tried only if the best level 5 variant leaves a clear gap. Level 7 is for $p$ below about $10^{-4}$.

### 2.3 Adaptive loop and graph model

Adaptive loop (levels 3, 4, 5c and 6): draw a batch from the current $q$, run GridKit, retrain the score, refit $q$, and repeat until the tail estimate is stable. Use separate samples for adaptation and for the final estimate: a $q$ chosen on the runs that also estimate $P$ carries data-dependent bias. For the final estimate, freeze $q$ and draw a fresh batch. Each round should be a few hundred runs, enough for the tail to have events to train on.

Why a graph model. Trees work best on hand-built features, and features that transfer between grids (such as electrical distance to the datacenter bus) must be designed by hand. A GNN learns that from topology, so a score trained on Hawaii40 may transfer to ACTIVSg200 and to applications A and B. That transfer is the test for levels 5 and 6. Within one grid, level 3 may already be enough.

### 2.4 General plan (draft)

Scope: method validation, not operations. GridKit is the ground truth for every test; no field fault data is assumed. The digital twin is deferred.

Data: open test grids only (TAMU ACTIVSg cases, plus the Hawaii and Illinois cases in cases/). Operator grids and models are not accessible for security reasons, so every claim applies to open grids simulated with GridKit. Transfer to operator models is untested and must be stated as a limitation.

Validation design: a brute-force GridKit reference on one grid, sampled from $p$, gives the target curve. Each method is scored by the runs it needs to reach a set error against that reference, compared with plain Monte Carlo at the same budget. Stages follow the ladder in 2.2: RF (level 3), cross-entropy IS (level 4), GNN variants (level 5a to 5c), graph transformer (level 6).

1. Lock the QoI: application C first, with $t_c$ (or $\alpha$), and whether no-outcome counts as failure. A and B reuse the design.
2. Define $p(x)$ over size, datacenter bus, fault bus, operating condition and inertia, from the aleatoric and epistemic tracks.
3. Baseline (level 1): plain Monte Carlo estimate of $P(\text{CCT} < t_c)$ on the existing campaigns, with a confidence interval. All later claims are compared to this, and it gives $p$ for the sample-size rule above.
4. Fit the random forest (level 3) on held-out runs: tail-event prediction and permutation importance. This decides whether levels 4 to 6 are worth trying.
5. Levels 2 and 3 on one grid: Hawaii40 first, then ACTIVSg200. Compare variance per solver run with the baseline at the same budget.
6. Level 4 if step 3 gives $p$ below about 0.01, or step 5 misses the error target. Then level 5 variants (a), (b) and (c) in that order, with the same comparison.
7. Level 6 only if the best level 5 variant leaves a clear accuracy gap. Benchmark GT against MPNN and MLP on held-out tail metrics, following the roadmap in [gt_ideas.md](gt_ideas.md) section 8.
8. Report runs saved at a fixed confidence-interval width, and check unbiasedness against plain Monte Carlo on overlapping conditions.

## 3. Literature review

This section reviews the literature for each rung of the ladder in section 2.2, and for the inputs and physics the rungs depend on. Each rung lists the papers in hand and what is still to find. Full texts are in [dc-placement-papers/text](dc-placement-papers/text/) for the arXiv entries that have a PDF; entries without a PDF are from abstracts only. Section 4 gives takeaways from the full texts.

### 3.1 Inputs: load and data-centre models

These set the model form and the distribution $p(c)$ (section 2.1).

- Jimenez-Ruiz and Milano, "Data Center Model for Transient Stability Analysis of Power Systems", arXiv:2505.16575 (2025). Dynamic model for stability tools. Closest to our load-model choice.
- Colon-Reyes, Dye, Tomlin, Callaway, "Effects of dynamic power electronic load models on power systems analysis using ZIP-E loads", arXiv:2407.12715 (2024). Load-model composition changes stability results. Supports the ZIP sensitivity in our campaigns.
- Lin, Wang, Yue, Zhao, "Identifiability-Guided Composite Load Modeling of AI Data Centers", arXiv:2610.19565 (2026). Which composite-load parameters can be identified. Relevant to how far our 80/20 P/I split can be justified.
- Kwon, Mukherjee, Adetola (PNNL), "Operational Risks in Grid Integration of Large Data Center Loads", arXiv:2510.05437 (2025). Stability assessment and sensitivity studies. Direct comparison target for SD.
- Chen, Saber, Kundur, "Comparison of Open-Source PSCAD EMT Models for Large-Scale AI Data Centers", arXiv:2611.23594 (2026). Bounds model-form uncertainty.
- Wang et al., "Low-Voltage Ride-Through in AI Data Centers via Coordinated Battery and Computing Load Control", arXiv:2611.19667 (2026). Load response to faults can be engineered.
- Norouzi and Morel, "Voltage Ride-Through in Large Loads: A Dual PQ Approach", arXiv:2605.00769 (2026). Ride-through model for large loads.
- NERC, "Incident Review: Considering Simultaneous Voltage-Sensitive Load Reductions" (2025). About 1,500 MW of datacenter load dropped during cleared faults in July 2024. See section 4.5.

### 3.2 Level 1: baseline Monte Carlo and censored CCT

- Owen, *Monte Carlo theory, methods and examples* (online book). Estimator and confidence-interval background. To download (lit section 8, item 3).
- Bucklew, *Introduction to Rare Event Simulation* (Springer, 2004). Rare-event background for levels 4 to 7. To download (lit section 8, item 2).
- Censored-data (Kaplan-Meier) CCT papers: not yet searched. The estimator in 2.1 depends on them.

### 3.3 Level 2: stratified designs and factor screen

- McKay, Beckman, Conover (1979), Latin hypercube sampling [verify]. To download (lit section 8, item 10).
- Saltelli design for Sobol' indices (the factor screen in 2.2). Not yet searched.
- No CCT-specific stratification paper found yet. Stratification by fault bus is our own design from the scoping campaigns (section 1).

### 3.4 Level 3: random-forest zoom and learned boundaries

- Breiman (2001), random forests and permutation importance [verify]. To download (lit section 8, item 10).
- Yan, Geng, Jiang, "Data-Driven Transient Stability Boundary Generation for Online Security Monitoring", arXiv:2004.01369 (2020). Learns the boundary from simulated samples: 117 samples reach 100% accuracy on IEEE 9-bus, vs 500 for importance sampling.

### 3.5 Level 4: cross-entropy importance sampling

- Rubinstein and Kroese, *The Cross-Entropy Method* (Springer, 2004) [verify]. Method reference. To download (lit section 8, item 1).
- Almada, Pagnier, Goldshtein, Kazi, Chertkov, "Real-Time Dynamic N-1 Screening: Identifying High-Risk Lines and Transformers After Common Faults", arXiv:2602.12293 (2026). Cross-entropy importance sampling over single-phase faults, with a linear stochastic swing model. On IEEE 118-bus, runtime is 3.8 to 6.6 times lower than Monte Carlo at the listed budgets; equal precision is not claimed. Closest method match, but the target is overload, not CCT.
- Almada et al., "Counterfactual Screening of Rare Secondary Overloads in Power Grids with a Stochastic Surrogate for Electromagnetic Transient Simulations", arXiv:2611.20212 (2026). Same sampler, with a linear surrogate calibrated to ParaEMT on the reduced WECC 240-bus system. Over 329 lines, CE gives 0.00272 vs 0.00290 for MC at gamma = 10 s, in about half the runtime.
- Owen, Maximov, Chertkov, "Importance Sampling the Union of Rare Events" (ALOE), arXiv:1710.06965 (v4, 2018). Estimator for a union of rare events, so it suits tails with several failure modes.

### 3.6 Level 5: GNN application (variants a to c)

- Arief et al., "Deep Probabilistic Accelerated Evaluation (Deep-PrAE)", arXiv:2006.15722 (AISTATS 2021). Learned importance-sampling proposals with certified bounds, which need an orthogonally monotone failure set and Gaussian inputs. Relevant because GridKit is a black box for us. Related: arXiv:2111.02204, "Certifiable Deep Importance Sampling for Rare-Event Simulation of Black-Box Systems" (2021).
- Zhang, Yang, Shi, He, Zhang, "MoE-GraphSAGE-Based Integrated Evaluation of Transient Rotor Angle and Voltage Stability in Power Systems", arXiv:2511.08610 (2025). GNN for TSA: 98.67% accuracy on IEEE 39-bus, under 3 s per run. Margin labels are CCT-based, but no CCT values are reported.
- Chen et al., "Distribution-Aware Graph Representation Learning for Transient Stability Assessment of Power System", arXiv:2205.06576 (2022). Graph classifier (DAL pooling): 99.2% accuracy on IEEE 39-bus and the Polish 2383-bus, with time-domain simulation as fallback when unsure. Labels are stable or unstable; no CCT.

### 3.7 Level 6: graph transformers

- Backbones: Graphormer (Ying et al., arXiv:2106.05234, NeurIPS 2021); GraphGPS (Rampášek et al., arXiv:2205.12454, NeurIPS 2022), a hybrid of message passing and global attention; Exphormer (Shirzad et al., arXiv:2303.06147), sparse attention that may be needed at 200-bus scale; Even Sparser Graph Transformers (Shirzad et al., arXiv:2411.16278), a sparser follow-up.
- GEN (Wang, Cheng, Zhang, arXiv:2401.01233): a message-passing alternative to graph transformers for long-range modelling. Relevant as a baseline.
- Steady-state only: GridFM (Hamann et al., arXiv:2407.09434); MxGPS (arXiv:2607.13763); physics-aware distillation of a grid foundation model (Sănduleac et al., arXiv:2610.21833); droop-aware GridFM for power flow (Sanjani and Zhang, arXiv:2609.23723). None address dynamic stability or CCT.
- Role: a learned severity score for levels 5 and 6, and the forward surrogate in [gt_ideas.md](gt_ideas.md) problem B. Its current labels (trajectories, QoIs, H, fault bus) do not include CCT or no-outcome, so a CCT label must be added. Global attention is justified in [gt_ideas.md](gt_ideas.md) section 3.3. An MPNN may match a GT on 37 buses, so the baseline comparison is required.
- No transient-stability graph transformer found. Treat as a gap.

### 3.8 Level 7: subset simulation

- Au and Beck (2001), subset simulation [verify]. To download (lit section 8, item 10).
- No CCT application found yet.

### 3.9 Reference: polynomial chaos expansion

- Liu, Wang, Wang, "A Sparse Polynomial Chaos Expansion-Based Method for Probabilistic Transient Stability Assessment and Enhancement", arXiv:2206.04244 (2022). Probabilistic CCT under uncertain inputs, with no tail weights. Direct competitor for our aleatoric CCT distribution.

### 3.10 No-outcome physics (H1)

- Shenoy, Ajeyemi, Abdelgalil, Cavraro, Dall'Anese, Poveda, "On the Stability of Power Systems with AI Data Centers: A Multi-Equilibrium Switched DAE Framework", arXiv:2610.16768 (2026). Data-centre load switching between equilibria. Theoretical counterpart to the fold explanation of no-outcome (H1). Read first.
- Chertkov, "When Gigawatts of Computational Load Disappear: Cycle-Space Certificates for Grid Synchronization and Transient Stability", arXiv:2609.27989 (2026). Certificates for sudden load loss. Analytical.
- Internal: [ida_ic_issue.md](ida_ic_issue.md). Simulation failures as a physical no-outcome (H1); a hypothesis, not a proof.

### 3.11 Surrogates in decisions and scaling

- Garcia, LoGiudice, Parker, Bent, "Transient Stability-Constrained OPF: Neural Network Surrogate Models and Pricing Stability", arXiv:2502.01844 (2025). Surrogate used inside a decision problem, not only for prediction. Metric is frequency nadir on a 37-bus Hawaii case, not CCT.
- Shen et al., "Scalable Neural Dynamic Equivalence for Power Systems", arXiv:2309.16950 (2023). Neural dynamic equivalents to reduce model size. External-system surrogate for the 140-bus NPCC case; error is under 1% but grows for distant faults. A route to scaling beyond ACTIVSg200.

### 3.12 Simulator speed (not yet searched)

- The arXiv search for GridKit returned nothing, so cite the project documentation. Next search: "parallel transient stability", "GPU transient stability", "time-domain simulation speed-up".

### 3.13 Gaps and next searches

- Gaps (narrowed): (i) importance sampling for CCT tails with a transient simulator (3.5); (ii) a joint size-location-fault design at grid scale (lit section 3.2); (iii) graph transformers for dynamic stability (3.7). None found.
- Application C: Almada et al. (3.5) screen worst-case faults for overloads, not for datacenter buses. No datacenter-bus variant was found in the searches so far.
- Confirm each gap with a full-text check before claiming novelty.
- Not yet searched: censored-data CCT methods (3.2), Saltelli design for Sobol' indices (3.3), fast time-domain simulation (3.12), and the GridKit paper or documentation.

[gt_ideas.md](gt_ideas.md) is an idea survey. It will be cut and augmented as the plan firms up.

## 4. Takeaways from full texts

Main results from the extracts in [dc-placement-papers/text](dc-placement-papers/text/). Numbers are from the body text. Relevance to our project is in section 3.

### 4.1 Rare events and importance sampling

- Owen, Maximov, Chertkov, arXiv:1710.06965 ([text](dc-placement-papers/text/arxiv_1710.06965.txt)): the ALOE estimator picks one event per sample and reweights, so it is unbiased for a union of events. On a 360-sided polygon test, relative MSE is $5.4\times10^{-4}$ vs 0.44 for pmvnorm. Not a CCT study.
- Arief et al., arXiv:2006.15722 ([text](dc-placement-papers/text/arxiv_2006.15722.txt)): Deep-PrAE gives certified bounds on tail probabilities, but the guarantee needs an orthogonally monotone failure set and Gaussian inputs. Naive Monte Carlo finds no failures in the test examples. No power-system tests.
- Arief et al., arXiv:2111.02204 ([text](dc-placement-papers/text/arxiv_2111.02204.txt)): in a 2D test with $\mu \approx 4\times10^{-24}$, CE underestimates the tail by about 50% while reporting under 5% relative error. The Deep-PrAE upper bound brackets the truth. Black-box tail estimates can be biased low without a visible error bar.
- Yan, Geng, Jiang, arXiv:2004.01369 ([text](dc-placement-papers/text/arxiv_2004.01369.txt)): on IEEE 9-bus, the boundary method reaches 100% accuracy with 117 samples (9.6 s), vs 500 for importance sampling and 90,601 for brute force. Loads vary uniformly within $\pm10\%$. No CCT values.
- Almada et al., arXiv:2602.12293 ([text](dc-placement-papers/text/arxiv_2602.12293.txt)): cross-entropy sampling of single-phase faults on IEEE 118-bus. Runtime is 3.8 to 6.6 times lower than Monte Carlo at the listed budgets; equal precision is not claimed. The target is overload exposure, and the noise model is not fitted to EMT data.
- Almada et al., arXiv:2611.20212 ([text](dc-placement-papers/text/arxiv_2611.20212.txt)): a linear stochastic swing surrogate is calibrated to ParaEMT on the reduced WECC 240-bus system. Over 329 lines, cross-entropy sampling gives 0.00272 vs 0.00290 for Monte Carlo at $\gamma = 10$ s, in about half the runtime. The target is overloads, not CCT.

### 4.2 Sparse PCE and surrogates for transient stability

- Liu, Wang, Wang, arXiv:2206.04244 ([text](dc-placement-papers/text/arxiv_2206.04244.txt)): on the WSCC 9-bus system with Gaussian loads, 30 LHS samples and 16 PCE terms match a $10^4$-sample Monte Carlo (mean error 0.16%), with a reported 320x speed-up. Tail accuracy is judged only at the 5th percentile.
- Chen et al., arXiv:2205.06576 ([text](dc-placement-papers/text/arxiv_2205.06576.txt)): a graph classifier with DAL pooling reaches 99.2% accuracy on IEEE 39-bus and the Polish 2383-bus. It falls back to time-domain simulation when unsure. Labels are stable or unstable; no CCT.
- Zhang et al., arXiv:2511.08610 ([text](dc-placement-papers/text/arxiv_2511.08610.txt)): MoE-GraphSAGE on IEEE 39-bus reaches 98.67% accuracy in under 3 s per run. Its margin labels are CCT-based, but no CCT values are reported, and several table values conflict with the text.
- Garcia et al., arXiv:2502.01844 ([text](dc-placement-papers/text/arxiv_2502.01844.txt)): a neural surrogate inside a transient-stability-constrained OPF on a 37-bus Hawaii case. Active sampling with 15,000 samples works where 100,000 random samples did not. The metric is frequency nadir, not CCT.
- Shen et al., arXiv:2309.16950 ([text](dc-placement-papers/text/arxiv_2309.16950.txt)): a neural dynamic equivalent of the 140-bus NPCC external system. Relative error stays under 1% across 108 test cases, but it diverges for faults far from the training buses.

### 4.3 Graph transformers and graph models

- Graphormer, arXiv:2106.05234 ([text](dc-placement-papers/text/arxiv_2106.05234.txt)): shortest-path attention bias. PCQM4M-LSC validation MAE is 0.1234 vs 0.1395 for GIN-VN. Benchmarks are molecular and graph-level; quadratic cost limits full 10k-bus graphs without sampling.
- GraphGPS, arXiv:2205.12454 ([text](dc-placement-papers/text/arxiv_2205.12454.txt)): hybrid message passing plus linear attention, scaling to graphs of up to 5,000 nodes. ZINC MAE 0.070. No power-grid or tail-probability tests.
- Exphormer, arXiv:2303.06147 ([text](dc-placement-papers/text/arxiv_2303.06147.txt)): linear-cost sparse attention from local, expander and virtual-node edges. Reaches 72.44 on ogbn-arxiv (169K nodes), below the 79.66 leaderboard best. Classification only.
- Even Sparser Graph Transformers (Spexphormer), arXiv:2411.16278 ([text](dc-placement-papers/text/arxiv_2411.16278.txt)): keeps 7.6% to 13.7% of edges at accuracy close to full Exphormer. Node classification only.
- GEN, arXiv:2401.01233 ([text](dc-placement-papers/text/arxiv_2401.01233.txt)): message-passing alternative, F1 7.7 points above the best MPNN on PascalVOC-SP. The elimination proof holds only for acyclic graphs, and ACTIVSg grids are cyclic.

### 4.4 Steady-state power-grid foundation models

- GridFM, arXiv:2407.09434 ([text](dc-placement-papers/text/arxiv_2407.09434.txt)): a GNN that reconstructs masked AC power-flow variables. Transient and dynamic stability appear only as a long-term extension.
- MxGPS, arXiv:2607.13763 ([text](dc-placement-papers/text/arxiv_2607.13763.txt)): steady-state state estimation and AC power flow on IEEE 14 to 300-bus cases, zero-shot. Power-flow error rises 39% under topology shift. No dynamic simulation.
- Physics-aware distillation, arXiv:2610.21833 ([text](dc-placement-papers/text/arxiv_2610.21833.txt)): a 20.1M-parameter GridFM is distilled to 0.62M parameters on a renewable-modified IEEE 118-bus case. Error falls by up to 48% against the untrained student. Steady state only.
- Droop-aware GridFM, arXiv:2609.23723 ([text](dc-placement-papers/text/arxiv_2609.23723.txt)): droop is modelled as algebraic setpoint relations. A two-bus PSCAD check gives 0.11% maximum steady-state error. No swing, rotor-angle or fault-clearing dynamics.

### 4.5 Power-system context

- NERC, "Incident Review: Considering Simultaneous Voltage-Sensitive Load Reductions" (published January 2025) ([text](dc-placement-papers/text/nerc_2024_large_load_loss.txt)): a lightning-caused fault sequence on a 230 kV line on July 10, 2024 produced six faults in 82 seconds, all cleared by protection. About 1,500 MW of datacenter load dropped on the customer side with no utility equipment tripping, and about 1,260 MW did not return for hours. This is direct evidence of voltage-sensitive datacenter load loss during cleared faults.
