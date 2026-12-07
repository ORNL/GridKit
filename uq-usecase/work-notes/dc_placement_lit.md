# Datacenter placement: literature and research framing

Scope: general literature review and research framing for the dynamic datacenter placement study. The UC question is paused; see [uc_distribution.md](uc_distribution.md) for the parked notes.

Status: planning draft. Literature searches were run on 2026-12-01 using arXiv abstracts only; full texts are not yet read. Items marked **[verify]** need a source or a full-text check before they go into the report.

## 1. Goal and research question

> **Research question SD (stability degradation): how does stability degrade for a given datacenter bus and size, as fault location and operating conditions vary?**

The outputs are the CCT distribution and the no-outcome rate, conditional on bus, size, fault and condition.

Method: use GridKit as a fast dynamic simulator. The research contribution is the sampling method, which makes the study affordable on large grids. The study is UQ: aleatoric UQ first (fault, load, IBR and inertia are random inputs with stated distributions), epistemic UQ later (model and parameter uncertainty, as an outer loop). We start with plain Monte Carlo and stratified designs, then add importance sampling: cross-entropy, then cost-function IS with a feature score, then a GNN application (surrogate-guided design, control variate, or cost-function IS). A graph transformer and subset simulation are later options. The full ladder and the order of use are in [question_sd.md](question_sd.md#22-sampling-ladder) section 2.2. The applications in section 2 set the outputs we report.

## 2. Applications of question SD

We answer SD with applications A, B and C in mind. All of them use the same stability model and sampling design.

| Application | Who asks it in practice | Question it answers | Output | Fit to our data |
|---|---|---|---|---|
| A. Where to place | Developers, utilities (interconnection) | Which bus is most vulnerable at a fixed size | Ranking of buses | Siting campaign (fixed size, matched pairs) |
| B. How much at a bus | Utilities (hosting capacity) | Largest size that keeps stability at a bus | Largest size that keeps stability | Sizing campaign; adequacy issue at 300 and 400 MW |
| C. Worst-case (black-hat) screening | Grid security teams, planners | Which faults and conditions make a given bus and size most vulnerable | Worst-case fault and condition set | Fault screen and tail sampling ([question_sd.md](question_sd.md#22-sampling-ladder) section 2.2) |

Question SD is not a row: every row uses it.

Practice notes:

- Siting is set mainly by power and schedule, not by a stability study. Industry site-selection guides rank deliverable power at a named point of interconnection, queue position and energisation date above land, tax and fibre. These are vendor and consultant guides, not peer-reviewed. **[verify]** Replace with a utility or RTO source. **Takeaway:** deliverable power and queue position fix the site first, so a stability study checks a given site rather than choosing one.
- Interconnection screening checks steady-state thermal and voltage limits first. Dynamic data is now requested for large loads: Dominion Energy Virginia's April 2026 requirements ask for voltage and frequency performance, disconnect thresholds, reconnection method and delay, and the share of load that could transfer to other facilities (reported by Public Evidence, citing Dominion's planning criteria, pp. 111-112). **[verify]** Read the Dominion document. **Takeaway:** dynamic data (voltage and frequency response, disconnect and reconnection settings) is already requested, so our load model must expose these parameters.
- Hosting capacity practice is steady-state. The EPRI DRIVE method for distribution feeders uses steady-state voltage and thermal limits. Ren et al. (arXiv:2609.03030, 2026) argue that steady-state planning alone can overestimate feasible data-centre capacity, and that ride-through limits change both total capacity and its allocation across buses. This is one preprint. **[verify]** Dynamic hosting capacity is not yet a standard method; check standards and utility guides. **Takeaway:** steady-state limits can overstate data-centre capacity, so ride-through should enter the hosting-capacity calculation.
- The 10 July 2024 event (Eastern Interconnection) is documented in [NERC's incident review](dc-placement-papers/nerc_2024_large_load_loss.pdf). A 230 kV lightning-arrestor failure led to a permanent fault and three auto-reclose attempts, giving six faults in 82 seconds. About 1,500 MW of data-centre load was disconnected on the customer side, not by utility equipment. Most of the sustained loss (about 1,260 MW) came at the third voltage depression, when a data-centre scheme that counts three voltage disturbances in one minute transferred load to backup power until manual reconnection. NERC states that the grid has been planned for generation losses, not simultaneous load losses of this size, and recommends requiring dynamic response models of large loads in interconnection requirements. The location (Northern Virginia) and the FERC filing details (60 load points, 25 substations) come from secondary sources only; **[verify]** them against the FERC docket. **Takeaway:** the large loss came from load-side transfer on repeated voltage dips, so the study must include fault sequences with reclosing, not only single faults.
- **Implication:** siting is largely fixed before any stability study. Question SD (how stability degrades for a given bus and size) fits this better than an optimal-placement claim for A.

Recommendation: keep SD as the research question. Present A and B as a siting map and a sizing curve, and C as a worst-case screen. All three come from the same stability model, so the paper answers one question with three uses.

## 3. Literature review by application (A, B, C, SD)

Each application (3.1 to 3.3) lists its papers, its research status, and a preliminary verdict on whether it is research-worthy. SD (3.4) is the umbrella; its literature is in [question_sd.md](question_sd.md#3-literature-review) section 3.

Searched arXiv on 2026-12-01 with seven queries (data-centre transient stability, CCT importance sampling, GNN transient stability, hosting capacity, importance sampling in power systems, Monte Carlo CCT, surrogates for security assessment). Only the search-result abstracts were read, and they are truncated. Read each full paper before quoting numbers. Most hits are 2025-2026 preprints and are not peer-reviewed unless noted.

### 3.1 Application A: where to place

- Ren, Sun, Teng, "Hosting Capacity Assessment of Data Centers with Voltage Ride-Through Capability in Power Systems", arXiv:2609.03030 (2026). Ride-through limits change how capacity is allocated across buses, so the bus ranking can differ from steady-state limits. Also cited under 3.2.
- Kwon, Mukherjee, Adetola (PNNL), "Operational Risks in Grid Integration of Large Data Center Loads", arXiv:2510.05437 (2025). Stability assessment and sensitivity studies on data-centre loads. **[verify]** whether location is varied across buses.

Gap: no paper ranks buses by dynamic vulnerability at a fixed size. Siting is largely set before a stability study (section 2), so A is reported as a siting map. **Verdict (preliminary):** weak as a standalone question; keep it as a siting map from the SD output.

### 3.2 Application B: how much at a bus

- Ren et al., arXiv:2609.03030 (2026). Hosting capacity with a ride-through constraint. Direct analogue to B.
- Shenoy, Ajeyemi, Abdelgalil, Cavraro, Dall'Anese, Poveda, "On the Stability of Power Systems with AI Data Centers: A Multi-Equilibrium Switched DAE Framework", arXiv:2610.16768 (2026). Data-centre load switching between equilibria. Theoretical counterpart to the fold and no-outcome explanation (H1). Read first.
- Kundu et al. (PNNL), "Managing Risks from Large Digital Loads Using Coordinated Grid-Forming Storage Network", arXiv:2508.11080 (2025). Storage-based mitigation of large digital-load risk. Relevant if it changes the size ceiling at a bus.

Gap: none of these samples size, location and fault jointly at grid scale. Dynamic hosting capacity is less standardised than steady-state **[verify]**; check whether these papers use dynamic simulation or steady-state limits only. **Verdict (preliminary):** worth pursuing. Ren et al. is the direct comparison; the contribution is the joint size-location-fault dimension with transient simulation.

### 3.3 Application C: worst-case screening

- Almada, Pagnier, Goldshtein, Kazi, Chertkov, "Real-Time Dynamic N-1 Screening: Identifying High-Risk Lines and Transformers After Common Faults", arXiv:2602.12293 (2026). Cross-entropy importance sampling over single-phase faults, with a linear stochastic swing model. Reports orders-of-magnitude speed-up over brute-force Monte Carlo on IEEE 118-bus. Closest method match to our tail question, but the target is overload, not CCT.
- Almada et al., "Counterfactual Screening of Rare Secondary Overloads in Power Grids with a Stochastic Surrogate for Electromagnetic Transient Simulations", arXiv:2611.20212 (2026). Same cross-entropy importance sampling, with the surrogate calibrated offline from EMT runs. Shows that the surrogate and the sampler can be separated.
- Owen, Maximov, Chertkov, "Importance Sampling the Union of Rare Events with an Application to Power Systems Analysis", arXiv:1710.06965 (2017). Variance bounds for importance sampling on unions of rare events, motivated by grid reliability (phase-difference violations). Relevant when the tail has several failure modes.
- Arief et al., "Deep Probabilistic Accelerated Evaluation", arXiv:2006.15722 (2020; extended version arXiv:2111.02204). Learned importance-sampling proposals for black-box safety-critical systems. Relevant when the simulator is a black box, as GridKit is for us.
- Chertkov, "When Gigawatts of Computational Load Disappear: Cycle-Space Certificates for Grid Synchronization and Transient Stability", arXiv:2609.27989 (2026). Certificates for sudden load loss, a worst-case event. Analytical, not a sampling method.

Gap: no paper applies importance sampling to CCT tails with a transient simulator. Almada et al. target overloads with a linear surrogate. **Verdict (preliminary):** worth pursuing. The method space is crowded, but the CCT-tail target is open.

### 3.4 Question SD (umbrella)

SD is the umbrella for A, B and C: the same stability model and sampling design answer all three. Its literature is organized by rung of the sampling ladder in [question_sd.md](question_sd.md#3-literature-review) section 3, not by application.

**Verdict (preliminary):** the main question. Data-centre dynamic modelling and ride-through are active; surrogates for TSA exist; no transient-stability graph transformer was found. The gaps are listed in [question_sd.md](question_sd.md#313-gaps-and-next-searches) section 3.13.

### 3.5 Research status summary

| Question | Literature state | Open gap | Preliminary verdict |
|---|---|---|---|
| A. Where to place | Thin; siting set by power and schedule (section 2) | Dynamic bus ranking at a fixed size | Weak alone; use as a siting map from SD |
| B. How much at a bus | One direct preprint (Ren et al.); steady-state practice | Joint size-location-fault design at grid scale | Worth pursuing; Ren et al. is the comparison |
| C. Worst-case screening | Active for overloads (Almada et al.); black-box IS (Arief et al.) | CCT-tail importance sampling with a transient simulator | Worth pursuing; crowded method space, open target |
| SD (umbrella) | Active modelling and surrogates | Gaps for B and C, plus graph transformers for dynamics | Main question; review in question_sd section 3 |

Verdicts were written from abstracts and should be checked against the full texts in [dc-placement-papers/text](dc-placement-papers/text/), which cover the arXiv entries that have a PDF.

## 4. Question SD (moved)

The SD study now lives in [question_sd.md](question_sd.md). Section 1 there holds the scoping campaigns (completed). Section 2 holds the CCT tail estimator and sampling ladder. Section 3 is the literature review, organized by ladder rung.

## 5. Our pilot results, as framing input

From the campaign tables (read-only, no new runs):

- aleatoric-1 (840 runs; 40 conditions per size): 439 with CCT (52%); 356 dispatch failures; 45 simulation failures. Of the 356 dispatch failures, 273 are at 300 or 400 MW. Simulation failures are at 200 MW (40) and 300 MW (5). Source: [slides.md notes, slide 6](tex-report/slides.md).
- faultscreen-2 (3,400 runs; 100 conditions; 17 fault locations at 100 MW): 3,170 with CCT (93%); 230 no outcome, all in simulation. Fault location matters: bus 66 accounts for most failures in the earlier analysis. Source: [datacenter_load_uq_plan.md](datacenter_load_uq_plan.md).
- Simulation failures (IDA initialisation) are most likely a physical no-outcome from a fold on the fault-on network, not a solver defect. This is a hypothesis (H1), not a proof; see [ida_ic_issue.md](ida_ic_issue.md).

Implications for the framing:

- The informative variation is fault location and operating condition, at moderate sizes. This is where CCT is computed.
- The 300 and 400 MW sizes are an adequacy issue (no feasible dispatch at a fixed UC), not a stability result. Keep them out of the stability claims until adequacy is settled.

## 6. Recommendations for proceeding

1. **Fix the research question** as SD (how stability degrades for a given bus and size), with A, B and C as applications. Write this in one sentence before any new run.
2. **Keep the CCT with censoring as the QoI.** It is already defined (bisection on [0.05, 0.5] s, tolerance 0.01 s) and fits survival methods.
3. **Use the fault screen to pick faults, then sample.** The fault-location effect is large; a two-stage design (screen all locations at a few conditions, then sample the locations that separate conditions) matches the existing campaigns.
4. **Stratify on size and location, weight on operating condition.** Keep the quintile stratification by net load; it reweights to the true distribution.
5. **Add importance sampling for the tail only after the baseline is set.** Target low-inertia and high-stress conditions. Keep the weights so the reported probabilities remain unbiased.
6. **Build a surrogate for CCT from features (inertia, net load, datacenter bus and size, fault bus) once a few thousand runs exist.** Validate on held-out runs, with extra checks in the tail. A GNN is an option, not a requirement; start with a simple regressor and benchmark.
7. **Treat adequacy separately.** Report 300 and 400 MW as "not served at fixed UC" unless the UC question is reopened.
8. **Report speed.** Record time per run and per CCT bisection, so the sampling gain can be stated as runs saved for a fixed accuracy.

## 7. Open questions

- Which reliability or utility context does the study target (siting guidance, operator screening, or method)?
- Is GridKit's speed advantage against a reference tool measured, and on which case sizes?
- What accuracy in the failure probability is acceptable for the paper?

## 8. Papers: location and downloads

Local folder: [dc-placement-papers](dc-placement-papers/), relative to this file (full path: work-notes/dc-placement-papers/).

- PDFs: dc-placement-papers/arxiv_ID.pdf, 20 files, all downloaded from arXiv, plus dc-placement-papers/nerc_2024_large_load_loss.pdf (NERC incident review, downloaded by curl). IDs: 2602.12293, 2611.20212, 1710.06965, 2006.15722, 2111.02204, 2106.05234, 2205.12454, 2303.06147, 2401.01233, 2407.09434, 2607.13763, 2206.04244, 2004.01369, 2511.08610, 2205.06576, 2502.01844, 2309.16950, 2411.16278, 2610.21833, 2609.23723.
- Extracted text: dc-placement-papers/text/arxiv_ID.txt (pypdf; equations and figures are not reliable in the text).

Papers to download (not on arXiv or not yet accessed). Save to dc-placement-papers/:

1. Rubinstein and Kroese, *The Cross-Entropy Method* (Springer, 2004). Needed for [question_sd.md](question_sd.md#35-level-4-cross-entropy-importance-sampling) section 3.5, level 4 [verify].
2. Bucklew, *Introduction to Rare Event Simulation* (Springer, 2004). Background for levels 4 and 5.
3. Owen, *Monte Carlo theory, methods and examples* (online book). Optional; background for the estimator.
4. GridKit paper or documentation. Needed for the GridKit citation and section 7 speed question.
5. Done: NERC incident review, saved as nerc_2024_large_load_loss.pdf (text in text/). Source for the section 2 event bullet.
6. EPRI hosting-capacity reference. Needed for the section 2 [verify] claim.
7. Journal versions of Almada et al. (arXiv 2602.12293 and 2611.20212), if published. Check the venue; the arXiv versions may differ.
8. Censored-data (Kaplan-Meier) CCT papers. Needed after the search in [question_sd.md](question_sd.md#32-level-1-baseline-monte-carlo-and-censored-cct) section 3.2 is done.
9. Dominion Energy Virginia large-load interconnection requirements (April 2026). Needed for the section 2 [verify] claim. URL not yet found.
10. Latin hypercube (McKay et al., 1979), subset simulation (Au and Beck, 2001) and random forests with permutation importance (Breiman, 2001). Needed for [question_sd.md](question_sd.md#33-level-2-stratified-designs-and-factor-screen) section 3.3, levels 2, 3 and 7 [verify].
