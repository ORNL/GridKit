question about UC: 
assume, we already decided about the dc location and size. i.e., set up our problem. then to incorporate UC draws we need one distribution of UC decision with that dc and one without it, correct? i.e., run a year of UC PCM in two cases (w and wo) and build empirical distributions from 2x8760 decision vectors. correct? suggestions?
# Unit commitment distribution for aleatoric sampling

Scope: planning notes for obtaining a UC distribution for the datacenter placement study. Start with ACTIVSg200, then ACTIVSg2000. Working directory: `uc/`.

Model: network-constrained day-ahead UC (DCPPowerModel) from the start. No capacity-only arm.

## Reference code

Copied into `uc/` from `/home/isatkaus/projects/hpcapps/msoc-kestrel/sienna-ops/secure-sienna/` (RTS-GMLC, different case; for context only):

- `README.md`: two-stage workflow (build and serialize, then run).
- `build_and_serialize.jl`: builds the DA and RT systems and serializes them to JSON and HDF5.
- `run_RTS_UC-ED.jl`: DA UC (`ThermalStandardUnitCommitment`, `DCPPowerModel`, HiGHS with `mip_rel_gap` 0.02) followed by RT ED (Ipopt). We need the DA UC only.

The Julia project files (`Project.toml`, `Manifest.toml`) are not copied. Use the secure-sienna environment.

## Where we are

- Current design (`aleatoric-1/-2`, `faultscreen-2`): UC is not solved. Per hour, the sampler sets a feasible band (lower bound: capacity covering net load + 10% reserve; upper bound: committed minimums <= net load), then picks fixed positions in the band ranked by generation cost. UC is fixed on baseline net load and not re-committed when the datacenter is added.
- Measured in the earlier phase: 0 of 8760 hours have no feasible commitment; typically about 20 feasible levels per hour (min 10, max 25); choosing among them moves inertia by a median 1.65x at fixed net load.
- Pilot result that motivates this plan: in aleatoric-1, 356 of 800 sited runs are dispatch failures (`LOCALLY_INFEASIBLE`), and 273 of those are at 300 or 400 MW. The 300 and 400 MW sizes rarely reach dynamic simulation, so the current design says little about them.

## 1. What we need

A distribution over commitment states `u` (which thermal units are on, and their dispatch band), used as a sampled input alongside hour, datacenter bus and size, fault and ZIP mix.

Two questions, to be split:

- **Siting:** where to place a fixed size. Needs a UC distribution per hour; the matched-pair design (same UC across buses) is useful here.
- **Sizing:** how much can be placed. Needs adequacy first: for each size, the share of hours with a commitment that can serve the load plus the datacenter. This is a cheap, dynamics-free screen and sets the size range for dynamic runs.

## 2. Empirical UC from a year of simulation

Option A (proposed first step): run a year-long network-constrained DA UC on ACTIVSg200 with Sienna (PowerSimulations, DCPPowerModel), using the case's `gencost` and ramp data and a reserve requirement. The reference uses 24-hour DA horizons, so the year is 365 daily solves giving 8760 hourly commitment vectors. Store the commitment and dispatch per hour.

Limitations to record:

- One deterministic UC per hour. The empirical distribution then reflects hour-to-hour variation only, not the spread of feasible commitments the band captures (about 20 per hour). Use it as a check on the band, not as a replacement.
- The Sienna install has blocked before (see `pm_utils.py`: Sienna-Ops 1.12.5 hangs on `println(VERSION)` in a clean env). Resolve that before relying on it.
- Reserve, must-run and voltage-support units must be set explicitly. The reference DA template has no reserve requirement. The 200-bus design left one voltage-controlling machine ([datacenter_load_uq_plan.md](datacenter_load_uq_plan.md)).
- The reference uses HiGHS with `mip_rel_gap` 0.02, so each UC is within 2% of optimal. Record this with the results.

Option B: keep the band as the sampler and use the year-long PCM only to validate that the band contains the commitments the PCM chooses.

## 3. Conditioning on net load

Yes, conditional. The campaigns already stratify hours into net-load quintiles. Plan:

- Estimate `P(u | net-load bin)` from the year-long run (or the band, under option B).
- Sample hours within bins, then draw `u` from the conditional.
- Decide whether the condition is baseline net load or net load including the datacenter. Current design uses baseline; see point 4.

Use: the conditional gives the operating-condition input to the dynamic campaign. The quintile weights reweight results to the true load distribution.

## 4. Order of UC draw and datacenter placement

Options:

| Option | UC drawn on | Pros | Cons |
|---|---|---|---|
| A. Current | baseline net load, then add datacenter | matched pairs; isolates the datacenter effect | overstates infeasibility at large sizes; no operator response |
| B. Re-commit | baseline + datacenter | realistic operator response; removes most dispatch failures | matched pairs break; UC effect mixed into datacenter effect |
| C. Two-stage | adequacy: re-commit per size; dynamics: fixed UC on the feasible subset | keeps matched pairs for siting; makes 300/400 MW informative for sizing | more runs; adequacy stage is a new output |

Proposed: C. Siting uses fixed UC (matched pairs). Sizing uses re-commit for adequacy. Dynamic runs at 300 and 400 MW only where adequacy passes.

## 5. Literature check (not yet done)

Status: no search has been run. Items to check before deciding:

- How PCM-based UC enters dynamic or stability-constrained placement and hosting-capacity studies, especially for large loads.
- Whether published dynamic studies use a single deterministic UC per hour or a sampled set.
- Sienna-based scenario studies from NREL that use year-long UC.

Working assumption until checked: keep the feasible band as the main sampler; add the empirical UC as a validation and sensitivity.

## Plan

1. Resolve the Sienna install (see `pm_utils.py` note), reusing the secure-sienna environment. Verify a single-hour DA UC solve on ACTIVSg200.
2. Run the 8760-hour PCM on ACTIVSg200. Save commitment and dispatch per hour under `uc/`.
3. Compare the PCM commitment with the band for each hour: is the PCM choice inside the band? Record the hit rate.
4. Estimate `P(u | net-load bin)` from the PCM and from the band; compare inertia and net-load bins.
5. Adequacy screen: for sizes 50 to 400 MW, the share of hours with a feasible commitment after re-commit, at each bus.
6. Decide the sizing design (option C) from step 5, then extend steps 1 to 5 to ACTIVSg2000.
7. Literature check (section 5) in parallel with steps 1 to 3.

## Decisions needed

- Split the study into siting and sizing questions? (Proposed: yes.)
- Accept option C for sizing, keeping matched pairs for siting?
- Is the Sienna PCM worth the install effort, or is the band plus a validation sufficient for the first paper?
