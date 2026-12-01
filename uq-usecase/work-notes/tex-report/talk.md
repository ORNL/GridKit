# Speaker Notes for Datacenter Load and Transient Security Slides

## Slide 0: Datacenter Load and Transient Security: An Aleatoric UQ Pilot on GridKit

- note

---

## Slide 1: The Research Question

- note

---

## Slide 2: Glossary: Key Terms

- note

---

## Slide 3: The Illinois Synthetic Grid (ACTIVSg200)

- note

---

## Slide 4: Building One Operating Condition

- Left as synchronous machines, these 6 wind units would add a fixed **2,766 MW·s** of inertia.
- Feasible band per hour: lower bound is capacity to cover net load + 10% reserve; upper bound is committed minimums ≤ net load.
- At identical load and wind, inertia varies 1.56× across the band.
- Default grid loads (Z=1) shed during voltage sags and aid system recovery. Constant-power datacenter load (80% P component) keeps drawing, depressing voltage further and destabilizing recovery. This contrast—where datacenter actively harms recovery while default loads passively help—drives the CCT degradation observed across campaigns.

---

## Slide 5: Critical Clearing Time by Bisection

- note

---

## Slide 6: Sampling Space and Three Campaigns

- UC is fixed based on baseline net load; not re-committed for added datacenter. This enables matched-pair comparison across datacenter sizes and operating conditions, isolating the datacenter effect from UC variability. Larger loads may exceed committed capacity (dispatch failures recorded as "no outcome").
- Mean net load in highest quintile (q4) is ~1,660 MW; 400 MW is ~24% of that.
- Results are conditional on this UC sampling strategy. Applying real UC distributions is future work.

---

## Slide 7: Reading the Curves: Kaplan–Meier and Censoring

- note

---

## Slide 8: Risk by Net Load

- note

---

## Slide 9: Fault Screening: Which Faults Separate Operating Conditions

- A fault that every condition stays stable through past the 0.5 s cap looks the same everywhere, so it cannot separate them.
- Screening should precede future aleatoric campaigns: identifies active faults early, reducing full campaign cost and variance.

---

## Slide 10: Scaling to Texas: ACTIVSg2000

- note

---

## Slide 11: Parallel Execution on NLR HPC Cluster

- note

---

## Slide 12: Next Steps

- **Fault location** explains more than half of the variance (faultscreen-2: 4 of 17 faults separated conditions; 13 were flat/censored everywhere).
- **Net load** shows massive effect: risk P(CCT < 0.25 s) rises from 0.07 (lowest quintile) to 1.00 (highest); censoring drops from 83% → 0%.
- **Datacenter placement and size** are secondary; they affect dispatch feasibility and marginal risk changes.

---
