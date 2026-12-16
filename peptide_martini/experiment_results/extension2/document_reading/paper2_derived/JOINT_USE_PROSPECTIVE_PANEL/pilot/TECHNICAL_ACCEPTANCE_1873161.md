# KWW/WKW A/p1 two-arm pilot: technical acceptance

2026-11-26 06:31Z. **Technical acceptance complete, not passed (FAIL); formal production is not released.** Both ring-distance populations of the short band fall short of the standard; in the middle band only the all-molecule population missed the line; the forecast sensitivity to the actual contact population also exceeds its line separately. The pilot's joint layouts were not read, and the original frozen rules were not changed, no new job was submitted, and nothing was extended or rerun.

[Item-by-item JSON](TECHNICAL_ACCEPTANCE_1873161.json) · [Acceptance entry point](accept_pilot.py) · [Fixed rules](PILOT_READ_RULE.md) · [Submission history](PILOT_STATUS.md)

## Endpoint and run health: passed

- Slurm `1873161 COMPLETED / 0:0`, 1 GPU actually occupied for 48 min 50 s (0.814 GPU·h, authorized cap 3). The original CPT of both arms are at 7,500,000 steps/15,000 ps; the 27 retrieved source files each match the cluster SHA-256, and the TPR, effective MDP and target-version build agree.
- Each arm has 1,501 native 10 ps XTC frames and 72 channels of pull distance and force, with complete endpoints and grid; the pull force at the start is 0, and the maximum distance error of the moving-wall formula is 0.000005 nm. An independent recomputation from 151 XTC frames of the distance between the two ring centres under periodic boundaries gave maximum differences all below 0.00052 nm (allowed 0.002 nm).
- The EDR of each arm has 15,001 frames, with all 48 terms per frame finite and box lengths and volumes positive. Mean temperature over 10–15 ns: short band 303.022 K, middle band 302.995 K; pressure, box-length, force and energy distributions are in the JSON. No LINCS, SETTLE or fatal errors were found.

## 10–15 ns ring distance and contact coverage: not passed

51 registered time points, 100 ps grid. Contacts follow the parent system's AA-C M3 mapping and the 0.60 nm site criterion, retaining only whether unlike molecular pairs are in contact. The primary read agrees item by item with an independent projection and an exhaustive periodic-distance enumeration (19,584 molecular pair–time-point determinations over the 2 arms); in addition, 1,152 items were checked with the registered implementation on the six original parent states.

| Fixed check | Short band [0.50, 0.65) nm | Middle band [0.85, 1.00) nm |
|---|---:|---:|
| All molecule–time points in band ≥90% | **920/1,224 (75.16%, not passed)** | **1,101/1,224 (89.95%, not passed)** |
| Contacting unlike molecular pair–time points in band ≥90% | **736/956 (76.99%, not passed)** | 1,173/1,279 (91.71%) |
| Out of band by more than 0.02 nm, molecules/contacts each ≤1% | 1/1,224; 2/956 | 2/1,224; 1/1,279 |
| Total in-band contacts ≥200, each 1 ns block ≥20 | 736; blocks 107/107/147/173/202 | 1,173; blocks 245/233/234/221/240 |
| Contacts outside the old support [0.50, 1.20) nm ≤0.5% | 1/956 (0.10%) | 0/1,279 |

Both arms have enough contacts. The main problem in this round is leakage past the upper side of the short band: 219 unlike contact records fall at 0.65–0.70 nm; even when both edges are widened by 0.002 nm for a sensitivity check only, the short band has only 767/956 records in band. The middle band's all-molecule time points are 1 short of the fixed threshold; the verdict is not changed by rounding.

## Forecast design: not qualified

Using the fixed binned responses of the six old natural trajectories, only reweighting by the pilot's unlike-contact distance histogram was done; the pilot layouts were not read. Relative to the old wide-band reference of +3.597 percentage points, the possible shift of the six-parent aggregate is **+1.029 to +1.134 percentage points**; together with the six leave-one-out aggregates, the worst absolute shift is **2.200 percentage points**, exceeding the fixed 1.0-point gate. An independent recomputation with XTC ring-distance binning still exceeds the gate (six parents +1.015 to +1.224, worst 2.298 points). This is the sensitivity of the forecast to the actual distance population, not an intervention response or a confidence interval.

**Disposition:** keep this record; do not relax the definitions, do not resubmit, and do not modify the main manuscript on this basis. The current setup did not produce a short/middle-band contrast that fits the original forecast closely enough; whether the forecast itself is correct was not tested. If a design change is evaluated separately, first use existing data to confirm that the new distance ranges can still distinguish the competing forecasts, then decide whether to apply for another pilot.
