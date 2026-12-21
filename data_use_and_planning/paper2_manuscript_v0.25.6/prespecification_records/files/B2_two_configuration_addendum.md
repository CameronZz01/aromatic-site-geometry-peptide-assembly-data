# KWW/WKW two-configuration intervention | Cross-configuration comparison clauses (final v1.0)

Status: frozen. ROOT (Codex /root) independently reviewed and approved the execution line's two-configuration clauses v0.3. This document takes effect together with this package's pre-read note for the primary read and the topology supplement page; all quantitative scales are in percentage points.

## 0. Three quantities, each with its own denominator

| Quantity | Definition | Denominator | What it answers |
|---|---|---|---|
| ΔM | Joint-layout share, short arm minus middle arm; one per configuration | Contacting KWW–WKW molecular pair–time points | In this configuration, whether the operation changes the composition of contacting interfaces |
| D | ΔM(AA-F) − ΔM(AA-C) | Same as above | Whether the responses of the two configurations differ |
| Difference in ΔS | Proportion in which both KWW sites contact the same WKW, short arm minus middle arm, AA-F minus AA-C | **All possible** KWW–WKW pair–time points | Whether the increments in KWW's own occupancy are similar in the two configurations |

The three are not interchangeable. A positive ΔM says nothing about the sign of D; an interval of D containing zero does not show that ΔS is similar.

## 1. Primary comparison

The primary quantity of each configuration is unchanged: ΔM, original primary window, six parent starts equally weighted. When both configurations are produced, **the cross-configuration primary comparison is D**; the starts of the two configurations are independent of each other, so the Welch 95% interval [L, U] is used.

Interpretation takes the first condition satisfied, in order (fixed Δ* = 5.5 points; about half the model difference of the first pair, this is the operational tolerance of this package. Judge in order using the unrounded interval and the strict inequalities below):
0. Not interpretable: either configuration fails the completeness condition of Section 5;
1. Convergent: −Δ* < L and U < +Δ*;
2. Apart: L > 0;
3. Reversed: U < 0;
4. Unresolved: all other cases.

- Do not use "one significant, the other not significant" to judge that the two differ; do not use an interval containing zero to prove convergence.
- **Δ* is an operational tolerance and governs only the single label "convergent"**: write convergent only if the whole interval lies within ±Δ*. "Apart" and "reversed" only state that the direction of D has been resolved, **not that the difference between the two exceeds Δ***; the wording is "the difference between the two responses is X [L, U] points", not "they differ by more than 5.5 points". δ (ΔM of a single configuration), Δ* (D) and ε (difference in ΔS) each govern their own quantity and are not applied to one another.
- **D and R are written item by item**: if D is clear and the cross-configuration difference of R is unresolved, or the reverse, write each as it is; do not judge the two questions together as unresolved. R and the class shares are shown whether or not they have the same sign as in the first pair.
- The natural band difference of AA-C is not resolved (+4.35 [−9.17, +17.88], three positive, three negative). The Welch interval of D's own natural reference, +9.73, also contains zero; the result for D is not written as "confirming" or "overturning" an established natural difference.
- References: 0; difference of the natural band differences +9.73 [−3.84, +23.31]; controlled value of the first pair +11.01 [+6.97, +15.05].

## 2. What this design can reach (scenario arithmetic, not a probability judgment)

With six paired differences each and an AA-F standard deviation of 4.08: if the between-start standard deviation of AA-C is like that of the first package's original primary window (2.87), the half-width is about 4.5 points, a disagreement as large as the first pair's can be judged "apart" about 98–100% of the time, and when the two are actually identical "convergent" can be judged about 37% of the time; if it is like that of the first package's shifted window (7.37), the half-width is about 7.6 points, corresponding to about 69–79% and 2%. The spread of AA-C under bias is unknown; a single-start pilot cannot measure it. **This design can detect a disagreement as large as the first pair's, but can hardly confirm convergence.**

## 3. Direct comparison needed to retest "similar own-occupancy increments, different partner interfaces"

- ΔS: six paired differences per configuration; the difference between the two uses the Welch 95% interval [L_S, U_S].
- "Similar" requires a scale ε given in advance (fixed ε = 1.0 percentage point, with all pairing opportunities as the denominator, meaning that the difference in increments is within one case per hundred opportunities; the first pair's two increments are +2.53 and +2.91). Its practical meaning: the difference between the two increments does not exceed about four tenths of a single configuration's increment in the first pair.
- Three-way rule:
  1. Similar: −ε < L_S and U_S < ε;
  2. Not similar: U_S < −ε or L_S > ε;
  3. Unresolved: all other cases, including exactly touching the boundary; unrounded values are used.
- Only when "D judged apart" and "ΔS judged similar" hold simultaneously is it written “the changes in own occupancy of the two are similar within the specified scale, and the joint-layout response is higher in AA-F”. To write “both increase”, the lower bounds of each configuration's own six-parent paired ΔS interval must both be greater than zero; to claim that the difference exceeds 5.5 points, the whole D interval must lie beyond that bound, on one side of it. Other combinations are written according to their respective labels and are not merged into one sentence.
- KWW two-site use within contacts and its arm difference are reported alongside (in the first pair this item was not similar between the two: +10.6 vs +24.5).

## 4. Side-by-side readings

- The class shares of the topology final version, the second-ring participation after bridging R, the conditional participation b, and their cross-configuration differences (Welch intervals) are all descriptive only, and are not promoted to primary judgments because of the first pair's results.
- ΔR refers to short minus middle within each configuration; ΔR_F−ΔR_C is listed separately and does not replace the former.
- **The ring-distance distribution actually realized in each arm of the two configurations** (contacting records, 0.05 nm per bin), together with a reference obtained by reweighting, according to that distribution, the supported per-bin joint shares in the common reference domain of the respective natural boxes, is reported along with D. The two configurations use the same set of nominal distance bands, but the realized distributions can differ: in the AA-C A/p1 technical pilot, 55% of the contacting records of the short arm fell in 0.70–0.75 nm. When D is not zero, this item lets readers see how much the contrasts realized by the two configurations differ; it is descriptive only and is not used to correct D.

## 5. Completeness and reading order

- The primary-judgment condition for each configuration is: both arms complete for all six parent starts, and primary-window geometric coverage passing according to Section 3 of the pre-read note for the primary read. If either configuration fails, D and the difference in ΔS are recorded as not interpretable; a descriptive table of five parent starts is not used as a substitute, and starts are not removed to make the set complete.
- After the technical disposition of all prespecified items of both configurations has been closed, the available layouts are read in the same batch; do not read one configuration first and then decide whether to read the other.
- Whether AA-C is produced and whether AA-C is read are not conditional on the sign of the AA-F results.
