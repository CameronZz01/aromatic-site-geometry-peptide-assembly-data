# KWW/WKW two-configuration intervention | Bridges and second-ring participation (topology final v1.0)

Status: frozen. ROOT (Codex /root) independently reviewed and approved the execution line's topology supplement v0.2. The masks, criteria and summary units are retained; the historical values of the natural boxes of the first and second pairs have already been exposed, and this document does not change their evidential status. All are shown regardless of direction; they do not replace the primary judgment.

## 1. Sites and six classes (only registered site edges are used; each contacting unlike molecular pair–time point belongs to exactly one class, and the class shares sum to 1)

The operated peptide is denoted X, the partner Y; the mask bit is 2·s_X+s_Y. Sites retain their sequence-position identity: for KWW, Trp2 (site 0) and Trp3 (site 1); for WKW, Trp1 and Trp3; for WFD, Trp1 and Phe2; for WDF, Trp1 and Phe3.

| Class | Mask | Meaning |
|---|---|---|
| Single edge | 1, 2, 4, 8 | One site edge |
| One-sided strict dual on the X side (SDX) | 5, 10 | One ring of Y (5: site 0; 10: site 1) simultaneously contacts both rings of X; the other ring of Y makes no contact |
| One-sided strict dual on the Y side (SDY) | 3, 12 | One ring of X simultaneously contacts both rings of Y; the other ring of X makes no contact |
| Two edges without a shared endpoint (NB) | 6, 9 | Each side uses two rings; no ring bridges both rings of the other side at the same time |
| Three edges (E3) | 7, 13 (bridging ring of Y is site 0); 11, 14 (site 1) | One ring of Y simultaneously contacts both rings of X, and the second ring of Y also contacts one X ring |
| Four edges (E4) | 15 | Both rings of Y simultaneously contact both rings of X |

## 2. Two conditional proportions (different denominators, reported separately)

- **Second-ring participation after bridging, R** = (E3+E4)/(SDX+E3+E4): when one Y ring already bridges both X rings simultaneously, the proportion in which the second Y ring is also present. It asks only about interfaces that are already bridged.
- **Conditional participation b** = (E3+E4+NB)/(SDX+E3+E4+NB): when X already uses both sites, the proportion in which Y also uses two. It asks about all X two-site contacts. This is the b in the earlier four-cell table.

## 3. Summary rules

- The unit is the parent start. For each parent start, each window and each state (the two arms of the intervention boxes; the two ring-distance bands of the natural boxes), first compute the class shares and R, b from the counts; the state difference (short minus middle, or near minus far) is taken by subtraction within each parent start; then the parent starts are weighted equally, giving the mean, the 95% t interval and the signs over starts.
- If the denominator of a parent start in a given state is zero, R or b is recorded as "not estimable" and is not filled with zero; when one band of a natural box has fewer than 100 contact records, that band of that parent start is not counted. Cells with fewer than 5 computable parent starts are marked "insufficient support". A parent counts as pairable only if both arms are estimable; intervals over only five parents must state n and the reason for the missing parent, are descriptive only, and cannot replace ΔM, D or ΔS, which require six parents.
- The two windows (10.0–299.0 ns, 310.0–599.0 ns) are shown side by side; configuration differences use Welch.

## 4. Two identity tables, not computed together

- **Table A (unit: molecular pair–time point)**: SDX and E3 are each split into two cells by the identity of Y's bridging ring; E4 is a separate cell, "both rings bridge", counted only once. Proportions of all contacting records.
- **Table B (unit: bridging-ring event)**: SDX and E3 each contribute one event, E4 contributes two (one for each of Y's two rings). Report the shares of events over the identities of Y's two rings. Event counts are not treated as contact shares.

## 5. Scope of the natural-box references (v0.2 already has a dated attachment; not recomputed)

KWW/WKW natural boxes, four cells (KWW-rich, KWW-minority × AA-C, AA-F), wide short band [0.50, 0.75) vs middle band [0.85, 1.00); alongside, the first pair: WFD/WDF intervention boxes (near arm vs separated arm) and WFD-rich natural boxes (<0.60 vs [0.70, 0.95)). These are all data that have already been read; the values are references, not a forecast registration for the KWW/WKW intervention, and no direction is prespecified.

## 6. What is not done

No "positive response/within tolerance/reversed" labels are given from these quantities; time windows, ring-distance bands or denominators are not changed because of them; the layouts of the pilot are not read.
