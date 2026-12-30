"""Print Section S55 with Tables S122 and S123."""
from pathlib import Path
import csv
D=Path(__file__).resolve().parent
def signed(v,dec=2):
    x=float(v)
    if abs(x)<.5*10**(-dec):return f'{0:.{dec}f}'
    return f'{x:+.{dec}f}'.replace('-','−')
def pct(r,col):return f'{100*float(r[col]):.1f}'
def table(headers,rows):
    def line(a):return '| '+' | '.join(a)+' |'
    return '\n'.join([line(headers),line(['---','---']+['---:']*(len(headers)-2))]+[line(x) for x in rows])
def appendix():
    with (D/'summary.tsv').open() as f: sums={(v['contrast'],v['mode']):v for v in csv.DictReader(f,delimiter='\t')}
    assert len(sums)==28 and all(int(x['n'])==6 for x in sums.values())
    parts=["""## S55. Comparing obstruction at common aromatic partner counts

### Design and population

We revisited the WFD comparisons in Section S50 after seeing the overall responses. We chose the strata, weighting rule, diagnostics and support flag before computing the peptide-level contrasts. The analysis uses the same 24 runs, not new simulations. For each of 432,000 peptide–frames (24 runs × 30 snapshots × 600 peptides), we counted the paths that cleared the target alone (s) and the paths that also cleared all neighbors (a). We used the rigid probe and 0.40 nm exclusion distance of Section S38. The 720 frame totals matched the original counts exactly. We reconstructed aromatic partner counts (U), all-bead component sizes and all-bead degrees on those frames and checked every value against the original contact graphs.

Our endpoint is the percentage of target-clearing paths obstructed by neighbors, B = 100 × Σ(s − a)/Σs. A peptide with no eligible path contributes nothing to either sum. The unit being standardized is an eligible path, not a molecule with equal weight. The probe can be obstructed by peptides outside the aromatic contact list.

Within each packing and contrast we formed cells by exact U, all-bead cluster size (1, 2–5, 6–20, 21–100, 101–200, 201–400 or 401–600) and successive 50 ns blocks starting at 50.5 ns. Each block contained five snapshots. We retained cells with at least five peptide–frames and at least one eligible path in each arm. For each cell we calculated B separately in the two arms. Each arm received the same cell weight, the smaller of the two eligible path counts divided by the sum of these minima. The weighted difference estimates a comparison on overlapping populations. It does not match molecules across trajectories.

**Table S122. Differences in conditional obstruction in restrained WFD.** All changes in B are in percentage points. Torsion denotes 5 minus 25 kJ/mol at a fixed target (nm); spacing denotes 0.80 minus 0.95 nm at a fixed coefficient (kJ/mol). Raw uses every eligible path. Selected restricts the analysis to qualifying cells with each arm’s own weights. Standardized uses the common weights. Intervals are individual two-sided 95% paired t intervals over six packing differences (5 degrees of freedom). The last column gives the range of means after leaving out one packing at a time."""]

    names={'RF':'Torsion, 0.95','RN':'Torsion, 0.80','D25':'Spacing, 25','D5':'Spacing, 5'}
    def est(r):
        return signed(r['estimate'])+' ['+signed(r['lo'])+', '+signed(r['hi'])+']'
    def loo(r):return signed(r['loo_min'])+' to '+signed(r['loo_max'])
    rows=[]
    for c,name in names.items():
        r=sums[c,'primary']
        rows.append([name,signed(r['raw']),signed(r['selected']),est(r),r['positive']+'/6',loo(r)])
    parts.append(table(['Contrast','Raw','Selected','Standardized [95% CI]','Positive','Leave-one-out'],rows))
    parts.append("""### Support and sensitivity

Retention is the fraction of an arm’s original eligible paths in qualifying cells. Overlap divides the sum of the cell minima by that arm’s original eligible count. We report the mean and minimum of these fractions (%) across both arms of all six packings. We flagged overlap below 50% in any arm as low. A positive mean difference on that subset cannot establish the size of the effect across the original population.

**Table S123. Sensitivity to the definition of shared strata.** The entries for retention and overlap give mean / minimum percentages. The last column gives the residual difference in mean cluster size (peptides), weighting by eligible paths within cells and common weights across cells. Block denotes 50 ns block alone; U and Size each add one variable to Block. Joint adds both. Degree also matches the exact number of all-bead neighbors. Frame replaces the block in Joint by the exact snapshot time. Exact replaces the size class in Joint by the exact cluster size. Each row uses six paired packings. These are alternative analyses of the same trials.""")
    labels=dict(time='Block',U='U',size='Size',primary='Joint',degree='Degree',frame='Frame',exact='Exact')
    rows=[]
    for c,name in names.items():
        for m,label in labels.items():
            r=sums[c,m]
            rows.append([name,label,est(r),r['positive']+'/6',pct(r,'retained_avg')+' / '+pct(r,'retained_min'),pct(r,'mass_avg')+' / '+pct(r,'mass_min'),signed(r['size_diff'],1)])
    parts.append(table(['Contrast','Strata','ΔB [95% CI]','Positive','Retention','Overlap','ΔSize'],rows))
    parts.append("""With time block and U alone, mean overlap exceeded 85% at both spacing targets. Matching cluster-size classes as well reduced overlap, particularly at 0.80 nm. Within classes, the average cluster sizes could still differ. Exact size matching left less than 5% mean overlap in every comparison. For the spacing contrast at 25 kJ/mol, the small raw difference became more positive after standardization. This contrast pertains to common strata of the rigid probe; it does not replace the unweighted result or its probe sensitivity in Table S101a.

U and cluster size both respond to the perturbation. Differences between rows can reflect selection as well as changes in the relative weights of the strata. The residual contrasts do not identify a direct effect of orientation, a mediated fraction, or a unique contribution of neighbor arrangement.""")
    return '\n\n'.join(parts)+'\n'
if __name__=='__main__':print(appendix(),end='')
