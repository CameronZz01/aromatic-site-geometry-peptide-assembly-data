"""Print Section S60 and Tables S136-S138."""
from pathlib import Path
import csv
def section():
    here=Path(__file__).resolve().parent
    def get(name):
        with (here/(name+'.tsv')).open() as h:
            return list(csv.DictReader(h,delimiter='\t'))
    rows=get('starts')
    others={(r['window'],r['sequence'],r['start']):r for r in get('independent')}
    cols=['observed_pp','product_pp','residual_pp']
    for r in rows:
        ref=others[r['window'],r['sequence'],r['start']]
        for k in cols+['target_only_pp','target_pp','disjoint_pp']:
            assert abs(float(r[k])-float(ref[k]))<2e-10
    def values(r):
        return ' | '.join(('%+.2f'%float(r[c])).replace('-','−') for c in cols)
    def pairs(tab,key):
        for r in tab:
            if r['window']=='primary':
                t,=[x for x in tab if x['window']=='late' and x['sequence']==r['sequence'] and x[key]==r[key]]
                yield '| '+r['sequence']+' '+r[key]+' | '+values(r)+' | '+values(t)+' |'
    head='| Group | M, P | Product, P | Excess, P | M, L | Product, L | Excess, L |\n|---|---:|---:|---:|---:|---:|---:|'
    intro="""## S60. Joint two-site participation relative to the marginal frequencies

**Question and records.** In Figure 5, does the response of joint use follow from the frequencies with which the two molecules individually use both sites? This retrospective comparison uses the same 48 runs as Tables S4a and S50–S52. We scored one designated target and each of its contacting partners once per sampled time. Noncontacting pairs did not enter the denominator. Each of the four arms at a matched start contributed 299 time points in the primary window (P, 0.5–298.5 ns) and 299 in the late window (L, 300.5–598.5 ns). The windows share trajectories. Each sequence supplied two batches of three starts. Changing the other 199 peptides affects the partner and the rest of the assembly together.

**Reference within each run.** For the contacting pairs in a run and window, let X and Y indicate whether the target and its partner each use both aromatic sites. Write x and y for their respective proportions and M for the proportion with X = Y = 1. Joint use includes two disjoint edges and three- or four-edge configurations. If the two indicators were independent in this set of contacts, the joint fraction would be xy. The excess C = M − xy is their covariance with the total number of contact records as divisor. If nᵢⱼ denotes the count with X = i and Y = j, then C = (n₁₁n₀₀ − n₁₀n₀₁)/n². We calculated the product before averaging over starts. The product of the batch averages does not in general give this reference.

**Which information fixes joint use?** With two sites on each molecule, a contacting pair in which neither side uses both sites has exactly one edge. Let p₁ be the fraction of contacting pairs with one edge. The fraction using two sites on at least one side is both 1 − p₁ and x + y − M, so M = x + y − 1 + p₁. Thus x and y together with a single extra count recover M exactly. They do not distinguish disjoint edges from three or four edges within the joint class. The product xy uses only the two marginal frequencies.

**Contrasts.** Denote each arm by two digits, target first and other peptides second, with 1 for both torsions removed and 0 for retained. For each quantity q the interaction contrast in percentage points is D(q) = 100[(q₁₁ − q₀₁) − (q₁₀ − q₀₀)]. Thus D(C) = D(M) − D(xy). Positive D(C) means that the shift in joint use exceeds the shift obtained from the two marginal frequencies. Geometrical constraints and the mix of contacting poses can both associate the indicators. The reference imposes no ring geometry and estimates no binding energy.

**Table S136. Joint-use contrasts by preparation batch and sequence.** M, product and excess refer to D(M), D(xy) and D(C), all in percentage points. Each batch is the mean of three matched starts. Each sequence mean (all) uses its six starts. Tables S4a and S50 give the underlying primary-window levels and responses."""
    notes="""**Table S137. Joint-use contrasts at each matched start.** Same units and definitions as Table S136. Values are rounded independently. In KWW A3 the joint-use response was positive under both neighbor settings in the primary window (+2.08 and +11.30 points; Table S52). All 12 response differences were positive, but only 11 represented reversals of sign."""
    direction="""**Table S138. Target responses with neighbor terms retained (R) and removed (O).** Each entry gives the change on removing the target terms, in percentage points, for the primary window. M denotes observed joint use and xy the product of the two marginal fractions. The last two columns partition D(C) by the number of contact edges. Signs use unrounded values. In WFD B1 the product response with the neighbor terms retained was only −0.0032 points."""
    headers='| Start | M, R | M, O | xy, R | xy, O | Between | Within |\n|---|---:|---:|---:|---:|---:|---:|'
    keys=['observed_retained','observed_removed','product_retained','product_removed','between_pp','within_pp']
    def detail(r):
        xs=[float(r[k]) for k in keys]
        words=[(('%+.4f' if abs(x)<.005 else '%+.2f')%x).replace('-','−') for x in xs]
        return '| '+r['sequence']+' '+r['start']+' | '+' | '.join(words)+' |'
    details=headers+'\n'+'\n'.join(detail(r) for r in rows if r['window']=='primary')
    for w,rp in [('primary',5), ('late',6)]:
        part=[r for r in rows if r['window']==w]
        assert len(part)==12 and all(float(r['within_pp'])<0<float(r['between_pp']) for r in part)
        for name,expected in [('observed',11),('product',rp)]:
            assert sum(float(r[name+'_retained'])<0<float(r[name+'_removed']) for r in part)==expected
    signs="""**Changes of sign.** The joint-use response went from negative to positive at 11 starts in each window. The marginal product reproduced five of these changes in the primary window and six in the late window. In the primary window it missed two reversals in WFD and four in KWW, all on the retained-neighbor side. With the neighbor terms removed, both responses were positive in every start. KWW A3 in the primary window and KWW B2 in the late window had positive observed responses in both environments. The counts describe the sampled signs, not the significance of each contrast."""
    law="""**Decomposition by edge count.** Let k denote the number of simultaneous edges on a contacting pair. Within each run, the between-class term is the covariance across k of the two conditional means of X and Y, weighted by the frequency of each k. The within-class term is the frequency-weighted mean of the conditional covariances. They sum to C. One edge fixes X = Y = 0, and three or four fix X = Y = 1. With exactly two edges, at least one side uses both sites. Thus the within-class term is −ab/(nN), where a and b count target-only and partner-only two-site contacts and N is the number of contacts with exactly two edges. It is zero if N = 0."""
    components="""**Four-arm contrasts.** D of the between-class term was positive and D of the within-class term negative at all 12 starts in each window. In the primary window their respective means were +12.44 and −3.60 points for WFD and +9.22 and −3.49 for KWW. In the late window they were +14.81 and −3.85 for WFD and +11.13 and −3.38 for KWW. Both class frequencies and conditional means can change across arms. This partition describes the observed layouts without fixing the number of edges experimentally."""
    end="""**Checks and source data.** The n200 folder of the repository contains the seven nonempty contact classes grouped by layout (counts.tsv), the derived within-run proportions (levels.tsv), the two target responses and their difference at each start (starts.tsv), and the batch and sequence summaries (summary.tsv). In the raw arm codes, the first letter applies to the target and the second to the neighbors. X means retained and Y means removed, distinct from the indicators above. The source matrices reverse the roles of rows and columns for the target-only perturbation. To count contacts in which only the target used two sites, we used COL2 for Y|X and ROW2 for X|X, X|Y and Y|Y. We verified the identity for M in all 96 run–windows. Separate calculations using proportions and the integer determinant agreed at all starts in both windows. The second calculation also recovered the primary target responses in Table S52 to the reported precision."""
    return '\n\n'.join([intro,head+'\n'+'\n'.join(pairs(get("summary"),"batch")),notes,head+'\n'+'\n'.join(pairs(rows,"start")),direction,details,signs,law,components,end])
if __name__=="__main__": print(section())
