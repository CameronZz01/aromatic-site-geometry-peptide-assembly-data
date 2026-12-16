"""G4 integer-valued float time interface repair; original count math unchanged.

The existing exact 350-time grid gate runs before the two integer range calls.
No time is rounded; export times and old digests remain unchanged.
"""
from numbers import Integral

COUNT_FIELDS = (
    "site1_partner_count_sum", "site2_partner_count_sum",
    "site_shared_partner_count_sum", "site_partner_incidence_sum",
    "aromatic_partner_count_sum", "aromatic_residue_contact_count_sum",
)


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def partner_counts_from_residue_keys(n, residue_keys):
    check(type(n) is int and n > 0, "N_invalid")
    raw_keys = list(residue_keys)
    check(all(isinstance(k, Integral) and not isinstance(k, bool) for k in raw_keys), "residue_key_not_integer")
    keys = [int(k) for k in raw_keys]
    check(keys == sorted(set(keys)), "residue_keys_not_sorted_unique")
    partners = [(set(), set()) for _ in range(n)]
    a = [0] * n
    edges = set()
    for key in keys:
        ru, rv = divmod(key, 2*n)
        check(0 <= ru < rv < 2*n, "residue_pair_orientation_or_range")
        p, s = divmod(ru, 2)
        q, t = divmod(rv, 2)
        check(p != q, "self_peptide_contact")
        partners[p][s].add(q)
        partners[q][t].add(p)
        a[p] += 1
        a[q] += 1
        edges.add((p, q))
    per = []
    for peptide, (first, second) in enumerate(partners):
        n1, n2 = len(first), len(second)
        shared, union = len(first & second), len(first | second)
        incidence = n1+n2
        check(union == n1+n2-shared, "peptide_union_identity")
        check(a[peptide]-union == a[peptide]-incidence+shared, "peptide_contact_identity")
        check(a[peptide] >= incidence >= union, "peptide_ordering_violation")
        per.append((n1, n2, shared, incidence, union, a[peptide]))
    sums = [sum(row[k] for row in per) for k in range(6)]
    check(sums[4] == 2*len(edges), "sum_U_ne_2M")
    check(sums[5] == 2*len(keys), "sum_A_ne_2R")
    out = dict(zip(COUNT_FIELDS, sums))
    out.update(n_molecules=n, peptides_with_aromatic_partner=sum(row[4] > 0 for row in per),
               peptides_site1_positive=sum(row[0] > 0 for row in per),
               peptides_site2_positive=sum(row[1] > 0 for row in per),
               peptides_both_sites_positive=sum(row[0] > 0 and row[1] > 0 for row in per),
               union_identity_residual_sum=sums[4]-sums[0]-sums[1]+sums[2],
               contact_identity_residual_sum=sums[5]-sums[4]-(sums[5]-sums[3])-sums[2],
               identity_residual_max_per_peptide=0, ordering_violation_count=0)
    # Private operands never appear in the new exported frame. They support the
    # original NumPy O arithmetic order in the payload, rather than a new mean.
    return out, partners, len(keys), edges


def validate_count_frame(row, n):
    check(row["n_molecules"] == n, "count_frame_N_ne")
    values = [row[k] for k in COUNT_FIELDS]
    check(all(type(v) is int and v >= 0 for v in values), "count_not_nonnegative_int")
    n1, n2, shared, incidence, union, aromatic = values
    check(incidence == n1+n2 and union == incidence-shared, "frame_union_identity")
    check(aromatic-union == aromatic-incidence+shared, "frame_contact_identity")
    check(aromatic >= incidence >= union, "frame_ordering_violation")
    for field in ("union_identity_residual_sum", "contact_identity_residual_sum",
                  "identity_residual_max_per_peptide", "ordering_violation_count"):
        check(type(row[field]) is int and row[field] == 0, "nonzero_identity_or_violation:"+field)
    for field in ("peptides_with_aromatic_partner", "peptides_site1_positive",
                  "peptides_site2_positive", "peptides_both_sites_positive"):
        check(type(row[field]) is int and 0 <= row[field] <= n, "coverage_range:"+field)


def summarize_counts(rows, n, expected_times_ps):
    check([r["logical_time_ps"] for r in rows] == list(expected_times_ps), "counts_window_not_complete_grid")
    check(bool(rows), "counts_window_empty")
    for row in rows:
        validate_count_frame(row, n)
    # All N peptides and every planned frame, including zero-contact frames.
    out = {"n_molecules": n, "planned_frames": len(expected_times_ps),
           "valid_frames": len(rows), "technical_missing_frames": 0,
           "all_peptide_frames": n*len(rows)}
    for field in COUNT_FIELDS:
        total = sum(r[field] for r in rows)
        out[field+"_over_frames"] = total
        out[field+"_all_peptide_frame_equal_mean"] = sum(r[field]/n for r in rows)/len(rows)
    for field in ("peptides_with_aromatic_partner", "peptides_site1_positive",
                  "peptides_site2_positive", "peptides_both_sites_positive"):
        out[field+"_over_frames"] = sum(r[field] for r in rows)
        out[field+"_frame_equal_fraction_mean"] = sum(r[field]/n for r in rows)/len(rows)
    out["identity_residual_max_per_peptide"] = 0
    out["ordering_violation_count"] = 0
    return out


def count_window_layers(rows, n):
    check(len(rows) == 350 and [r["logical_time_ps"] for r in rows] == list(range(500, 350000, 1000)),
          "counts_analysis_grid_ne_350")
    out = {}
    for name, a, z in (("primary", 50, 350), ("companion", 0, 300)):
        subset = rows[a:z]
        first, last = subset[0]["logical_time_ps"], subset[-1]["logical_time_ps"]
        out[name] = {"start_ns": first/1000, "end_ns": last/1000,
                     "run_mean": summarize_counts(subset, n, range(int(first), int(last)+1, 1000)), "blocks": []}
        for k in range(6):
            block = subset[k*50:(k+1)*50]
            b0, b1 = block[0]["logical_time_ps"], block[-1]["logical_time_ps"]
            out[name]["blocks"].append({"block_index": k, "start_ns": b0/1000, "end_ns": b1/1000,
                                        **summarize_counts(block, n, range(int(b0), int(b1)+1, 1000))})
    return out
