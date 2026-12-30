#!/usr/bin/env python3
"""Effect of serine flanks on the coordination difference between isomers (Section S56) from runs.tsv."""
import csv
import io
import itertools
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

CHECK = "--check" in sys.argv
HERE = Path(__file__).resolve().parent
ISOMERS = HERE.parents[1] / "paper2_manuscript_v0.29.1/source/fig48/isomers.tsv"

RULES = ("O5", "d5", "U5", "adj")
PAIRS = (("WKW", "KWW"), ("WKW", "WWK"), ("FKF", "KFF"), ("FKF", "FFK"), ("WDF", "WFD"))
FAMILY = {"WKW": "KWW", "FKF": "KFF", "WDF": "WFD"}
WINDOWS = ("main", "late")
mean = statistics.fmean
product = itertools.product
OUT = {}


def readtab(f):
    with f.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tab(name, rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for r in rows:
        assert r.keys() == rows[0].keys()
        writer.writerow(r)
    OUT[name + ".tsv"] = buf.getvalue()


runs = [dict(r, N=int(r["N"]), **{q: float(r[q]) for q in "OdUc"}) for r in readtab(HERE / "runs.tsv")]
assert len(runs) == 1056 == len({(r["seq"], r["model"], r["N"], r["rep"], r["window"]) for r in runs})
assert Counter(len(r["seq"]) for r in runs) == {4: 288, 5: 384, 7: 384}
data = defaultdict(list)
for r in runs:
    assert r["window"] in WINDOWS and r["N"] in (600, 1200)
    assert r["batch"] == ("A" if int(r["rep"][1:]) <= 3 else "B")
    assert 0 <= r["O"] <= 1 and all(math.isfinite(r[q]) and r[q] > 0 for q in ("d", "U", "c"))
    key = (r["seq"], r["model"], r["N"], r["window"])
    for b in ("all", r["batch"]):
        data[key + (b,)].append(r)

cells = {}
for (seq, model, n, w, b), rs in sorted(data.items()):
    assert len(rs) == (6 if b == "all" else 3)
    cells[seq, model, n, w, b] = dict(seq=seq, model=model, N=n, window=w, batch=b,
        trajectories=len(rs), concentration_mM=mean(r["c"] for r in rs),
        **{v: mean(r[v] for r in rs) for v in ("O", "d", "U")})
tab("condition_means", list(cells.values()))


def extend(core, tag):
    return {"5": "S"+core+"S", "7": "SS"+core+"SS", "C": core+"S", "N": "S"+core}[tag]


def diff(a, b):
    return dict(gap_U=a["U"]-b["U"], gap_O_pp=100*(a["O"]-b["O"]), gap_d=a["d"]-b["d"])


def cell(seq, row, b="all", w=None):
    return cells[seq, row["model"], row["N"], w or row["window"], b]


def pair_gaps(u, v, row, choices, w=None):
    return diff(cell(u, row, choices[u], w), cell(v, row, choices[v], w))


def score(source, target):
    votes = dict(O5=source["gap_O_pp"], d5=-source["gap_d"], U5=source["gap_U"], adj=-1)
    assert all(v != 0 for v in votes.values()) and target["gap_U"] != 0
    result = dict(best7="S" if target["gap_U"] > 0 else "A")
    for rule, value in votes.items():
        pick = "S" if value > 0 else "A"
        hit = int(pick == result["best7"])
        result.update({rule+"_pick": pick, rule+"_hit": hit, rule+"_loss": (1-hit)*abs(target["gap_U"])})
    return result


isomers = [r for r in readtab(ISOMERS) if int(r["length"]) > 3]
iso = {(r["model"], int(r["peptides"]), r["one_three"], r["adjacent"]): r for r in isomers}
assert len(iso) == len(isomers) == 56
contrasts, shifts, absolute, scores, batchrows = [], [], [], [], []
for series, start, end, pairs in [("five_to_seven", "5", "7", PAIRS), ("tetra_C_to_N", "C", "N", PAIRS[2:4])]:
    for w, (sp, adj), model, n in product(WINDOWS, pairs, ("M2", "M3"), (600, 1200)):
        row = dict(model=model, N=n, window=w, family=FAMILY[sp], core=sp+"-"+adj)
        a, b, c, d = seqs = tuple(extend(core, tag) for tag in (start, end) for core in (sp, adj))
        gaps = []
        for u, v in [(a, b), (c, d)]:
            assert sorted(u) == sorted(v)
            orig = iso[model, n, u, v]
            vals = diff(cell(u, row), cell(v, row))
            for k, factor in (("O_pp", 100), ("d", 1), ("U", 1)):
                assert abs(vals["gap_"+k]/factor - float(orig[k[0]+"_"+w])) < 2e-6
            limits = [diff(cell(u, row, i), cell(v, row, j))["gap_U"] for i,j in product("AB", repeat=2)]
            contrast = dict(**row, context=orig["context"], length=len(u), spaced=u, adjacent=v, **vals,
                            cross_rounds=orig["different_rounds"]=="True", batch_lo=min(limits), batch_hi=max(limits))
            gaps.append(contrast)
            contrasts.append(contrast)
        x, y = gaps
        outcomes = []
        for mask in product("AB", repeat=4):
            pick = dict(zip(seqs, mask))
            p, q = pair_gaps(a, b, row, pick), pair_gaps(c, d, row, pick)
            outcomes.append(dict(**row, first=a+"-"+b, second=c+"-"+d, batch_order="".join(mask),
                U1=p["gap_U"], U2=q["gap_U"], shift=q["gap_U"]-p["gap_U"],
                **(score(p, q) if start=="5" else {})))
        batchrows.extend(outcomes)
        ma, mb, mc, md = [cell(s, row) for s in seqs]
        delta = y["gap_U"] - x["gap_U"]
        assert math.isclose(delta,(mc["U"]-ma["U"])-(md["U"]-mb["U"]), abs_tol=1e-12)
        item = dict(**row, first=a+"-"+b, second=c+"-"+d, cross_rounds=x["cross_rounds"] or y["cross_rounds"],
            gap1=x["gap_U"], gap2=y["gap_U"], shift_U=delta,
            min_batch_shift=min(z["shift"] for z in outcomes), max_batch_shift=max(z["shift"] for z in outcomes),
            gap1_O_pp=x["gap_O_pp"], gap2_O_pp=y["gap_O_pp"], shift_O_pp=y["gap_O_pp"]-x["gap_O_pp"],
            gap1_d_nm=x["gap_d"],gap2_d_nm=y["gap_d"],shift_abs_d_nm=abs(y["gap_d"])-abs(x["gap_d"]),
            shift_ratio=mc["U"]/md["U"]-ma["U"]/mb["U"], shift_spaced_U=mc["U"]-ma["U"],
            shift_adjacent_U=md["U"]-mb["U"], gap1_batch_lo=x["batch_lo"], gap1_batch_hi=x["batch_hi"],
            gap2_batch_lo=y["batch_lo"], gap2_batch_hi=y["batch_hi"])
        shifts.append(item)
        if start=="5":
            for u,v in ((a,c),(b,d)):
                if (u,model,n,w) in {r["_key"] for r in absolute}:
                    continue
                l, h = cell(u, row), cell(v, row)
                absolute.append(dict(_key=(u,model,n,w), seq=u, model=model,N=n,window=w,seven=v,
                    **{k+"_"+tag: src[k] for tag,src in (("5",l),("7",h))
                       for k in ("trajectories","concentration_mM","U","O","d")},
                    dc_mM=h["concentration_mM"]-l["concentration_mM"], du=h["U"]-l["U"]))
            for source_w in (["main"] if w=="main" else ["late","main"]):
                src = diff(cell(a,row,w=source_w), cell(b,row,w=source_w))
                scores.append(dict(**row, source_window=source_w, five=a+"-"+b, seven=c+"-"+d,
                                   O5_pp=src["gap_O_pp"], d5_nm=src["gap_d"], U5=src["gap_U"],
                                   U7=y["gap_U"], **score(src,y)))
    tab(series,shifts)
    tab(series+"_batches",batchrows)
    if start == "5":
        five = shifts
        batches = batchrows
    else:
        tetra = shifts
    shifts, batchrows = [], []

for r in absolute:
    del r["_key"]
tab("absolute_levels",absolute)
tab("selection",scores)

summary, bounds = [], []
for sw, tw in [("main","main"),("late","late"),("main","late")]:
    pool = [r for r in scores if r["source_window"] == sw and r["window"] == tw]
    assert Counter(r["family"] for r in pool) == {"KWW":8,"KFF":8,"WFD":4}
    for rule in RULES:
        vals = []
        for group in [*FAMILY.values(),"all"]:
            rows = [r for r in pool if group in ("all",r["family"])]
            hits = sum(r[rule+"_hit"] for r in rows)
            loss = mean(r[rule+"_loss"] for r in rows)
            vals.append((hits / len(rows), loss))
            summary.append(dict(source=sw, target=tw, group=group, rule=rule, n=len(rows), hits=hits,
                                hit_rate=hits / len(rows), mean_loss=loss))
        summary.append(dict(source=sw,target=tw,group="equal_family",rule=rule,n=3,hits="",
                            hit_rate=mean(v[0] for v in vals[:3]),mean_loss=mean(v[1] for v in vals[:3])))
    groups = defaultdict(list)
    for r in pool:
        groups[r["model"],r["N"],r["family"]].append(r)
    blocks = []
    for (m,n,f), rs in groups.items():
        seqs = sorted({s for r in rs for key in ("five","seven") for s in r[key].split("-")})
        combos = []
        for mask in product("AB",repeat=len(seqs)):
            pick = dict(zip(seqs,mask))
            combos.append([score(pair_gaps(*r["five"].split("-"), r, pick, sw),
                                 pair_gaps(*r["seven"].split("-"), r, pick, tw)) for r in rs])
        blocks.append((f,combos))
    for rule in (*RULES, "U5_minus_adj"):
        stats = {}
        for key in ("hit","loss"):
            def value(s):
                if rule == "U5_minus_adj":
                    return s["U5_"+key] - s["adj_"+key]
                return s[rule+"_"+key]
            for name, func in (("min", min), ("max",max)):
                total = [func(sum(value(s) for s in choices) for choices in combos)
                         for f,combos in blocks]
                stats[name+"_"+key] = sum(total) / (1 if key=="hit" else len(pool))
                stats[name+"_macro_"+key] = sum(t / (4 if f=="WFD" else 8)
                                                 for t,(f,_) in zip(total,blocks)) / 3
        bounds.append(dict(source=sw,target=tw,rule=rule,**stats))
tab("selection_summary",summary)
tab("selection_batch_bounds",bounds)
assert [s["hits"] for s in summary if s["group"]=="all"] == [7,5,16,13,8,4,17,12,8,4,17,12]
for w in WINDOWS:
    rows = [s for s in five if s["window"]==w]
    print(w, "shift",min(r["shift_U"] for r in rows),max(r["shift_U"] for r in rows),
          "ratio down",sum(r["shift_ratio"]<0 for r in rows), "max batch",max(r["max_batch_shift"] for r in rows))
    print("sensitive signs",[(s["model"],s["N"],s["core"],i) for s in rows for i in ("gap1","gap2")
                             if s[i+"_batch_lo"]<0<s[i+"_batch_hi"]])
    assert len(rows)==20 and all(r["max_batch_shift"]<0 for r in rows)


def finish():
    for name,body in OUT.items():
        path = HERE / name
        if CHECK:
            assert path.read_bytes() == body.encode(), name
        else:
            path.write_bytes(body.encode())
    print("Checked" if CHECK else "Rebuilt",len(OUT),"files")


def table(title, header, body):
    sections.extend(["### "+title, "", "| "+" | ".join(header)+" |", "|"+"---|"*len(header)])
    for fields in body:
        assert len(fields) == len(header)
        sections.append("| "+" | ".join(map(str,fields))+" |")
    sections.append("")


def label(r):
    return [r["core"]+("†" if r["cross_rounds"] else ""),r["model"],r["N"]]


def num(v):
    return f"{v:+.4f}".replace("-", "−")


def span(row, key1="min_batch_shift", key2="max_batch_shift"):
    return num(row[key1])+" to "+num(row[key2])


sections = ["# Chain-context tables", "",
    "M2, Martini 2.1; M3, adapted Martini 3. N, peptides per box. Core pairs list spaced minus adjacent. "
    "Each contrast uses six runs per sequence (two batches of three). A dagger marks the 600-peptide SWKWS/SWWKS comparison across rounds. "
    "The primary (P) and late (L) windows cover 0.5–299.5 and 300.5–599.5 ns of the same trajectories. "
    "O differences are percentage points, d differences are nm, and U differences and losses are distinct partners per peptide. "
    "Batch ranges enumerate substitutions of a three-run batch for each six-run mean, not confidence intervals. "
    "All signs and decisions use unrounded differences.", ""]
lines = []
for r in summary:
    if r["group"]!="all":
        continue
    sw,tw,rule = (r[k] for k in ("source","target","rule"))
    rows = {s["group"]:s for s in summary if (s["source"],s["target"],s["rule"])==(sw,tw,rule)}
    eq = rows["equal_family"]
    lines.append([("P" if sw=="main" else "L")+"→"+("P" if tw=="main" else "L"),rule,
                 *[rows[f]["hits"] for f in FAMILY.values()],r["hits"],f'{r["mean_loss"]:.5f}',
                 f'{eq["hit_rate"]:.1%}',f'{eq["mean_loss"]:.5f}'])
table("A. Choice of the higher-U heptapeptide: hits and mean loss, including correct choices",
      ["5→7 window","Rule","KWW /8","KFF /8","WFD /4","All /20","Loss","Family hit rate","Family loss"],lines)
sections += ["O5, higher sharing; d5, shorter separation; U5, more distinct partners; adj, always adjacent. "
             "The final two columns average rates or losses over three families with equal weight. P→L retains the primary choices.", ""]
lines = []
for r in bounds:
    vals = [("P" if r["source"]=="main" else "L")+"→"+("P" if r["target"]=="main" else "L"),r["rule"].replace("_minus_"," − ")]
    for k,fmt in (("hit",".0f"),("loss",".5f"),("macro_hit",".1%"),("macro_loss",".5f")):
        vals.append(" to ".join(format(r[edge+"_"+k],fmt).replace("-", "−") for edge in ("min","max")))
    lines.append(vals)
table("B. Batch sensitivity: extrema by outcome",["5→7 window","Rule","Hits /20","Loss","Family hit rate","Family loss"],lines)
sections += ["Within an assignment, every reused condition contributes the same batch to every comparison. "
             "Differences between rules use that same assignment. Each column is optimized separately; differences in rates are absolute.", ""]

for w,title in (("main","Primary"),("late","Late")):
    rows = [r for r in five if r["window"]==w]
    table("C. "+title+" window: coordination shifts (seven minus five residues)",
          ["Core pair","Model","N","ΔU5","ΔU7","Shift","Batch range","Change in U ratio"],
          [label(r)+[num(r["gap1"]),num(r["gap2"]),num(r["shift_U"]),span(r),num(r["shift_ratio"])] for r in rows])
    sections += ["The ratio is the spaced six-run mean divided by the adjacent six-run mean. "
                 "The change is the heptapeptide ratio minus the pentapeptide ratio.", ""]
    table("D. "+title+" window: sharing and separation",
          ["Core pair","Model","N","ΔO5","ΔO7","ΔO7 − ΔO5","Δd5","Δd7","Change in absolute Δd"],
          [label(r)+[num(r[k]) for k in ("gap1_O_pp","gap2_O_pp","shift_O_pp","gap1_d_nm","gap2_d_nm","shift_abs_d_nm")] for r in rows])
    selected = []
    for r in rows:
        matches = [s for s in scores if (s["window"],s["five"],s["model"],s["N"])==(w,r["first"],r["model"],r["N"])]
        s = matches[0]
        assert s["source_window"]==w
        selected.append(label(r)+[s["best7"]]+[" ".join(m[k+"_pick"] for k in RULES) for m in matches]+
                        [f'{abs(s["U7"]):.4f}',span(r,"gap1_batch_lo","gap1_batch_hi"),span(r,"gap2_batch_lo","gap2_batch_hi")])
    table("E. "+title+" window: choices, costs of a miss and batch ranges",
          ["Core pair","Model","N","Higher U7","Choices"]+(["Primary choices"] if w=="late" else [])+
          ["Miss cost","ΔU5 range","ΔU7 range"],selected)
    sections += ["Choices are ordered O5, d5, U5, adj. S, spaced core; A, adjacent core. "
                 "A miss costs the absolute difference in heptapeptide U; a hit costs zero.", ""]
    rows = [r for r in absolute if r["window"]==w]
    table("F. "+title+" window: absolute coordination and molecular concentration (mM)",
          ["5-mer","7-mer","Model","N","U5","U7","U7 − U5","c5","c7","c7 − c5"],
          [[r["seq"],r["seven"],r["model"],r["N"],f'{r["U_5"]:.4f}',f'{r["U_7"]:.4f}',num(r["du"]),
            f'{r["concentration_mM_5"]:.3f}',f'{r["concentration_mM_7"]:.3f}',f'{r["dc_mM"]:+.3f}'] for r in rows])
    rows = [r for r in tetra if r["window"]==w]
    table("G. "+title+" window: position of serine in tetrapeptides",
          ["Core pair","Model","N","ΔU C","ΔU N","N − C","Batch range","FKF shift","Adjacent shift"],
          [label(r)+[num(r["gap1"]),num(r["gap2"]),num(r["shift_U"]),span(r),
                    num(r["shift_spaced_U"]),num(r["shift_adjacent_U"])] for r in rows])
    sections += ["C, core–Ser; N, Ser–core. Individual shifts give U(Ser–core) − U(core–Ser); "
                 "subtracting the adjacent shift from the FKF shift gives the change in the contrast.", ""]
    table("H. "+title+" window: tetrapeptide sharing and separation",
          ["Core pair","Model","N","ΔO C","ΔO N","N − C (ΔO)","Δd C","Δd N","Change in absolute Δd"],
          [label(r)+[num(r[k]) for k in ("gap1_O_pp","gap2_O_pp","shift_O_pp","gap1_d_nm","gap2_d_nm","shift_abs_d_nm")] for r in rows])
OUT["SI_tables.md"] = "\n".join(sections)

finish()
