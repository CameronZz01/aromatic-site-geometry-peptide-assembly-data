"""Run from a clean extraction using python3 -I -B verify.py."""
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from collections import Counter, defaultdict
from statistics import mean

D = Path(__file__).resolve().parent
SERIES = D / "earlier/series282"
FOLLOWUP = D / "earlier/followup285"
AA = D / "source/aa29"
AUX = D / "source/aux29"
REV = D / "source/rev291"


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check_hashes():
    expected = {}
    for row in (D/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = row.split("  ", 1)
        assert name not in expected
        expected[name] = digest
    actual = {}
    for file in D.rglob("*"):
        assert not file.is_symlink()
        if file.is_file() and file != D/"SHA256SUMS":
            with file.open("rb") as stream:
                actual[file.relative_to(D).as_posix()] = hashlib.file_digest(stream, "sha256").hexdigest()
    assert actual == expected, "Inventory or file content changed; use a clean extraction."
    print("PASS: SHA-256 of", len(actual), "members.", flush=True)
    old = D/"earlier/release029"
    rows = (old/"SHA256SUMS").read_text(encoding="utf-8").splitlines()
    assert len(rows) == 207
    for row in rows:
        digest, path = row.split("  ", 1)
        current = old/path if (old/path).is_file() else D/path
        assert actual[current.relative_to(D).as_posix()] == digest, path
    print("PASS: all 207 original v0.29 payloads.")


def close(x, y):
    assert abs(float(x) - float(y)) < 1e-8, (x, y)


def pair_agreement():
    info = {r["run_id"]: (r["system"], r["config"], r["arm"])
            for r in read(AA/"per_run_metrics.tsv")}
    matrices = defaultdict(Counter)
    rows = read(AA/"layout_matrix.tsv")
    assert len(rows) == 384 * 16
    for r in rows:
        k = (r["window"], r["criterion"], *info[r["run_id"]])
        for j in range(16):
            matrices[k][int(r["mapped_mask"]), j] += int(r["atomic_"+str(j)])
    assert len(matrices) == 64
    for r in read(AA/"concordance_summary.tsv"):
        k = tuple(r[name] for name in ("window","criterion","system","config","arm"))
        m = matrices.pop(k)
        both = sum(n for (i, j), n in m.items() if i and j)
        lost = sum(n for (i, j), n in m.items() if i and not j)
        gained = sum(n for (i, j), n in m.items() if j and not i)
        exact = sum(m[i, i] for i in range(1, 16))
        assert (both, lost, gained) == tuple(int(r[x]) for x in
                                              ("pair_both", "pair_map_only", "pair_atom_only"))
        close(both/(both+lost+gained), r["pair_jaccard"])
        close(both/(both+lost), r["pair_recall_of_map"])
        close(both/(both+gained), r["pair_precision_of_atom"])
        close(100*(exact+m[0,0])/sum(m.values()), r["layout_exact_all_pct"])
        close(100*exact/both, r["layout_exact_given_both_contact_pct"])
        edges = [int(r[x]) for x in ("edge_both","edge_map_only","edge_atom_only")]
        close(edges[0]/sum(edges), r["edge_jaccard"])
    assert not matrices
    print("PASS: 64 agreement summaries.")


def prior_checks():
    changes = {(r["system"], r["config"], r["start_id"]): r
               for r in read(AA/"paired_start_diffs.tsv")
               if r["window"]=="main" and r["criterion"]=="map_0.60"}
    metrics = {"shared_plus_other":"h1_shared_plus_other_pct","single_shared":"h1_single_shared_pct",
               "restrained":"X2_cont_pct","partner":"Y2_cont_pct","both":"M_cont_pct"}
    legacy = read(SERIES/"aa/paired.tsv")
    assert len(legacy)==16 and len(changes)==24
    for r in legacy:
        for pack in ("A1","A2","A3","B1","B2","B3"):
            q = changes[r["mixture"],r["config"],pack[0]+"/p"+pack[1]]
            close(r[pack], q["d_"+metrics[r["measure"]]])

    assert (FOLLOWUP/"source/fig48/isomers.tsv").read_bytes()==(SERIES/"context/isomers.tsv").read_bytes()
    def ident(r):
        return tuple(r[k] for k in ("model","family","one_three","adjacent","peptides"))
    longer = {ident(r):r for r in read(SERIES/"context/isomers.tsv") if int(r["length"])>3}
    for r in read(AUX/"chain.tsv"):
        q = longer.pop(ident(r))
        for win in ("main","late"):
            close(r["O_"+win+"_pp"],100*float(q["O_"+win]))
            close(r["d_"+win+"_nm"],q["d_"+win])
            close(r["U_"+win],q["U_"+win])
    assert not longer
    springs = {(r["sequence"],r["start"],r["arm"]):r for r in read(AUX/"springs.tsv")
               if r["window"]=="primary"}
    for r in read(SERIES/"context/spring_runs.tsv"):
        if r["metric"] == "O":
            close(100*float(r["value"]), springs[r["sequence"],r["start"],r["arm"]]["O_pct"])
    for r in read(SERIES/"context/spring_distance.tsv"):
        for arm, label in (("A","retained"),("SPRING0","removed")):
            q = springs.pop((r["sequence"],r["start"],arm))
            for field in ("B","d"):
                close(q[field+"_nm"],r[field+"_"+label+"_nm"])
    assert not springs
    example = json.loads((AUX/"examples.json").read_text(encoding="utf-8"))["access"]
    frame, = [r for r in read(SERIES/"probe/counts.tsv")
              if r["arm"] == example["arm"] and int(r["ps"])==example["time_ps"]]
    assert int(frame["n"]) == 600*example["n_trials"]
    assert int(frame["self_open"]) == example["frame_tot_self_open"]
    assert int(frame["all_open"]) == example["frame_tot_all_open"]
    print("PASS: 96 mapped changes, 56 longer-chain contrasts, 12 spring runs and the Figure 4a frame.")


def check_rev291():
    rows = read(REV/"frames.tsv")
    conditions = {f"s{i}_k{k}_{band}" for i in range(1,7) for k in (5,25) for band in "FN"}
    counts = {}
    for r in rows:
        j = int(r["j"])
        cut, probe = float(r["cut_nm"]), r["probe"]
        assert r["arm"] in conditions and probe in ("bead", "WFD") and cut in (.35,.40,.45)
        assert 0 <= j < 30 and int(r["ps"]) == 50500 + 10000*j
        key = r["arm"],probe,cut,j
        n,s,a,e = (int(r[k]) for k in ("n","self_open","all_open","extra_blocked"))
        assert n == 230400 and 0 <= a <= s <= n and a+e == s and key not in counts
        counts[key] = (s,a,e)
    assert len(counts) == 4320
    subset = [r for r in rows if r["probe"]=="WFD" and float(r["cut_nm"])==.40]
    assert subset == read(SERIES/"probe/counts.tsv")

    grids = {"all":range(30), "j_even":range(0,30,2), "j_odd":range(1,30,2)}
    levels = {}
    for r in read(REV/"arms.tsv"):
        arm,probe,cut,grid = r["arm"],r["probe"],float(r["cut_nm"]),r["window"]
        indices = grids[grid]
        values = [counts[arm,probe,cut,j] for j in indices]
        means = [100*sum(v)/(230400*len(indices)) for v in zip(*values)]
        for label, value in zip("SAE",means):
            close(r[label],value)
        key = arm,probe,cut,grid
        assert key not in levels
        levels[key] = means
    assert len(levels) == 432

    crossed = read(REV/"crossed.tsv")
    events = read(REV/"S89c.tsv")
    assert crossed == read(SERIES/"time/crossed.tsv") and len(crossed) == 24
    assert events == read(SERIES/"events/S89c.tsv") and len(events) == 12
    def level(tag, pack):
        return levels[f"s{pack}_k{tag[1:]}_{tag[0]}","WFD",.40,"all"]
    labels = {"RF":("F25","F5"),"RN":("N25","N5"),"D25":("F25","N25"),"D5":("F5","N5")}
    keyed = {}
    for r in crossed:
        pack = r["packing"]
        tag = r["contrast"]
        assert (r["first"],r["second"]) == labels[tag]
        lo,hi = [level(t,pack) for t in labels[tag]]
        for k,l,h in zip("SAE",lo,hi):
            close(r[k],h-l)
        close(r["blocked_given_clear_pp"],100*(hi[2]/hi[0]-lo[2]/lo[0]))
        keyed[tag,pack] = r
    assert len(keyed) == 24
    clocks = {(r["nm"], r["packing"]): r for r in read(FOLLOWUP/"source/clock283/pairs.tsv")
              if r["clock"]=="start"}
    for r in events:
        t,pack = r["target_nm"],r["packing"]
        paired = keyed[{"0.80":"RN","0.95":"RF"}[t],pack]
        close(paired["G"],clocks.pop((t,pack))["dG_pp"])
        for k in ("G","O","U"):
            assert abs(float(paired[k])-float(r[k])) < 0.000051
        if (t,pack)==("0.80","4"):
            close(r["G"],7.965)
        for window in ("full", "matched"):
            close(r[window],float(r["p5_"+window])-float(r["p25_"+window]))
    assert not clocks
    print("PASS: 4,320 frame records, 432 probe summaries, 24 paired contrasts, 12 S89c rows.")
    return keyed


def site_tables(crossed):
    target = {"free":"none", "F":"0.95", "N":"0.80"}
    n_start = {"free":3, "F":6, "N":6}
    manifests = {r["run_id"]:r for r in read(REV/"sites/manifest.tsv")}
    reference = {(r["arm"],int(r["start"])):r for r in read(REV/"site_reference.tsv")}
    assert len(manifests) == len(reference) == 30
    runs = {}
    for row in read(REV/"sites/per_run.tsv"):
        s, p, k = row["condition"],int(row["packing"]),int(row["k"])
        assert 1 <= p <= n_start[s] and k in (5,25) and row["target_nm"] == target[s]
        manifest = manifests.pop(row["run_id"])
        assert manifest["series"] == ("free" if s == "free" else "restrained")
        assert re.fullmatch("[0-9a-f]{64}",manifest["production_xtc_sha256"])
        assert row["run_id"] == (f"WFD_r{p}_k{k}" if s=="free" else f"s{p}_k{k}_{s}")
        assert (int(row["n_peptides"]),int(row["n_frames"])) == (600,300)
        counts = {m:int(row[m+"_count"]) for m in ("W","F","I","U","G","angle")}
        counts["L"] = counts["W"] + counts["F"]
        assert 0 <= counts["I"] <= min(counts["W"],counts["F"])
        assert counts["L"]-counts["I"] == counts["U"]
        assert 0 < counts["G"] <= 180000 and 0 <= counts["angle"] <= 180000
        values = {m:v/(1800 if m in ("G","angle") else 180000) for m,v in counts.items()}
        for m,x in values.items():
            close(x,row[m+"_pct" if m in ("G","angle") else m])
        values["d"] = float(row["d_nm"])
        assert values["d"] > 0
        q = reference.pop((("k" if s=="free" else s)+str(k),p))
        for m in ("I","U","G"):
            close(values[m],float(q[m])*(100 if m=="G" else 1))
        runs[s,p,k] = values
    assert not manifests and not reference and len(runs)==30
    def signed(x, digits=3):
        return f"{x:+.{digits}f}".replace("-","−")
    main = [["Target","d (nm)","Angle (%)","ΔL","ΔI","ΔU","ΔG (pp)"]]
    for s,n in n_start.items():
        label = "Free" if s=="free" else target[s]+" nm"
        ids = range(1,n+1)
        def levels(field,digits):
            return " → ".join(f"{mean(runs[s,p,k][field] for p in ids):.{digits}f}" for k in (25,5))
        changes = {m:[runs[s,p,5][m]-runs[s,p,25][m] for p in ids] for m in "WFLIUG"}
        main.append([label,levels("d",3),levels("angle",1)] +
                    [signed(mean(changes[m]),2 if m=="G" else 3) for m in "LIUG"])
        print(label, "5 minus 25; partners per peptide, mean [min, max] across",n,"packings:")
        for m,name in [("W","Trp"),("F","Phe")]:
            v = changes[m]
            print(f"  {name}: {signed(mean(v))} [{signed(min(v))}, {signed(max(v))}]")
        close(mean(changes["W"])+mean(changes["F"]),mean(changes["L"]))
        close(mean(changes["L"])-mean(changes["I"]),mean(changes["U"]))
    si = [["Contrast","ΔU","ΔI","ΔS","ΔE","ΔA","ΔG"]]
    for tag in ("RF","RN","D25","D5"):
        group = [crossed[tag,str(p)] for p in range(1,7)]
        lo,hi = group[0]["first"],group[0]["second"]
        diffs = []
        for m in "UISEAG":
            series = []
            for p,row in enumerate(group,1):
                value = float(row[m])
                if m in "UIG":
                    value = runs[hi[0],p,int(hi[1:])][m] - runs[lo[0],p,int(lo[1:])][m]
                    close(value,row[m])
                series.append(value)
            diffs.append(signed(mean(series),2 if m=="G" else 3))
        si.append([hi+"−"+lo,*diffs])
    return main,si


def match_tables(crossed):
    sys.path.insert(0,str(D))
    import aa_si, aux_si, rev291
    def blocks(text):
        matches = re.findall(r"^\*\*Table S(\d+[ab]?)\.[^\n]+\n\n((?:\|[^\n]+\n)+)",text+"\n",re.M)
        assert len(matches) == len(dict(matches)), "Duplicate SI table labels"
        return dict(matches)
    def cells(table):
        return [[v.strip().replace("*","") for v in line.strip("| ").split("|")]
                for i,line in enumerate(table.strip().splitlines()) if i!=1]
    primary,base = site_tables(crossed)
    text = (D/"Table_1.md").read_text(encoding="utf-8")
    assert cells(text.split("\n\n",1)[1]) == primary, "Main Table 1 differs"
    additions = blocks((D/"Tables_S101-S101b.md").read_text(encoding="utf-8"))
    assert set(additions) == {"101","101a","101b"}
    assert cells(additions.pop("101")) == base, "Table S101 differs"
    print("PASS: all headers and data cells in Table 1 and Table S101.")
    reproduced = blocks(rev291.blocks())
    assert set(additions) == {"101a","101b"}
    for i, table in additions.items():
        assert table == reproduced[i], "Table S"+i+" differs"
    print("PASS: all column headers and rows in Tables S101a and S101b.")
    expected = blocks((D/"Tables_S113-S121.md").read_text(encoding="utf-8"))
    built = blocks("\n\n".join(((FOLLOWUP/"S52.md").read_text(encoding="utf-8"),
                              aa_si.render(),aux_si.render())))
    assert set(expected) == {str(i) for i in range(113,122)}
    for i, table in expected.items():
        assert table == built[i], "Table S"+i+" differs"
    row, = [line for line in expected["113"].splitlines()
            if [v.strip() for v in line.split("|")[1:3]] == ["0.80","4"]]
    assert row.strip("| ").endswith("+7.97")
    print("PASS: all column headers and rows in Tables S113-S121.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions.")
    check_hashes()
    subprocess.run([sys.executable,"-I","-B","verify.py"],cwd=SERIES,check=True)
    subprocess.run([sys.executable,"-I","-B","-c",
                    "import runpy,sys;sys.path.insert(0,'.');runpy.run_path('verify284.py')"],
                   cwd=FOLLOWUP,check=True)
    subprocess.run([sys.executable,"-I","-B","verify.py"],cwd=AA,check=True)
    subprocess.run([sys.executable,"-I","-B","recount.py"],cwd=REV/"sites",check=True)
    pair_agreement()
    prior_checks()
    match_tables(check_rev291())
    print("PASS: numerical supplement. No coordinates processed.")
