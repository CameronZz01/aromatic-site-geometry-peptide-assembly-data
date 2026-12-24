"""Run from a clean extraction using python3 -I -B verify.py."""
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from collections import Counter, defaultdict

D = Path(__file__).resolve().parent
SERIES = D / "earlier/series282"
FOLLOWUP = D / "earlier/followup285"
AA = D / "source/aa29"
AUX = D / "source/aux29"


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


def match_tables():
    sys.path.insert(0,str(D))
    import aa_si, aux_si
    def blocks(text):
        return dict(re.findall(r"^\*\*Table S(\d+)\.[^\n]+\n\n((?:\|[^\n]+\n)+)",text+"\n",re.M))
    expected = blocks((D/"Tables_S113-S121.md").read_text(encoding="utf-8"))
    built = blocks("\n\n".join(((FOLLOWUP/"S52.md").read_text(encoding="utf-8"),
                              aa_si.render(),aux_si.render())))
    assert set(expected) == {str(i) for i in range(113,122)}
    for i, table in expected.items():
        assert table == built[i], "Table S"+i+" differs"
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
    pair_agreement()
    prior_checks()
    match_tables()
    print("PASS: numerical supplement. No coordinates processed.")
