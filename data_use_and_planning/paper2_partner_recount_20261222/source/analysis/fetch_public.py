"""Download single trajectories out of the public Zenodo tar files by byte range and check each SHA-256. No login needed.

  python fetch_public.py RECORD.json RUNS.tsv MANIFEST_DIR OUT_DIR

RECORD.json: https://zenodo.org/api/records/25194114/files; RUNS.tsv and the *.MANIFEST.tsv files come with the release."""
import csv, hashlib, json, math, re, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
rec, runs, mdir, out = map(Path, sys.argv[1:5])
r = json.load(rec.open()); f = r.get("files", r); f = list(f.get("entries", f).values()) if isinstance(f, dict) else f
URL = {x["key"][:-4]: x["links"]["self"] for x in f if x["key"].endswith(".tar")}
want = []
for x in csv.DictReader(runs.open(encoding="utf-8"), delimiter="\t"):
    i = x["run_id"]
    if x["group"] == "cg_pure_tripeptide_boxes" and i.startswith("M3-"): want.append(x)
    if x["group"] == "cg_n200_term_intervention_and_substitution" and re.search(r"__(TA__PA|TOFF__POFF|TA__POFF|TOFF__PA)__", i): want.append(x)
man = {p.name.replace(".MANIFEST.tsv", ""): p for p in mdir.rglob("cg_reduced__*.MANIFEST.tsv")}


def get(url, a, b):
    for k in range(6):
        try:
            q = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}", "User-Agent": "python-urllib"})
            with urllib.request.urlopen(q, timeout=120) as h:
                d = h.read()
            if h.status == 206 and len(d) == b - a + 1: return d
        except Exception as e:
            err = e
        time.sleep(2 * (k + 1))
    raise RuntimeError(f"{url} {a}-{b} {err}")


def offsets(arch):
    pos, at = 0, {}
    for m in csv.DictReader(man[arch].open(encoding="utf-8"), delimiter="\t"):
        p, n = m["path"], int(m["bytes"]); head = 512
        if len(p.encode()) > 100:
            base = len(p.encode()) + 7; k = base + len(str(base)); k = base + len(str(k)); head += 512 + 512 * math.ceil(k / 512)
        at[p] = (pos, head, n); pos += head + 512 * math.ceil(n / 512)
    return at


AT = {a: offsets(a) for a in {x["trajectory_archives"] for x in want}}


def one(x):
    a = x["trajectory_archives"]; p = x["path_in_archive"] + "/" + x["main_trajectory_file"]; pos, head, n = AT[a][p]
    tag = x["path_in_archive"].split("/")[1] if x["group"] == "cg_pure_tripeptide_boxes" else "N200"; o = out / f"{tag}@{x['run_id']}.xtc"
    if o.exists() and hashlib.sha256(o.read_bytes()).hexdigest() == x["main_trajectory_sha256"]: return "have"
    d = get(URL[a], pos, pos + head + n - 1); assert x["main_trajectory_file"].encode() in d[:head], (p, d[:200])
    d = d[head:]; assert hashlib.sha256(d).hexdigest() == x["main_trajectory_sha256"], p
    o.write_bytes(d); return "got"


t = time.time(); print(len(want), "files", sum(AT[x["trajectory_archives"]][x["path_in_archive"] + "/" + x["main_trajectory_file"]][2] for x in want) / 1e6, "MB", flush=True)
with ThreadPoolExecutor(8) as ex:
    for i, s in enumerate(ex.map(one, want), 1):
        if i % 12 == 0: print(i, s, round(time.time() - t), "s", flush=True)
print("done", len(list(out.glob("*.xtc"))), "files, all SHA-256 match RUNS.tsv", flush=True)
