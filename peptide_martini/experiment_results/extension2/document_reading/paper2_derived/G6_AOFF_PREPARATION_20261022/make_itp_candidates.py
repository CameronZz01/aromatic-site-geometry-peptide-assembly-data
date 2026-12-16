#!/usr/bin/env python3
"""Prepare four local G6 ITP candidates; no GROMACS, remote access, or MD authority.

Preserve each A mother's bytes. OFF changes only the two registered periodic
scFix force constants from 75 to 0. Existing equal outputs are verified, never
overwritten. This is an input check, not effective-TPR or production acceptance.
"""
import difflib
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DERIVED = HERE.parent
PROJECT = HERE.parents[5]
MOTHERS = DERIVED / "FREE_CG96_PREPARATION_20261017/INPUTS_PREP/mothers/M3"
SPECS = {
    "WDF": {
        "sha256": "63759b31f69f75148813786511f0768b10396df01566a98ec6823d5a8850b83b",
        "residues": ["TRP", "ASP", "PHE"],
        "targets": [([2, 1, 7, 8], 10.8), ([8, 7, 9, 10], 21.8)],
    },
    "WFD": {
        "sha256": "5219b3f0ba8cb14255123f9e6fbcf0c1a064c1f80075ead8b209c534a0b01dff",
        "residues": ["TRP", "PHE", "ASP"],
        "targets": [([2, 1, 7, 8], 12.3), ([8, 7, 11, 12], 15.9)],
    },
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def section_rows(raw):
    section = None
    rows = []
    for index, line in enumerate(raw.decode("utf-8").splitlines(keepends=True)):
        body = line.partition(";")[0].strip()
        header = re.fullmatch(r"\[\s*(\w+)\s*\]", body)
        if header:
            section = header.group(1).lower()
        elif body and not body.startswith("#"):
            rows.append((section, index, body.split()))
    return rows


def prepare(seq, raw):
    spec = SPECS[seq]
    require(sha(raw) == spec["sha256"], seq + ": mother SHA mismatch")
    rows = section_rows(raw)
    atoms = [v for section, _, v in rows if section == "atoms"]
    require(len(atoms) == 12 and [int(a[0]) for a in atoms] == list(range(1, 13)), "atom inventory")
    residues = [next(a[3] for a in atoms if int(a[2]) == i) for i in range(1, 4)]
    require(residues == spec["residues"], "residue sequence")
    require(sum(float(a[6]) for a in atoms) == -1.0, "net charge")
    virtual = [v for section, _, v in rows if section == "virtual_sitesn"]
    require(virtual == [["4", "2", "6", "5", "3", "2"]], "TRP virtual-site construction")
    improper = [v for section, _, v in rows if section == "dihedrals" and v[4] == "2"]
    require(improper == [["6", "5", "3", "2", "2", "180.0", "100.0"]], "TRP improper")
    proper = [(index, v) for section, index, v in rows if section == "dihedrals" and v[4] == "1"]
    require(len(proper) == 2, "exactly two scFix proper terms")
    lines = raw.decode("utf-8").splitlines(keepends=True)
    off_lines = list(lines)
    changes = []
    for (index, v), (quad, phase) in zip(proper, spec["targets"]):
        require(len(v) == 8 and list(map(int, v[:4])) == quad, "target quadruplet")
        require(float(v[5]) == phase and v[6] == "75" and v[7] == "1", "target parameters")
        body, sep, comment = lines[index].partition(";")
        token = list(re.finditer(r"\S+", body))[6]
        off_lines[index] = body[:token.start()] + "0" + body[token.end():] + sep + comment
        changes.append({"line_1based": index + 1, "atoms_1based": quad, "phase_degrees": phase,
                        "function": 1, "multiplicity": 1, "k_A": 75, "k_OFF": 0,
                        "A_line": lines[index].rstrip("\n"), "OFF_line": off_lines[index].rstrip("\n")})
    off = "".join(off_lines).encode("utf-8")
    validate_off(raw, off, changes)
    return off, {"sequence": seq, "n_atoms": 12, "net_charge": -1,
                 "residue_order": residues, "changes": changes,
                 "virtual_site_rows": virtual, "improper_rows": improper,
                 "all_other_bytes_unchanged": True, "changed_line_count": 2,
                 "effective_TPR_checked": False}


def validate_off(a, off, changes):
    la, lo = a.splitlines(keepends=True), off.splitlines(keepends=True)
    require(len(la) == len(lo), "line count changed")
    changed = [i for i, (x, y) in enumerate(zip(la, lo)) if x != y]
    require(changed == [x["line_1based"] - 1 for x in changes], "change outside two targets")
    for item in changes:
        i = item["line_1based"] - 1
        require(lo[i].rstrip(b"\n") == item["OFF_line"].encode(), "change outside target k token")


def write_or_verify(path, raw):
    if path.exists():
        require(path.is_file() and not path.is_symlink() and path.read_bytes() == raw,
                "existing output differs: " + str(path))
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as handle:
        handle.write(raw)


def main():
    outputs = {}
    report = {"schema": "p2-g6-aoff-local-itp-candidates-v1", "status": "LOCAL_CANDIDATE_INPUTS_VALIDATED_NOT_MD_GO",
              "MD_authorized_by_this_report": False, "MD_started": False, "remote_access": False,
              "run_count_duration_environment_budget_frozen": False,
              "generator_sha256": sha(Path(__file__).read_bytes()), "rows": [], "negative_checks": []}
    for seq in SPECS:
        mother = MOTHERS / (seq + ".itp")
        raw = mother.read_bytes()
        off, row = prepare(seq, raw)
        a_rel, off_rel = f"itp/{seq}_A.itp", f"itp/{seq}_OFF.itp"
        outputs[a_rel], outputs[off_rel] = raw, off
        diff_rel = f"{seq}_A_to_OFF.diff"
        outputs[diff_rel] = "".join(difflib.unified_diff(raw.decode().splitlines(keepends=True),
                         off.decode().splitlines(keepends=True), fromfile=a_rel, tofile=off_rel)).encode()
        row.update({"mother_path_project_relative": str(mother.relative_to(PROJECT)),
                    "mother_sha256": sha(raw), "A": {"path": a_rel, "sha256": sha(raw), "size": len(raw)},
                    "OFF": {"path": off_rel, "sha256": sha(off), "size": len(off)},
                    "diff": {"path": diff_rel, "sha256": sha(outputs[diff_rel])}})
        for label, bad in (("extra_angle_change", off.replace(b"10 134 25", b"10 134 26", 1)),
                           ("remaining_k75", raw)):
            require(bad != off, "negative check did not mutate")
            try:
                validate_off(raw, bad, row["changes"])
            except ValueError:
                report["negative_checks"].append({"sequence": seq, "case": label, "rejected": True})
            else:
                raise ValueError("negative check accepted: " + label)
        report["rows"].append(row)
    outputs["INPUTS_REPORT.json"] = (json.dumps(report, ensure_ascii=False, indent=2) + "\n").encode()
    # Compute and validate everything before creating any candidate output.
    for rel, raw in outputs.items():
        write_or_verify(HERE / rel, raw)
    print(json.dumps({"status": report["status"], "ITPs": 4, "diffs": 2,
                      "negative_checks_rejected": len(report["negative_checks"]), "MD_started": False}))


if __name__ == "__main__":
    main()
