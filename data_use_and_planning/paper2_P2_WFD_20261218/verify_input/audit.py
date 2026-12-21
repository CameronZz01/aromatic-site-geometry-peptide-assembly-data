"""Independent read-only audit of the eight WFD pilot inputs. No grompp or dynamics.

Run: python3 -B verify_input/audit.py
Input hashes are pinned before reading any P2 result. Only gmx dump is executed.
"""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

P2 = Path(__file__).resolve().parents[1]
P1 = P2.parent / "paper2_P1a_continuation_and_P1b_strength_20261217/inputs"
OLD = P2.parent / "paper2_P1_node_originals_20261218/bjb1/paper2_p1_complete_20261217/B"
FF = ["martini_v3.0.0.itp", "martini_v3.0.0_ions_v1.itp", "martini_v3.0.0_solvents_v1.itp"]
MDP = ["em.mdp", "nvt.mdp", "npt.mdp", "production.mdp"]
FILES = sorted(FF + MDP + ["PEP_0.itp", "index.ndx", "system.gro", "topol.top"])
# sha256 of one lowercase sha256 plus LF per P1 file in FILES order.
SOURCE = {
    (1, 5): "4be825f2d58c5393d66deb9f464d139d46baa8e938ef22ac6f9d9e05be3ba763",
    (1, 25): "badf1a5a199373cfd730992ea0bce0dcd7a9ae6fb4c9279361bb93ceff96476e",
    (2, 5): "cdff94376329c51c88b4b61cc6428dd5f06c6c5fd728bd20833260cd3ce7c777",
    (2, 25): "d0a6143fb72203d67103e6109bab8f7d23d4db4b9d60e84c2b9901433fa0c226",
}
EM_REF = {5: "0d627dc7e612134f69dd20b0eba96ca05f8d050e6f04741a5a3976ef389f9eba",
          25: "17146fcf7a61f03ccbd556e676b71749ab0789fa6fea9276d4fa93ab9149660a"}
CENTRES = {"N": 0.8, "F": 0.95}
VISIBLE = [i for i in range(1, 7801) if i % 13]


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sources(p, k):
    src = P1 / f"WFD_r{p}_k{k}"
    digests = "".join(sha(src / f) + "\n" for f in FILES)
    require(hashlib.sha256(digests.encode()).hexdigest() == SOURCE[p, k], src)
    return src


def rows(path):
    for line in path.read_text().splitlines():
        line = line.partition(";")[0].strip()
        if line:
            yield line


def section_rows(path):
    # Keep CPP directives in sequence so edits within inactive branches cannot hide.
    section = ""
    for line in rows(path):
        if line.startswith("[") and line.endswith("]"):
            section = line[1:-1].strip()
        else:
            yield section, line.split()


def xyz(line):
    return tuple(float(line[j:j+8]) for j in (20, 28, 36))


def check_coordinates(src, dst, name, centre):
    old = (src / "system.gro").read_text().splitlines()
    new = (dst / "system.gro").read_text().splitlines()
    n = int(new[1])
    require(n == int(old[1])+600 == len(new)-3 == len(old)-3+600 and
            new[-1].split() == old[-1].split(), "system size or box")
    atoms = new[2:-1]
    recovered = []
    for i, line in enumerate(atoms, 1):
        require(len(line) == 44 and int(line[15:20]) == i, f"GRO atom {i}")
        if i > 7800 or i % 13:
            recovered.append(line[:15] + f"{len(recovered)+1:5d}" + line[20:])
    require(recovered == old[2:-1], "original peptide, solvent or ion coordinates/order")
    dist = []
    for j in range(0, 7800, 13):
        x = [xyz(a) for a in atoms[j:j+13]]
        def mean(indices):
            return tuple(sum(x[i-1][d] for i in indices)/len(indices) for d in range(3))
        w, f = mean([2, 3, 5, 6]), mean([8, 9, 10])
        require(atoms[j+12][10:15].strip() == name and math.dist(x[12], f) < 0.00087,
                f"F centre {j//13+1}")
        require(math.dist(x[3], w) < 0.0018 and math.dist(mean([2,3,4,5,6]), w) < 0.00036,
                f"W centre {j//13+1}")
        dist.append(math.dist(w, f))
    # Analytic design check only; no force field or energy evaluation.
    return n, {"original_count": len(recovered), "mean_d_nm": sum(dist)/600,
               "max_abs_initial_offset_nm": max(abs(d-centre) for d in dist)}


def check_index(dst, n, group):
    groups = {}
    for section, cols in section_rows(dst / "index.ndx"):
        groups.setdefault(section, []).extend(map(int, cols))
    require(groups == {"Solute": list(range(1, 7801)), "Solvent": list(range(7801, n+1)),
                       group: VISIBLE} and len(groups) == 3 and len(VISIBLE) == 7200,
            "thermostat or compressed-X identity/order")


def topology(src, dst, k, centre):
    require(all(sha(src / f) == sha(dst / f) for f in FF), "Martini library changed")
    top = list(rows(src / "topol.top"))
    top.insert(1, '#include "center.itp"')
    require(list(rows(dst / "topol.top")) == top, "topology includes or molecule order")
    require(list(section_rows(dst / "center.itp")) ==
            [("atomtypes", "ZP2 0.0 0.0 V 0.0 0.0".split())], "new atom type")
    itp = list(section_rows(dst / "PEP_0.itp"))
    extra = [("atoms", "13 ZP2 3 ASP FVC 13 0.0 0.0"),
             ("bonds", f"4 13 6 {centre:.2f} 8000.0"),
             ("virtual_sites3", "13 8 9 10 1 0.3333333333333333 0.3333333333333333"),
             ("exclusions", "13 1 2 3 4 5 6 7 8 9 10 11 12")]
    for section, row in extra:
        itp.remove((section, row.split()))
    require(itp == list(section_rows(src / "PEP_0.itp")), "unexpected PEP change")
    require(("virtual_sitesn", "4 2 6 5 3 2".split()) in itp and
            ("dihedrals", f"2 1 7 8 1 12.3 {k} 1".split()) in itp, "W centre or scFix")


def mdp(path):
    params = {}
    for row in rows(path):
        key, val = row.split("=", 1)
        key = key.strip().replace("_", "-").lower()
        require(key not in params, f"duplicate in {path}: {key}")
        params[key] = " ".join(val.split())
    return params


def check_mdp(src, dst, seeds):
    require(len(set(seeds)) == 4 and all(0 < x < 2**31-1 for x in seeds), "RNG seeds")
    for i, f in enumerate(MDP):
        base = mdp(src / f)
        if i == 0:
            base["emstep"] = "0.0001"
        else:
            base.update({"ld-seed": str(seeds[i-1]), "lincs-order": "6",
                         "lincs-iter": "2", "compressed-x-grps": "Physical"})
            if i == 1:
                base["gen-seed"] = str(seeds[3])
            if i == 3:
                base.update(nsteps="1250000", nstlog="10000")
        actual = mdp(dst / f)
        require(actual == base, f"{f}: {set(base.items()) ^ set(actual.items())}")


def dump(path):
    # Read only: no preprocessor, trajectory processing or integration.
    return subprocess.run(["gmx", "dump", "-s", str(path)], check=True,
                          capture_output=True, text=True, timeout=30).stdout


def binary(text):
    head, rest = text.split("moltype (0):", 1)
    pep = rest.split("moltype (1):", 1)[0]
    params = {int(i): (typ, values) for i, typ, values in
              re.findall(r"functype\[(\d+)\]=(\w+), (.+)", head)}
    terms = []
    for i, typ, ids in re.findall(r"type=(\d+) \((\w+)\) +([0-9 ]+)", pep):
        fun, values = params[int(i)]
        require(fun == typ, "TPR force type")
        terms.append((typ, tuple(map(int, ids.split())), values))
    exclusions = {int(i): set(map(int, v.split(","))) for i, v in
                  re.findall(r"excls\[(\d+)\]\[num=\d+\]=\{([^}]+)\}", pep)}
    atoms = re.findall(r"atom\[ *\d+\]=\{type= *(\d+), typeB= *(\d+), (.+)\}", rest)
    nat = int(re.search(r"atnr=(\d+)", head).group(1))
    lj = {(i, j): params[nat*i+j] for i in range(nat) for j in range(nat)}
    return atoms, terms, exclusions, lj


def check_em(ref, dst, n, centre, k):
    text = dump(dst / "em.tpr")
    atoms, terms, exc, lj = binary(text)
    old_atoms, old_terms, old_exc, old_lj = ref
    require([len(x) for x in ref] == [15, 32, 12, 64] and
            (len(atoms), len(terms), len(exc), len(lj)) == (16, 34, 13, 81), "TPR table sizes")
    require(re.findall(r"#molecules\s*=\s*(\d+)", text) == ["600", str(n-7800-2046), "1323", "723"]
            and re.search(r"integrator\s*=\s*steep", text)
            and re.search(r"emstep\s*=\s*0\.0001\s", text), "EM input or molecule count")
    # TPR renumbers atom types by first use. Verify the permutation and both LJ matrix axes.
    perm = {}
    for before, after in zip(old_atoms, atoms[:12]+atoms[13:]):
        a, b = int(before[0]), int(after[0])
        require(before[2] == after[2] and before[0] == before[1] and after[0] == after[1]
                and perm.setdefault(a, b) == b, "atom properties changed")
    z = int(atoms[12][0])
    require(set(perm.values()) == set(range(9))-{z} and
            atoms[12][0] == atoms[12][1] and "VSite" in atoms[12][2] and
            'type[12]={name="ZP2",nameB="ZP2"}' in text, "TPR ZP2 type")
    def values(s):
        return [float(x) for x in re.findall(r"=\s*([+\-.\deE]+)", s)]
    require(values(atoms[12][2])[:4] == [0]*4, "TPR FVC mass or charge")
    require(all(lj[perm[i],perm[j]] == v for (i,j),v in old_lj.items()), "original LJ matrix")
    require(all(t == "LJ_SR" and values(v) == [0,0] for (i,j),(t,v) in lj.items()
                if z in (i,j)), "ZP2 nonzero LJ")
    require(exc[12] == set(range(13)) and all(exc[i] == old_exc[i] | {12} for i in range(12)),
            "TPR exclusions")
    require([t for t in terms if 12 not in t[1]] == old_terms, "unchanged original bonded terms")
    extra = {(typ,ids): values(param) for typ,ids,param in terms if 12 in ids}
    require(extra["HARMONIC", (3,12)] == [centre,8000]*2 and
            len(extra["VSITE3", (12,7,8,9)]) == 2 and
            all(abs(v-1/3) < 2e-8 for v in extra["VSITE3", (12,7,8,9)]), "TPR distance potential")
    require(any(t == "PDIHS" and idx == (1,0,6,7) and values(v)[1::2] == [k,k]
                for t,idx,v in terms), "TPR scFix")
    coords = re.findall(r"\bx\[ *(\d+)\]=\{([^}]+)\}", text)
    require(len(coords) == n, "TPR coordinates")
    for j, line in enumerate((dst / "system.gro").read_text().splitlines()[2:-1]):
        idx, vec = coords[j]
        require(int(idx) == j and math.dist(xyz(line), tuple(map(float, vec.split(",")))) < 1e-5,
                f"TPR coordinate {j}")


def main():
    pilot = P2 / "pilot"
    manifest = json.loads((pilot / "manifest.json").read_text())
    refs, report, by_parent = {}, {}, {}
    for k, digest in EM_REF.items():
        old = OLD / f"WFD_r1_k{k}/em.tpr"
        require(sha(old) == digest, old)
        refs[k] = binary(dump(old))
    for p,k in SOURCE:
        src = sources(p, k)
        for label, centre in CENTRES.items():
            name = f"p{p}_k{k}_{label}"
            dst, entry = pilot / name, manifest[name]
            files = {f: sha(dst / f) for f in FILES+["center.itp"]}
            require(files == entry["hashes"] and entry["k"] == k and entry["r0"] == centre, name)
            topology(src, dst, k, centre)
            n, details = check_coordinates(src, dst, "FVC", centre)
            require(n == entry["n"], "manifest count")
            check_index(dst, n, "Physical")
            check_mdp(src, dst, entry["seeds"])
            common = {f:v for f,v in files.items() if f != "PEP_0.itp"}
            require(common == by_parent.setdefault(p, common), "within-parent nonintervention changes")
            check_em(refs[k], dst, n, centre, k)
            report[name] = dict(details, em_tpr_sha256=sha(dst / "em.tpr"))
    require(set(manifest) == set(report) and len(report) == 8, "arm identities")
    require(len({s for a in manifest.values() for s in a["seeds"]}) == 8, "seed reuse across parents")
    print(json.dumps(dict(status="PASS_INPUTS_AND_LOCAL_EM_TPR_ONLY",
                          formula="U_bias = 0.5 * 8000 * (d_nm - r0_nm)^2 kJ/mol per WFD",
                          manifest_sha256=sha(pilot / "manifest.json"), arms=report), indent=2))


if __name__ == "__main__":
    main()


