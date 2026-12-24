"""Verify the exact per-arm topology against the project release before interpreting areas."""
from sasa import ROOT, P2, RUNS, HERE, MAIN, inputs, read, sha, dump, beads
import os

def verified():
    base = ROOT / "paper2_P1_continuation_and_packing_originals_20261217"
    deriv = ROOT.parent / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived"
    extra = {
        "KWW":base/"xb3n/second_paper_g4hh6_v0_1_20261017/package/itp/KWW_H.itp",
        "FFK":deriv/"SECOND_STAGE_DIRECT_INTERVENTIONS_20261017/FF6/v0_2_package/itp/FFK_H.itp",
        "KFF":deriv/"SECOND_STAGE_DIRECT_INTERVENTIONS_20261017/FF6/v0_2_package/itp/KFF_H.itp",
        "WFD":base/"bj1/second_paper_G6_singleterm6_20261024/itp/WFD_H.itp",
        "WDF":base/"bj1/second_paper_G6_AOFF12_20261022/itp/WDF_OFF.itp",
        "WKW":base/"m3/second_paper_scfix_dihedral_off_low_v0_1/package/itp/WKW_OFF.itp",
        "FKF":deriv/"OFF_scfix_PREP_20261002/itp/FKF_OFF.itp"}
    refs={r["path"]:r["sha256"] for m in (RUNS.parent/"manifests").glob("inputs__cg_collective*MANIFEST.tsv")
          for r in read(m) if r["path"].endswith("/PEP_0.itp")}
    rows={r["run_id"]:r for r in read(RUNS) if r["group"]=="cg_collective_term_operation"}
    out=[]
    for seq,arm,start,uid,n,src,digest,template,source,ap in inputs():
        main=arm in MAIN
        actual=template if main or arm=="A" else extra[seq]
        if main:
            identity=P2/"production"/uid/"PEP_0.itp"
            ref=os.path.relpath(identity,ROOT)
            want=sha(identity)
        else:
            ref=f'cg_collective_term_operation/{rows[uid]["run_dir"]}/PEP_0.itp'
            want=refs[ref]
        assert sha(actual)==want,(uid,actual,want,sha(actual))
        result=beads(seq,actual,main)
        assert result==beads(seq,template,main),uid
        roles,bb,radii,types=result
        out.append(dict(uid=uid,reference=ref,verified_topology=os.path.relpath(actual,ROOT),verified_sha256=want,
                        template=os.path.relpath(template,ROOT),template_sha256=sha(template),same_order_types_radii=True,
                        n=n,beads=len(roles),excluded="13:FVC" if main else "none",
                        trp4_indices=",".join(str(i+4) for a,i in zip(seq,bb) if a=="W"),
                        roles=",".join(roles),types=",".join(types),radius_nm=",".join(map(str,radii)),
                        xtc_source=source,xtc_sha256=digest))
    return out

if __name__=="__main__":
    rows=verified()
    dump(HERE/"topology.tsv",rows)
    print(len(rows),"matched arm-specific topologies; all bead roles, names, order, types and radii matched")
