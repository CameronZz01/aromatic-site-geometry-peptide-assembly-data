"""Synthetic XDR written inside a transient local directory. No production outputs."""
import tempfile
from verify import D, ARMS, inputs, compare, np, Path, json, DIGEST, sha, BEADS, tpr_order, need
from MDAnalysis.lib.formats.libmdaxdr import XTCFile, TRRFile


def toy(x,t,case):
    a=np.arange(90,dtype="f4").reshape(30,3)*.03741
    with XTCFile(str(x),"w") as xt, TRRFile(str(t),"w") as tr:
        for i in range(51):
            box=np.eye(3,dtype="f4")*(18.+i*.01)
            whole=a+i*.0123
            selected=whole[:26].reshape(2,13,3)[:,:12].reshape(24,3).copy()
            if i==25 and case=="contiguous":
                selected=whole[:24].copy()
            if i==25 and case=="permuted":
                selected[[0,4]]=selected[[4,0]]
            if case=="wrong_xtc_count":
                selected=selected[:-1]
            xt.write(selected,box,i*1000+int(case=="step" and i==19),i*20.,1000.)
            if i%25 or (case=="missing" and i==25):
                continue
            if i==25:
                if case=="nonfinite": whole[-1,0]=np.nan
                if case=="box": box[0,0]+=.2
            tr.write(whole,None,None,box,i*1000,i*20.+int(case=="time" and i==25),0.,30)
    if case=="truncated":
        t.write_bytes(t.read_bytes()[:-1])
    if case=="extra":
        x.write_bytes(x.read_bytes()+b"\0")


def main():
    counts={arm:inputs(arm) for arm in ARMS}
    name=" ".join(f'atom[{i}]={{name="{v}"}}' for i,v in enumerate(BEADS+["W","NA","CL"]))
    mock="dt = 0.02\nnsteps = 17500000\nnstxout = 25000\nnstxout-compressed = 1000\n"
    mock+=' '.join(f'moltype = {i} "{s}" #molecules = {n}' for i,(s,n) in
                   enumerate(zip(["PEP_0","W","NA","CL"],[600,53783,1323,723])))
    mock+=' '.join(f'residue[{i}]={{name="{s}"}}' for i,s in enumerate(["TRP","PHE","ASP","W","NA","CL"]))
    mock+=' '.join(f'resind= {v} ' for v in [0]*6+[1]*4+[2]*3+[0]*3)+name
    tpr_order(mock,63629)
    try:
        tpr_order(mock.replace('"FVC"','"BB"'),63629)
    except ValueError as e:
        need(str(e)=="TPR beads",e)
    else:
        raise RuntimeError("FVC mislabeling accepted")
    failures={"contiguous":"coordinate order","permuted":"coordinate order",
              "step":"XTC grid","missing":"TRR grid","nonfinite":"TRR xyz","box":"TRR box",
              "time":"TRR grid","wrong_n":"TRR layout","truncated":"truncated","extra":"trailing",
              "wrong_xtc_count":"XTC layout"}
    with tempfile.TemporaryDirectory(dir=D) as tmp:
        for case in ['ok',*failures]:
            x,t=[Path(tmp)/(case+'.'+ext) for ext in ('xtc','trr')]
            toy(x,t,case)
            try:
                r=compare(x,t,30+(case=="wrong_n"),chains=2,last=50000)
            except ValueError as e:
                need(case in failures and str(e).startswith(failures[case]),(case,e))
            else:
                need(case=='ok' and r['matched_frames']==3 and r['xtc_frames']==51 and
                     r["xtc_sha256"]==sha(x) and r["trr_sha256"]==sha(t),case)
                good=r
    result=dict(status="SYNTHETIC_ONLY",formal_outputs_read=0,formal_inputs_checked=len(counts),
                manifest_sha256=DIGEST,synthetic=good,rejected=list(failures)+["mock_tpr_bead"],
                scripts={p.name:sha(p) for p in [D/"verify.py",Path(__file__)]})
    print(json.dumps(result,sort_keys=True))
    (D/"synthetic_result.json").write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")


if __name__=="__main__":
    main()
