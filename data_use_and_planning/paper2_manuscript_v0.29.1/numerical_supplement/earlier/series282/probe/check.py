from pathlib import Path
import csv, math, statistics
ROOT=Path(__file__).resolve().parent
def need(ok,what):
    if not ok:raise ValueError(what)
def table(name):
    with (ROOT/name).open() as f:return list(csv.DictReader(f,delimiter="\t"))
arms_order=sorted(r["run_id"][4:] for r in table("runs.tsv"))
def near(a,b):
    need(math.isclose(a,float(b),rel_tol=0,abs_tol=1e-10),(a,b))

def summarize():
    need(len(set(arms_order))==len(arms_order)==24 and len(reference)==720,"coverage")
    values={}
    for arm in arms_order:
        for k,metric in enumerate("SAE"):
            values[arm,metric]=100*sum(reference[arm,j][k] for j in range(30))/(30*230400)
    keys={"RF":("F25","F5"),"RN":("N25","N5"),"D25":("F25","N25"),"D5":("F5","N5")}
    changes={}
    for row in table("deltas.tsv"):
        contrast=row["contrast"];i=int(row["packing"])
        first,second=keys[contrast]
        need([first,second]==[row["first"],row["second"]],"contrast assignment")
        for m in "SAE":
            def level(c):return values[f"s{i}_k{c[1:]}_{c[0]}",m]
            difference=level(second)-level(first)
            near(difference,row[m])
            changes[contrast,i,m]=difference
    need(len(changes)==72,"deltas")
    fig=table("figure4b.tsv")
    need({(r["contrast"],r["stat"]) for r in fig}=={(c,m) for c in keys for m in "SA"},"panel")
    print("contrast metric  mean_pp   min_pp   max_pp")
    for row in fig:
        c,m=row["contrast"],row["stat"]
        v=[changes[c,i,m] for i in range(1,7)]
        summary=(statistics.mean(v),min(v),max(v))
        for key,x in zip(("mean","lo","hi"),summary):near(x,row[key])
        print(c,m,*[round(x,7) for x in summary])
    print("PASS: 24 paired contrasts (S,A,E); 8 plotted means and packing ranges")

if __name__=="__main__":
    reference={}
    for r in table("counts.tsv"):
        arm=r["arm"];j=int(r["j"])
        need(int(r["ps"])==50500+10000*j and int(r["n"])==230400 and
             r["probe"]=="WFD" and float(r["cut_nm"])==.40 and (arm,j) not in reference,"frame identity")
        s,a,e=(int(r[k]) for k in ("self_open","all_open","extra_blocked"))
        need(0<=a<=s<=230400 and s-a==e,"count balance")
        reference[arm,j]=(s,a,e)
    summarize()
