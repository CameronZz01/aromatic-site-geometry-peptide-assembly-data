"""Second implementation of the time joined and the contact frequency, written from the Methods text (36 matched pairs, 5% limit).

  python check_time_joined.py LABEL_DIR ../data/cluster_contacts_runs.tsv      LABEL_DIR from cluster_labels.py; 22 Dec 2026: 60 runs, largest difference 2e-16"""
import csv, glob, os, re, sys
import numpy as np
O = sys.argv[2]
TAB={(r["peptides"],r["sequence"],r["change"],r["packing"]):r for r in csv.DictReader(open(O),delimiter="\t") if (r["size_limit"],r["beads"],r["gap_ns"],r["follow_ns"])==("5%","adapted","10","20")}
ARM={"A":"unmodified","H":"aromatic term","OFF":"both terms","TA__PA":"unmodified","TOFF__POFF":"both terms"}
def runs():
    for f in sorted(glob.glob(sys.argv[1] + "/*.npz")):
        n=os.path.basename(f)
        m=re.match(r"(WFD_r|KWW_slo|KFF_saz|FFK_saz)(\d)_(A|H|OFF)\b",n) or re.match(r"(WFD_r|KWW_slo|KFF_saz|FFK_saz)(\d)_(A|H|OFF)_",n)
        if m: yield f,(("1200" if m[1][1:3]=="FF" or m[1][:3]=="FFK" else "600"),m[1][:3],ARM[m[3]],m[2]); continue
        m=re.match(r"N200@\w+?__(WFD|KWW)__(TA__PA|TOFF__POFF)__(\w\d)\.npz",n)
        if m: yield f,("200",m[1],ARM[m[2]],m[3])
def together(L,a,b,t):
    n=L[t].max()+1; x=np.bincount(L[t][a],minlength=n); y=np.bincount(L[t][b],minlength=n); return (x*y).sum()/(len(a)*len(b))
out={}
for f,k in runs():
    L=np.load(f)["label"].astype(np.int64); T,N=L.shape; need=0.05*N; ev=[]; chances=0
    for t in range(T-1):
        lab,cnt=np.unique(L[t],return_counts=True); big=[np.flatnonzero(L[t]==c) for c in lab[cnt>=need]]
        for i in range(len(big)):
            for j in range(i+1,len(big)):
                a,b=big[i],big[j]
                if any(together(L,a,b,s)>=0.5 for s in range(max(0,t-10),t)): continue
                chances+=1
                if together(L,a,b,t+1)>=0.5:
                    if t+1+20<=T: ev.append(np.mean([together(L,a,b,s) for s in range(t+1,t+21)]))
                    else: ev.append(None)
    full=[e for e in ev if e is not None]; out[k]=(np.mean(full) if full else np.nan,len(full),1000*len(ev)/max(chances,1))
worst=0; miss=0
for k,(v,n,m) in out.items():
    r=TAB.get(k)
    if r is None: miss+=1; print("no table row",k); continue
    d=abs(v-float(r["kept"])); worst=max(worst,d)
    if d>1e-6 or n!=int(r["followed"]) or abs(m-float(r["meetings_per_1000"]))>1e-6: print("differs",k,round(v,4),round(float(r["kept"]),4),n,r["followed"],round(m,3),round(float(r["meetings_per_1000"]),3))
low=tot=0; b=[]; a=[]
for k in out:
    if k[2]=="unmodified": continue
    u=out[k[0],k[1],"unmodified",k[3]][0]; v=out[k][0]; tot+=1; low+=v<u; b.append(u); a.append(v)
print("runs",len(out),"largest difference in time joined",worst,"| pairs",tot,"lower",low,"mean",100*np.mean(b),100*np.mean(a))
