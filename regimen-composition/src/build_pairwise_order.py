import pandas as pd, itertools, sys
from scipy.stats import fisher_exact
D="/Users/katiito/Library/CloudStorage/Dropbox/Work/HIV_drugresistance/Prediction/"
RES=3; MIN_N=80
summ=pd.read_csv(D+"sierra_patient_summary.csv",low_memory=False)
qc=pd.read_csv(D+"sierra_sequence_qc.csv",low_memory=False)
bad=set(qc[qc.warnings.fillna("").str.contains("SEVERE_WARNING|CRITICAL")].PtID)
summ=summ[~summ.PtID.isin(bad)]
def col(d):
    a={"APV":"FPV"}; d2=a.get(d,d)
    for c in (f"level_{d}",f"level_{d}/r",f"level_{d2}",f"level_{d2}/r"):
        if c in summ.columns: return c
    return None
sizes=summ.full_regimen.value_counts()
regs=[r for r,n in sizes.items() if n>=MIN_N and isinstance(r,str) and r.count(",")==2]
rows=[]
for rg in regs:
    drugs=rg.split(",")
    cols=[col(d) for d in drugs]
    if any(c is None for c in cols): continue
    d=summ[summ.full_regimen==rg][["PtID"]+cols].copy()
    d.columns=["PtID"]+drugs
    for x in drugs: d[x]=pd.to_numeric(d[x],errors="coerce")
    d=d.dropna()
    if len(d)<MIN_N: continue
    fail={x:d[x]>=RES for x in drugs}
    nres=sum(fail.values())
    for A,B in itertools.combinations(sorted(drugs),2):
        third=[x for x in drugs if x not in (A,B)][0]
        a,b=fail[A],fail[B]
        # discordant pairs: exactly one of A,B failed
        nA=int((a&~b).sum()); nB=int((b&~a).sum())
        # stricter: patient resistant to exactly one drug overall
        sA=int((a&~b&(nres==1)).sum()); sB=int((b&~a&(nres==1)).sum())
        rows.append(dict(pair=f"{A}|{B}",A=A,B=B,third=third,regimen=rg,n=len(d),
                         nA=nA,nB=nB,pA=nA/(nA+nB) if nA+nB else float("nan"),
                         sA=sA,sB=sB,psA=sA/(sA+sB) if sA+sB else float("nan")))
df=pd.DataFrame(rows)
df.to_csv("/private/tmp/claude-501/s/603864916101/scratchpad/pairwise_order.csv",index=False)
print(f"regimens analysed: {df.regimen.nunique()}")
for pair,g in df.groupby("pair"):
    if len(g)<2: continue
    g=g.sort_values("pA")
    flip = (g.pA.min()<0.5) and (g.pA.max()>0.5)
    sflip = (g.psA.min()<0.5) and (g.psA.max()>0.5)
    print(f"\n=== {pair}   {'*** FLIP (discordant)' if flip else ''} {'*** FLIP (single-res)' if sflip else ''}")
    for _,r in g.iterrows():
        print(f"  +{r.third:4} ({r.regimen:14}, n={r.n:5d})  P({r.A} first)={r.pA:.3f}  [{r.nA:4d} v {r.nB:4d}]   single-res: {r.psA if r.psA==r.psA else float('nan'):.3f} [{r.sA:3d} v {r.sB:3d}]")
    if flip:
        lo=g.iloc[0]; hi=g.iloc[-1]
        odds,p=fisher_exact([[int(lo.nA),int(lo.nB)],[int(hi.nA),int(hi.nB)]])
        print(f"  extremes differ: Fisher p={p:.2e}  (+{lo.third} vs +{hi.third})")
