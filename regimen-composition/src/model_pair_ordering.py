import sys, itertools
D="/Users/katiito/Library/CloudStorage/Dropbox/Work/HIV_drugresistance/Prediction"
sys.path.insert(0,D)
from score_intracellular import make_P, window, SYN, OBS
P=make_P("intracellular")
drugs=[d for d in P if d in SYN]
print("parameterised drugs:",sorted(drugs))
# window of each drug within each 3-drug regimen
W={}
for ds in itertools.combinations(sorted(drugs),3):
    W[ds]={d:window(P,list(ds),d,SYN[d]) for d in ds}
flips=[]
for (A,B) in itertools.combinations(sorted(drugs),2):
    orders={}
    for ds,w in W.items():
        if A in ds and B in ds:
            C=[x for x in ds if x not in (A,B)][0]
            orders[C]=(w[A],w[B])
    firstA=[C for C,(a,b) in orders.items() if a>b]
    firstB=[C for C,(a,b) in orders.items() if b>a]
    if firstA and firstB:
        flips.append((A,B,orders,firstA,firstB))
print(f"\npairs whose model order flips with the third drug: {len(flips)}")
for A,B,orders,fa,fb in flips:
    print(f"\n{A} vs {B}:  {A} first with +{','.join(sorted(fa))}   |   {B} first with +{','.join(sorted(fb))}")
    for C in sorted(orders, key=lambda c: orders[c][0]-orders[c][1]):
        a,b=orders[C]
        print(f"   +{C:4}  w({A})={a:7.1f}d  w({B})={b:7.1f}d  diff={a-b:+8.1f}" + ("   <-- observed regimen" if ",".join(sorted([A,B,C])) in OBS else ""))
