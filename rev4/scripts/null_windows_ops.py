"""Post hoc (final review, 2026-12-06): base rate of the operational statistics in same-length null windows.
Usage (from the repository root): python rev4/scripts/null_windows_ops.py "$PWD/benchmark" paper_b_generators/final_data/a15_ops_all.csv rev4/results/null_ops.csv"""
import sys, numpy as np, pandas as pd
R=sys.argv[1]; sys.path.insert(0,R)
from cs38 import core
M=core.meta(R); OP=pd.read_csv(sys.argv[2]).set_index(["system","era"])
rows=[]
for info in M["cells"]:
    c=core.Cell(info,R)
    if not c.has_load: rows.append(dict(system=c.system,era=c.era,skip=True)); continue
    ev=c.scope_idx("event"); a,b=c.scopes["event"]
    lo,hi=core.bounds_C1(c,a,ev); med=c.P[ev,core.I50]
    exc=int((c.y[ev]>hi).sum()); need=np.max(c.y[ev]-med); held=np.mean(hi-med)
    L=int(round((b-a)/pd.Timedelta(hours=1)))
    em=c.eval&c.finite; days=sorted(set(pd.Timestamp(d) for d in c.loc[em].dt.normalize()))
    # winter-scope bounds (cal only) for all eval rows
    allix=np.where(em)[0]; wlo,whi=core.bounds_C1(c,None,allix); W=pd.Series(whi,index=allix)
    ex_w=[];ex_c=[];nr=[]
    for d in days:
        s=d; e=d+pd.Timedelta(hours=L)
        if s<b and a<e: continue
        m=em&(c.loc>=s).values&(c.loc<e).values; ix=np.where(m)[0]
        if len(ix)<0.9*L: continue
        ex_w.append((c.y[ix]>W[ix].values).any())
        l2,h2=core.bounds_C1(c,s,ix); ex_c.append((c.y[ix]>h2).any())
        nr.append(np.max(c.y[ix]-c.P[ix,core.I50])/np.mean(h2-c.P[ix,core.I50]))
    o=OP.loc[(c.system,c.era)]
    rows.append(dict(system=c.system,era=c.era,L=L,ev_exc=exc,op_exc=o.C1_exc_hours,need=need/held,op_need=o.needed_headroom_mw/o.C1_headroom_mw,
        n_null=len(ex_c),null_any_exc_cutoff=np.mean(ex_c),null_any_exc_winter=np.mean(ex_w),null_need_med=np.median(nr),null_need_share_ge2=np.mean(np.array(nr)>=2)))
D=pd.DataFrame(rows); D.to_csv(sys.argv[3] if len(sys.argv) > 3 else "null_ops.csv", index=False)
d=D[D.skip!=True] if "skip" in D else D
print("cells",len(d),"events with exc",(d.ev_exc>0).sum())
print("mean share null windows with >=1 upward exc (cutoff scope)",d.null_any_exc_cutoff.mean(),"winter scope",d.null_any_exc_winter.mean())
print("expected # of 37 under null",d.null_any_exc_cutoff.sum())
print("median null need ratio (median over cells)",d.null_need_med.median(),"event need median",d.need.median())
p=d.null_any_exc_cutoff.values; dist=np.array([1.0])
for q in p: dist=np.convolve(dist,[1-q,q])
print("P(>=36 of 37 under null, indep)",dist[36:].sum())
print("events need>=2",(d.need>=2).sum(),"expected from null",d.null_need_share_ge2.sum())
print("median over cells of null share>=1exc",d.null_any_exc_cutoff.median())
