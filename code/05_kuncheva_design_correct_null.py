"""
Editorial point 1: validity of the Kuncheva index when the candidate set is
recalculated inside every subsample.

Kuncheva's correction assumes both subsets are drawn from ONE fixed universe of
P features, giving E[|Si n Sj|] = k^2/P. Here subset i is drawn from candidate
set C_i and subset j from C_j, with C_i != C_j, so that expectation is wrong for
any single P. Under the actual two-stage design, selecting k at random from each:

        E[|Si n Sj|] = k^2 * |C_i n C_j| / (|C_i| * |C_j|)

This script computes |C_i n C_j| exactly for all 435 subsample pairs in each
cohort, derives the design-correct null, and re-expresses every reported
stability value against it.
"""
import numpy as np, pandas as pd, json, itertools
from sklearn.model_selection import StratifiedShuffleSplit

D="/mnt/user-data/uploads/Project Gene (Shilpy mam)/"
PRE, NR, SEED = 2000, 30, 42
KS=[10,25,50,100]
M=['ANOVA','mRMR','ReliefF','LASSO','RF']

def load(f):
    d=pd.read_csv(D+f); y=d['type'].values
    X=d.drop(columns=['samples','type'])
    X=X.drop(columns=[c for c in X.columns if c.startswith('AFFX')])
    return X,y
Xa_df,ya=load("Leukemia_GSE28497.csv"); Xb_df,yb=load("Leukemia_GSE71935.csv")
_sb=set(Xb_df.columns); shared=[c for c in Xa_df.columns if c in _sb]
Xa=Xa_df[shared].values.astype(np.float32); Xb=Xb_df[shared].values.astype(np.float32)
del Xa_df,Xb_df
P_UNIV=Xa.shape[1]
print("shared probe sets (fixed universe P):",P_UNIV)

def candidate_sets(X,y):
    sss=StratifiedShuffleSplit(n_splits=NR,train_size=0.8,random_state=SEED)
    return [set(np.argsort(-X[tr].var(axis=0))[:PRE]) for tr,_ in sss.split(X,y)]

def kuncheva_from_r(r,k,e): return (r-e)/(k-e)
def r_from_kuncheva(I,k,P): return I*(k-k*k/P)+k*k/P

A=json.load(open('results_A.json'))['A']; B=json.load(open('results_B.json'))['B']
out={}
for name,X,y,R in [('GSE28497',Xa,ya,A),('GSE71935',Xb,yb,B)]:
    C=candidate_sets(X,y)
    m=[len(C[i]&C[j]) for i,j in itertools.combinations(range(NR),2)]
    m=np.array(m,dtype=float)
    print(f"\n=== {name} ===")
    print(f"  |C_i n C_j| over {len(m)} pairs: mean {m.mean():.1f}  min {m.min():.0f}  max {m.max():.0f}"
          f"  ({100*m.mean()/PRE:.1f}% of the 2,000-probe candidate set)")
    rec={'overlap_mean':float(m.mean()),'overlap_min':float(m.min()),'overlap_max':float(m.max()),
         'n_pairs':int(len(m)),'methods':{}}
    for k in KS:
        e_design = (k*k*m/(PRE*PRE)).mean()
        rec.setdefault('null',{})[str(k)]={
            'design': float(e_design),
            'fixed_2000': k*k/PRE,
            'fixed_22215': k*k/P_UNIV}
        print(f"  k={k:3d}: E[overlap] design-correct {e_design:7.4f} | "
              f"assuming P=2,000 {k*k/PRE:7.4f} | assuming P={P_UNIV} {k*k/P_UNIV:7.4f}")
    for mth in M:
        rec['methods'][mth]={}
        for k in KS:
            I_pub=R['within'][mth][str(k)]['kuncheva']
            r=r_from_kuncheva(I_pub,k,P_UNIV)            # mean intersection implied by published value
            e=rec['null'][str(k)]['design']
            I_corr=kuncheva_from_r(r,k,e)
            rec['methods'][mth][str(k)]={'published':I_pub,'corrected':float(I_corr),
                                         'delta':float(I_corr-I_pub),'mean_overlap_r':float(r)}
    out[name]=rec

deltas=[abs(v['methods'][mt][str(k)]['delta']) for v in out.values() for mt in M for k in KS]
print(f"\nMaximum absolute change from the design-correct null, all 40 cells: {max(deltas):.4f}")
# rank-order preservation
for name,rec in out.items():
    for k in KS:
        pub=sorted(M,key=lambda mt:-rec['methods'][mt][str(k)]['published'])
        cor=sorted(M,key=lambda mt:-rec['methods'][mt][str(k)]['corrected'])
        assert pub==cor, (name,k,pub,cor)
print("Rank order of the five algorithms is identical before and after correction at every k, both cohorts.")
json.dump(out,open('results_kuncheva_null.json','w'),indent=1)
