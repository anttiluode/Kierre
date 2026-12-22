"""Do two instruments that share no table see the same geometry of laws?

Eye A: every multiplication table of size 2 and 3, one per isomorphism class (3,340).
Eye B: x*y = a x + b y + c mod 5, 7, 11, 13 (3,996).
Things: the 4,694 laws of order <= 4, one per known equivalence class. Truth: the Equational Theories Project's finished map.

    python two_eyes.py [path to the Luotain repository, default ../Luotain]
"""
import itertools, pathlib, sys
from multiprocessing import Pool
import numpy as np
ROOT = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parent.parent / "Luotain")
sys.path.insert(0, str(ROOT / "note"))
import check_witnesses as cw   # Luotain's law parser and evaluator

def tabs(n):
    # all tables of size n, one per isomorphism class
    A=np.array(list(itertools.product(range(n),repeat=n*n)),dtype=np.int64)
    w=n**np.arange(n*n)[::-1]; best=A@w
    for p in itertools.permutations(range(n)):
        p=np.array(p); inv=np.argsort(p)
        ix=(inv[:,None]*n+inv[None,:]).ravel()
        best=np.minimum(best,p[A[:,ix]]@w)
    return A[best==A@w].reshape(-1,n,n)
T={2:tabs(2),3:tabs(3)}
L={p:np.array(list(itertools.product(range(p),repeat=3))) for p in (5,7,11,13)}
def f(s):
    l=cw.parse(s)
    return (np.concatenate([cw.on_tables(l,t,n) for n,t in T.items()]),
            np.concatenate([cw.on_linear(l,P,p,1) for p,P in L.items()]))

def main():
    laws=[x.strip() for x in open(ROOT/"data/etp/eq_size5.txt",encoding="utf8") if x.strip()][:4694]
    O=np.load(ROOT/"data/etp/outcomes_2024-11-10.npz")["outcomes"]
    with Pool(4) as p: r=p.map(f,laws,chunksize=60)
    X=np.array([a for a,_ in r]).astype(float); Y=np.array([b for _,b in r]).astype(float)
    T=np.isin(O,[0,3]); np.fill_diagonal(T,True)
    eq=T&T.T; cls=np.array([np.flatnonzero(r)[0] for r in eq]); reps=np.unique(cls); print("classes",len(reps))
    X,Y,Tr=X[reps],Y[reps],T[np.ix_(reps,reps)]
    print("distinct fingerprints A,B,both:",*(len(np.unique(M,axis=0)) for M in (X,Y,np.hstack([X,Y]))))
    def order(M): return (M@(1-M).T)==0   # fp(i) subset fp(j)
    off=~np.eye(len(X),dtype=bool)
    for n,M in (("A tables",X),("B linear",Y),("both",np.hstack([X,Y]))):
        P=order(M); print(n,"true implications contradicted",int((Tr&~P)[off].sum()),"| false ones caught %.4f"%((~P)&~Tr&off)[~Tr&off].mean())
    PA,PB=order(X),order(Y)
    sx,sy=X.sum(1),Y.sum(1); k=(sx>0)&(sy>0)&(sx<X.shape[1])&(sy<Y.shape[1])
    # keep laws where each eye sees something, and collapse duplicates in either eye
    idx=np.flatnonzero(k); print("both eyes see something:",len(idx))
    def phi(M): 
        Z=M-M.mean(1,keepdims=True); Z/=np.linalg.norm(Z,axis=1,keepdims=True); return Z@Z.T
    rng=np.random.default_rng(0)
    def test(idx,name,B=500):
        GA,GB=phi(X[idx]),phi(Y[idx]); n=len(idx); iu=np.triu_indices(n,1)
        lsA,lsB=np.log(sx[idx]),np.log(sy[idx])
        par=[cw.parse(laws[reps[i]]) for i in idx]
        def ops(t): return 0 if isinstance(t,int) else 1+ops(t[0])+ops(t[1])
        def lv(t): return [t] if isinstance(t,int) else lv(t[0])+lv(t[1])
        F=np.array([[p[2],ops(p[0])+ops(p[1]),ops(p[0]),len(set(lv(p[0]))&set(lv(p[1]))),lv(p[0])[0]==lv(p[1])[0],lv(p[0])[-1]==lv(p[1])[-1],len(set(lv(p[0]))^set(lv(p[1])))==0] for p in par],float)
        C=[np.ones(len(iu[0]))]
        for v in list(F.T)+[lsA,lsB]:
            C+= [np.abs(v[iu[0]]-v[iu[1]]), v[iu[0]]+v[iu[1]], v[iu[0]]*v[iu[1]]]
        Q,_=np.linalg.qr(np.array(C).T+1e-12*rng.normal(size=(len(iu[0]),len(C))))
        res=lambda v:v-Q@(Q.T@v)
        a,b=GA[iu],GB[iu]; r=np.corrcoef(a,b)[0,1]; ra,rb=res(a),res(b); pr=np.corrcoef(ra,rb)[0,1]
        # null: shuffle law identity among laws of similar strength in B (20 strata)
        o=np.argsort(sy[idx],kind="stable"); st=np.array_split(o,20); nul=[];pn=[]
        Ra=np.zeros((n,n));Ra[iu]=ra;Rb=np.zeros((n,n));Rb[iu]=rb;Rb+=Rb.T
        for _ in range(B):
            p=np.arange(n)
            for s in st: p[s]=rng.permutation(s)
            nul.append(np.corrcoef(a,GB[np.ix_(p,p)][iu])[0,1]); pn.append(np.corrcoef(ra,Rb[np.ix_(p,p)][iu])[0,1])
        print(f"{name}: n={n} Gram r={r:.3f} (strength-matched shuffle mean {np.mean(nul):.3f} max {max(nul):.3f}); after removing syntax+strength r={pr:.3f} (shuffle max {max(pn):.3f})")
    test(idx,"all",200)
    _,u=np.unique(np.hstack([Y[idx]]),axis=0,return_index=True); test(idx[np.sort(u)],"one law per B-fingerprint",200)
    # does the shared geometry carry the true logic? agreement of orders
    s=np.ix_(idx,idx); o=~np.eye(len(idx),dtype=bool); a,b,t=PA[s][o],PB[s][o],Tr[s][o]
    print("order: A-says-yes %.3f; P(B yes|A yes) %.3f vs P(B yes|A no) %.3f"%(a.mean(),b[a].mean(),b[~a].mean()))
    print("precision for truth: A %.3f B %.3f both %.3f base %.3f"%(t[a].mean(),t[b].mean(),t[a&b].mean(),t.mean()))


if __name__ == "__main__": main()
