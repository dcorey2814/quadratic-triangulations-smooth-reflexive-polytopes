"""Realizability of a winner assignment: find heights (cutting-plane LP with HiGHS)."""
import time, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
import qtn
_lib=qtn._lib
N=NF=NP=0
# static arrays
PA=np.array([_lib.qt_pair_a(p) for p in range(NP)],dtype=np.int32) if False else None
def _static():
    global PA,PB,FS,PF,N,NF,NP
    N,NF,NP=qtn.N,qtn.NF,qtn.NP
    import ctypes
    PA=np.zeros(NP,dtype=np.int32); PB=np.zeros(NP,dtype=np.int32)
    # faster: use fibre_start and per pair a,b via loops in C? do a quick numpy through ctypes calls in chunks
    for p in range(NP):
        PA[p]=_lib.qt_pair_a(p); PB[p]=_lib.qt_pair_b(p)
    FS=np.array([_lib.qt_fibre_start(f) for f in range(NF)]+[NP],dtype=np.int64)
    PF=np.repeat(np.arange(NF,dtype=np.int32), np.diff(FS))
_static_done=False
def static():
    global _static_done
    if not _static_done:
        t0=time.time(); _static(); _static_done=True; print("static tables",round(time.time()-t0,1),"s",flush=True)

def verify(h, winners):
    """h float array; returns (min slack over all fibres, runner-up pair per fibre, slack per fibre)."""
    ps=h[PA]+h[PB]
    win_val=ps[winners]               # per fibre
    slack=ps-win_val[PF]              # per pair; 0 at winner
    slack_nw=slack.copy(); slack_nw[winners]=np.inf
    # per fibre min over non-winners
    order=np.lexsort((slack_nw, PF))
    first=np.searchsorted(PF[order], np.arange(NF))
    runner=order[first]
    sl=slack_nw[runner]
    single=~np.isfinite(sl)          # fibres with a single decomposition: no constraint
    return sl, runner, single

def realize(winners, h0=None, max_rounds=12, B=1e6, verbose=True, extra_rows=None):
    """winners: int32[NF] pair index per fibre. Returns (status, h) with integer heights if realizable."""
    static()
    winners=np.asarray(winners,dtype=np.int64)
    h=np.zeros(N) if h0 is None else np.asarray(h0,dtype=float)
    active=set()
    if extra_rows: active.update(extra_rows)
    for rnd in range(max_rounds):
        slack,runner,single=verify(h,winners)
        slack=slack[~single]; runner=runner[~single]
        viol=np.flatnonzero(slack<=0.5)
        if verbose: print(f" round {rnd}: min slack {slack.min():.4g}, fibres with slack<=0.5: {len(viol)}, active {len(active)}",flush=True)
        if rnd>0 and slack.min()>0.5:
            return True,h
        # add runner-ups of tight fibres (and always all runner-ups on round 0)
        add = runner if rnd==0 else runner[slack<=2.0]
        active.update(int(x) for x in add)
        rows=np.fromiter(active,dtype=np.int64)
        m=len(rows)
        # constraint: h[pa[q]]+h[pb[q]]-h[pa[w]]-h[pb[w]] - delta >= 0  ->  -( ... ) + delta <= 0
        w=winners[PF[rows]]
        data=[]; ri=[]; ci=[]
        for coef,idx in ((-1,PA[rows]),(-1,PB[rows]),(1,PA[w]),(1,PB[w])):
            data.append(np.full(m,coef,dtype=float)); ri.append(np.arange(m)); ci.append(idx)
        data.append(np.ones(m)); ri.append(np.arange(m)); ci.append(np.full(m,N))
        A=sp.csr_matrix((np.concatenate(data),(np.concatenate(ri),np.concatenate(ci))),shape=(m,N+1))
        A.sum_duplicates()
        c=np.zeros(N+1); c[N]=-1.0   # maximize delta
        bounds=[(-B,B)]*N+[(None,1.0)]
        t0=time.time()
        res=linprog(c,A_ub=A,b_ub=np.zeros(m),bounds=bounds,method='highs',options={'presolve':True,'time_limit':600})
        if verbose: print(f"   LP {m} rows: status {res.status} ({res.message[:40]}) delta={-res.fun if res.status==0 else None} in {time.time()-t0:.1f}s",flush=True)
        if res.status!=0:
            return None,None
        delta=-res.fun
        if delta<=1e-9:
            return False,None
        h=res.x[:N]
    return None,h

def to_integer(h, winners, scale=2**20):
    """round scaled heights to integers and check exactly in the engine; returns int list or None"""
    hi=[int(round(x*scale)) for x in h]
    return hi


LAST_DUAL=[]
def realize_local(winners, h_int, R, delta_target=1.0, max_rounds=30, verbose=False, B=None):
    """Try to realize `winners` by changing only heights of vertices in R (others fixed).
    h_int: current integer heights (list of ints, feasible for the *current* winners). Returns
    (True, new_int_heights) or (False, None) / (None, None) on LP trouble."""
    static()
    winners=np.asarray(winners,dtype=np.int64)
    R=sorted(set(int(v) for v in R)); ridx={v:i for i,v in enumerate(R)}; nR=len(R)
    hf=np.array([float(x) for x in h_int])
    scale=1.0
    # touched fibres: any fibre containing a pair with a vertex in R
    Rmask=np.zeros(N,bool); Rmask[R]=True
    touch_pair=Rmask[PA]|Rmask[PB]
    tf=np.unique(PF[touch_pair])
    # candidate constraint rows: all non-winner pairs in touched fibres
    rows_all=np.concatenate([np.arange(FS[f],FS[f+1]) for f in tf]) if len(tf) else np.zeros(0,np.int64)
    rows_all=rows_all[rows_all!=winners[PF[rows_all]]]
    W=winners[PF[rows_all]]
    # coefficient on R variables: +1 for q's vertices in R, -1 for winner's vertices in R
    def coef_matrix(rows):
        w=winners[PF[rows]]; m=len(rows)
        data=[];ri=[];ci=[]
        for coef,idx in ((-1,PA[rows]),(-1,PB[rows]),(1,PA[w]),(1,PB[w])):
            sel=Rmask[idx]
            data.append(np.full(sel.sum(),coef,float)); ri.append(np.flatnonzero(sel)); ci.append(np.array([ridx[int(v)] for v in idx[sel]],dtype=np.int64))
        data.append(np.ones(m)); ri.append(np.arange(m)); ci.append(np.full(m,nR))
        A=sp.csr_matrix((np.concatenate(data),(np.concatenate(ri),np.concatenate(ci))),shape=(m,nR+1)); A.sum_duplicates()
        # constant part: (hq - hw) restricted to vertices NOT in R
        def fixed_sum(idx): return np.where(Rmask[idx],0.0,hf[idx])
        const=(fixed_sum(PA[rows])+fixed_sum(PB[rows]))-(fixed_sum(PA[w])+fixed_sum(PB[w]))
        # constraint: var part + const - delta >= 0  ->  -(var part) + delta <= const
        return A, const
    def slack_all(x):
        hh=hf.copy(); hh[R]=x
        return (hh[PA[rows_all]]+hh[PB[rows_all]])-(hh[PA[W]]+hh[PB[W]])
    x=hf[R].copy()
    # initial active set: rows with smallest slack per touched fibre (runner-up) + all rows of fibres whose winner is not the current one
    s0=slack_all(x)
    if len(rows_all)==0: return True,[int(v) for v in h_int]
    order=np.lexsort((s0,PF[rows_all])); pf_sorted=PF[rows_all][order]
    tf_rows=np.unique(pf_sorted); first=np.searchsorted(pf_sorted,tf_rows)
    active=set(order[first].tolist())
    active.update(np.flatnonzero(s0<=2.0).tolist())
    for rnd in range(max_rounds):
        act=np.fromiter(active,dtype=np.int64)
        A,const=coef_matrix(rows_all[act])
        c=np.zeros(nR+1); c[nR]=-1.0
        bnd=[(None,None)]*nR+[(None,delta_target)]
        if B is not None: bnd=[(hf[v]-B,hf[v]+B) for v in R]+[(None,delta_target)]
        res=linprog(c,A_ub=A,b_ub=const,bounds=bnd,method='highs',options={'presolve':True})
        if res.status!=0:
            if verbose: print("  LP status",res.status,res.message)
            return None,None
        delta=-res.fun
        if delta<=1e-7:
            # infeasible for strict slack: report the binding rows (fibre, pair) by dual weight
            LAST_DUAL.clear()
            try:
                duals=-res.ineqlin.marginals
                order=np.argsort(-duals)
                for i in order[:60]:
                    if duals[i]<=1e-9: break
                    q=int(rows_all[act[i]]); LAST_DUAL.append((int(PF[q]),q,float(duals[i])))
            except Exception:
                pass
            return False,None
        x=res.x[:nR]
        s=slack_all(x)
        viol=np.flatnonzero(s<0.5*delta)
        if verbose: print(f"  round {rnd}: rows {len(act)}, delta {delta:.3g}, violated {len(viol)}")
        if len(viol)==0:
            # integer rounding: scale so delta*scale >= 8 then round; verify exactly via engine caller
            sc=1.0
            if delta<8: sc=8.0/delta
            newh=[int(v) for v in h_int]
            if sc!=1.0:
                # scale everything (all heights) by sc, then set R
                newh=[int(round(v*sc)) for v in h_int]
            for i,v in enumerate(R): newh[v]=int(round(x[i]*sc))
            return True,newh
        active.update(viol.tolist())
    return None,None
