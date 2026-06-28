"""
sorrel_tm.py -- INDEPENDENT thermodynamic transfer matrix for the AF-Ising sorrel-net
residual entropy. The gold-standard decorrelation check (notes/sorrel_state.md TODO):
NOT via Pro's Pfaffian/Mahler polynomial -- purely from the triangle combinatorics (NAE rule).

Lattice (arXiv:1207.5836 / Pro construction): 8-site cell, 6 corner-shared triangles/cell.
T=0 AF-Ising ground states = every triangle NOT-all-equal (NAE = 2up1down or 1up2down).
Basis: alpha0 beta1 gamma2 delta3 epsilon4 zeta5 eta6 iota7.

TRIS (anchor cell (i,j)), offsets (di,dj,basis):
 1 (a,b,d)            : (0,0,0)(0,0,1)(0,0,3)   intra-cell
 2 (d,e,eta)          : (0,0,3)(0,0,4)(0,0,6)   intra-cell
 3 (g,e,z)            : (0,0,2)(0,0,4)(0,0,5)   intra-cell
 4 (a, g_{0,-1}, eta_{-1,0}) : (0,0,0)(0,-1,2)(-1,0,6)  couples i<->i-1 (eta) and j<->j-1 (g)
 5 (b, g, iota_{-1,0})       : (0,0,1)(0,0,2)(-1,0,7)   couples i<->i-1 (iota)
 6 (d, z_{0,-1}, iota_{0,-1}): (0,0,3)(0,-1,5)(0,-1,7)  couples j<->j-1 (z,iota)

COLUMN TRANSFER in the i-direction, width W (periodic in j).
 boundary carried column->column  : b = (eta_j, iota_j) for j=0..W-1   [used by next col's T4,T5]
 carry inside a column (cell j-1 -> j): (gamma_{j-1}, zeta_{j-1}, iota_{j-1})  [for T4,T6]
T(W)[bprev, bnext] = # of valid columns whose right boundary is bnext, compatible with left bprev.

Validation (independent of Pro): Tr[T(1)^1]=40 ; Tr[T(2)^2]=4,921,350.
Then S/N = lim_W ln lambda_max(T(W)) / (8 W)  -> must hit 0.4818176528785.
Tr[T(L)^L] = exact L x L torus count (L=3,4 are new).
"""
import numpy as np

# ---- cell configs (a,b,g,d,e,z,eta,iota) passing the 3 intra-cell triangles ----
def cell_configs():
    out = []
    for bits in range(256):
        a=bits&1; b=(bits>>1)&1; g=(bits>>2)&1; d=(bits>>3)&1
        e=(bits>>4)&1; z=(bits>>5)&1; h=(bits>>6)&1; ii=(bits>>7)&1
        if a==b==d:  continue   # T1 NAE(a,b,d)
        if d==e==h:  continue   # T2 NAE(d,e,eta)
        if g==e==z:  continue   # T3 NAE(g,e,z)
        out.append((a,b,g,d,e,z,h,ii))
    return out
CC = cell_configs()

def build_T(W):
    """Exact integer column-transfer matrix (dtype=object), dim 2^(2W). Reference (slow)."""
    nb = 2*W; dim = 1 << nb
    T = np.zeros((dim, dim), dtype=object)
    for bprev in range(dim):
        hp = [(bprev >> (2*j)) & 1 for j in range(W)]      # eta_prev per cell j  (T4)
        ip = [(bprev >> (2*j+1)) & 1 for j in range(W)]    # iota_prev per cell j (T5)
        for seed in range(8):                              # ring seed = (g,z,iota) of cell W-1
            gs=seed&1; zs=(seed>>1)&1; isd=(seed>>2)&1
            dp = {(gs, zs, isd, 0): 1}                      # (carry g,z,iota ; bnext bits) -> count
            for j in range(W):
                ndp = {}
                hpj = hp[j]; ipj = ip[j]
                sh_h = 2*j; sh_i = 2*j+1
                for (gm, zm, im, bn), cnt in dp.items():
                    for (a,b,g,d,e,z,h,ii) in CC:
                        if d==zm==im:  continue            # T6 NAE(d, z_{j-1}, iota_{j-1})
                        if a==gm==hpj: continue            # T4 NAE(a, g_{j-1}, eta_prev_j)
                        if b==g==ipj:  continue            # T5 NAE(b, g, iota_prev_j)
                        nbn = bn | (h<<sh_h) | (ii<<sh_i)
                        key = (g, z, ii, nbn)
                        ndp[key] = ndp.get(key, 0) + cnt
                dp = ndp
            for (gm, zm, im, bn), cnt in dp.items():
                if gm==gs and zm==zs and im==isd:          # close ring
                    T[bprev, bn] += cnt
    return T

# ---- precomputed local transition table: (carry_in 0..7, bprev_cell 0..3) -> [(carry_out, bnext_cell)] ----
# carry packed = g | z<<1 | iota<<2 ; bprev_cell = eta_prev | iota_prev<<1 ; bnext_cell = eta | iota<<1
def _build_PRE():
    PRE = [[[] for _ in range(4)] for _ in range(8)]
    for cin in range(8):
        gm=cin&1; zm=(cin>>1)&1; im=(cin>>2)&1
        for bpc in range(4):
            hpj=bpc&1; ipj=(bpc>>1)&1
            lst = PRE[cin][bpc]
            for (a,b,g,d,e,z,h,ii) in CC:
                if d==zm==im:  continue   # T6
                if a==gm==hpj: continue   # T4
                if b==g==ipj:  continue   # T5
                cout = g | (z<<1) | (ii<<2)
                bnc  = h | (ii<<1)
                lst.append((cout, bnc))
    return PRE
PRE = _build_PRE()

def build_T_fast(W):
    """Same matrix as build_T, via precomputed transitions. dtype=object exact ints."""
    nb = 2*W; dim = 1 << nb
    T = np.zeros((dim, dim), dtype=object)
    for bprev in range(dim):
        bpc = [((bprev>>(2*j))&1) | (((bprev>>(2*j+1))&1)<<1) for j in range(W)]  # bprev_cell per j
        for seed in range(8):
            dp = {(seed, 0): 1}                            # (carry_packed, bnext bits) -> count
            for j in range(W):
                ndp = {}
                trans_j = PRE  # local
                sh = 2*j
                bpcj = bpc[j]
                for (cin, bn), cnt in dp.items():
                    for (cout, bnc) in trans_j[cin][bpcj]:
                        key = (cout, bn | (bnc<<sh))
                        ndp[key] = ndp.get(key, 0) + cnt
                dp = ndp
            for (cout, bn), cnt in dp.items():
                if cout == seed:
                    T[bprev, bn] += cnt
    return T

def lambda_max(T):
    Tf = T.astype(np.float64)
    ev = np.linalg.eigvals(Tf)
    return np.max(ev.real)

def torus_count(T, L):
    """Tr[T^L] exact (object ints) = L x L torus ground-state count (W=L assumed)."""
    M = np.linalg.matrix_power(T, L)
    return int(np.trace(M))

if __name__ == "__main__":
    import sys, json, os
    print(f"|CC| = {len(CC)} cell configs pass intra-cell NAE")
    EXACT = 0.4818176528784996
    Wmax = int(sys.argv[1]) if len(sys.argv) > 1 else 3

    # cross-check fast build == reference build at W=2 (correctness guard)
    assert np.array_equal(build_T_fast(2), build_T(2)), "fast/ref build mismatch!"
    print("cross-check: build_T_fast == build_T at W=2  OK")

    cache = "sorrel_tm_lambdas.json"
    data = json.load(open(cache)) if os.path.exists(cache) else {}

    import math
    prev_ln = None
    print(f"\n{'W':>2} {'dim':>6} {'lambda_max':>20} {'f=lnL/(8W)':>16} {'f_diff=dlnL/8':>16} {'torus LxL S/N':>16}")
    for W in range(1, Wmax+1):
        T = build_T_fast(W)
        lam = float(lambda_max(T))
        ln = math.log(lam)
        f = ln/(8*W)
        fd = (ln-prev_ln)/8 if prev_ln is not None else float('nan')
        rec = {"lambda_max": lam, "ln": ln, "f_cyl": f}
        if W <= 4:                                  # exact torus only where object-matmul is cheap & ints sane
            tc = torus_count(T, W)
            snt = math.log(float(tc))/(8*W*W)
            rec["torus_count"] = str(tc); rec["torus_sn"] = snt
        else:
            snt = float('nan')
        data[str(W)] = rec
        json.dump(data, open(cache,"w"), indent=2)
        print(f"{W:>2} {T.shape[0]:>6} {lam:>20.10g} {f:>16.12f} {fd:>16.12f} {snt:>16.12f}", flush=True)
        if W==1: print(f"     check Tr[T(1)]   = {rec.get('torus_count')}  (want 40)", flush=True)
        if W==2: print(f"     check Tr[T(2)^2] = {rec.get('torus_count')}  (want 4,921,350)", flush=True)
        if W==3: print(f"     NEW   Tr[T(3)^3] = {rec.get('torus_count')}", flush=True)
        if W==4: print(f"     NEW   Tr[T(4)^4] = {rec.get('torus_count')}", flush=True)
        prev_ln = ln

    print(f"\nPro/Mahler exact S/N = {EXACT:.13f}")
    # simple Richardson-style extrapolation of f_diff if we have >=3 points
    Ws = sorted(int(k) for k in data)
    if len(Ws) >= 3:
        lns = [data[str(w)]["ln"] for w in Ws]
        fdiffs = [(Ws[i], (lns[i]-lns[i-1])/8) for i in range(1,len(Ws))]
        print("f_diff sequence:", [f"{w}:{v:.10f}" for w,v in fdiffs])
