"""
sorrel_verify.py -- VERIFY (our side) GPT-Pro's exact residual entropy of the AF Ising sorrel net.
Pro claims: S/N = (1/16) m(P) = 0.4818176528784996..., with P a 2-var trig polynomial; checks vs
MC 0.48185(8), L=1:40, L=2:4,921,350. We do NOT trust the boxed number -- we re-derive it independently.

A) Mahler measure of Pro's P (numerical 2D integral)  -> does it give 0.481817? (checks Pro's arithmetic from P)
B) Ground-state counts from Pro's GEOMETRY (the 6 triangle templates), NAE on every triangle, periodic LxL torus
   -> L=1 must be 40, L=2 must be 4,921,350 (checks Pro's LATTICE, independent of his P).
   This is the decorrelated check: B uses only the triangle combinatorics, A uses only the Pfaffian polynomial;
   if the geometry's entropy (from B's finite counts trend) heads to A's Mahler value, two independent routes agree.
"""
import numpy as np
import itertools

# ---------- A) Mahler measure of Pro's P ----------
def P_grid(N):
    k = np.linspace(0, 2*np.pi, N, endpoint=False)
    k1, k2 = np.meshgrid(k, k, indexing="ij")
    P = (2251.0
         + 266*(np.cos(k1) + np.cos(k2) + np.cos(k1-k2))
         - 16*(np.cos(2*k1-k2) + np.cos(k1+k2) + np.cos(k1-2*k2))
         + 8*(np.cos(2*k1) + np.cos(2*k2) + np.cos(2*(k1-k2))))
    return P

def mahler():
    for N in (1500, 3000, 6000):
        P = P_grid(N)
        print(f"  N={N}: min P = {P.min():.3f} (Pro: >=1381, >0)  m(P)={np.log(P).mean():.12f}  S/N=m/16={np.log(P).mean()/16:.13f}")
    return np.log(P_grid(6000)).mean()/16

# ---------- B) ground-state counts from Pro's triangle geometry ----------
# basis index: alpha0 beta1 gamma2 delta3 epsilon4 zeta5 eta6 iota7
# 6 triangles per cell (i,j); each entry (di,dj,basis) is the cell-offset + basis of that vertex.
TRIS = [
    [(0,0,0),(0,0,1),(0,0,3)],     # (alpha, beta, delta)
    [(0,0,3),(0,0,4),(0,0,6)],     # (delta, epsilon, eta)
    [(0,0,2),(0,0,4),(0,0,5)],     # (gamma, epsilon, zeta)
    [(0,0,0),(0,-1,2),(-1,0,6)],   # (alpha, gamma_{0,-1}, eta_{-1,0})
    [(0,0,1),(0,0,2),(-1,0,7)],    # (beta, gamma, iota_{-1,0})
    [(0,0,3),(0,-1,5),(0,-1,7)],   # (delta, zeta_{0,-1}, iota_{0,-1})
]

def triangles(L):
    """All 6*L^2 triangles as triples of flat spin indices on an LxL periodic torus."""
    idx = lambda i,j,b: ((i % L)*L + (j % L))*8 + b
    out = []
    for i in range(L):
        for j in range(L):
            for tri in TRIS:
                out.append(tuple(idx(i+di, j+dj, b) for (di,dj,b) in tri))
    return out

def count_bruteforce(L):
    """Exact ground-state count: configs (2^(8L^2)) with NAE on every triangle. Feasible L=1 (256)."""
    tris = triangles(L); n = 8*L*L; cnt = 0
    for c in range(1 << n):
        ok = True
        for (a,b,d) in tris:
            sa,sb,sd = (c>>a)&1, (c>>b)&1, (c>>d)&1
            if sa==sb==sd:        # all equal -> violates NAE
                ok = False; break
        if ok: cnt += 1
    return cnt

def count_numpy(L, chunk_bits=24):
    """Vectorized chunked brute for larger L (L=2 -> 2^32). Returns exact ground-state count."""
    tris = triangles(L); n = 8*L*L
    total = 0
    hi_bits = n - chunk_bits
    for hi in range(1 << hi_bits):
        base = hi << chunk_bits
        lo = np.arange(1 << chunk_bits, dtype=np.uint64)
        c = (np.uint64(base) | lo)
        ok = np.ones(c.shape, dtype=bool)
        for (a,b,d) in tris:
            sa = (c >> np.uint64(a)) & np.uint64(1)
            sb = (c >> np.uint64(b)) & np.uint64(1)
            sd = (c >> np.uint64(d)) & np.uint64(1)
            ok &= ~((sa == sb) & (sb == sd))    # keep NOT-all-equal
        total += int(ok.sum())
    return total

if __name__ == "__main__":
    print("=== A) Mahler measure of Pro's P ===")
    sn = mahler()
    print(f"  -> S/N (Mahler) = {sn:.13f}   (Pro: 0.4818176528784996)")
    print("\n=== B) ground-state counts from Pro's geometry (NAE on triangles) ===")
    o1 = count_bruteforce(1)
    print(f"  L=1: Omega_1 = {o1}  (Pro/paper: 40)   S/N=ln/8={np.log(o1)/8:.12f}" if o1 else f"  L=1: {o1}")
    print("VERIFY_AB_DONE", flush=True)
