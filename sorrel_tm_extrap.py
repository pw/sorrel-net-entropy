"""
Extrapolate the independent transfer-matrix entropy estimates to W->inf and compare to
Pro's exact Mahler value 0.4818176528785. Uses the cached lambda_max(W) from sorrel_tm.py.

Two estimators, both purely from the NAE transfer matrix (no Pfaffian):
  f_cyl(W)  = ln lambda_max(W) / (8 W)             # width-W cylinder, infinite length
  f_diff(W) = [ln lambda_max(W) - ln lambda_max(W-1)] / 8   # marginal row entropy (kills O(1) edge term)
Both oscillate and converge; we report the last values + a couple of simple accelerations.
"""
import json, math, os

EXACT = 0.4818176528784996
cache = os.path.join(os.path.dirname(__file__), "sorrel_tm_lambdas.json")
data = json.load(open(cache))
Ws = sorted(int(k) for k in data)
ln = {w: data[str(w)]["ln"] for w in Ws}

print(f"exact (Pro/Mahler)  S/N = {EXACT:.13f}\n")
print(f"{'W':>2} {'f_cyl':>15} {'dev_cyl':>12} {'f_diff':>15} {'dev_diff':>12}")
fcyl, fdiff = {}, {}
for w in Ws:
    fc = ln[w]/(8*w); fcyl[w] = fc
    dc = fc - EXACT
    if w-1 in ln:
        fd = (ln[w]-ln[w-1])/8; fdiff[w] = fd
        dd = fd - EXACT
        print(f"{w:>2} {fc:>15.12f} {dc:>+12.2e} {fd:>15.12f} {dd:>+12.2e}")
    else:
        print(f"{w:>2} {fc:>15.12f} {dc:>+12.2e} {'--':>15} {'--':>12}")

# --- simple accelerations on f_cyl (oscillating) : consecutive averaging ---
print("\nconsecutive-average of f_cyl (damps the even/odd oscillation):")
ks = sorted(fcyl)
for i in range(1, len(ks)):
    a = (fcyl[ks[i]] + fcyl[ks[i-1]]) / 2
    print(f"  avg(W={ks[i-1]},{ks[i]}) = {a:.12f}   dev {a-EXACT:+.2e}")

# --- 1/W^2 Richardson on f_diff using the two largest W (if >=2 diffs) ---
ds = sorted(fdiff)
if len(ds) >= 2:
    w2, w1 = ds[-1], ds[-2]
    # assume f_diff(W) = f_inf + a/W^2
    f2, f1 = fdiff[w2], fdiff[w1]
    a = (f1 - f2) / (1.0/w1**2 - 1.0/w2**2)
    finf = f2 - a/w2**2
    print(f"\n1/W^2 Richardson on f_diff(W={w1},{w2}): f_inf = {finf:.12f}   dev {finf-EXACT:+.2e}")

# --- best single independent estimate + verdict ---
best_w = max(Ws)
print(f"\nbest direct cylinder estimate f_cyl(W={best_w}) = {fcyl[best_w]:.12f}")
print(f"deviation from Pro's exact value             = {fcyl[best_w]-EXACT:+.2e}")
