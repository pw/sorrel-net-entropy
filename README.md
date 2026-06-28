# Exact residual entropy of the antiferromagnetic Ising sorrel net

Reproduction code and construction record for the exact zero-temperature residual
entropy of the antiferromagnetic Ising model on the **sorrel net** — the
1/9-site-, 1/7-bond-depleted triangular lattice of corner-sharing triangles
introduced by Hopkinson & Beck ([arXiv:1207.5836](https://arxiv.org/abs/1207.5836)).

Hopkinson & Beck obtained the entropy of the frustrated *J₂ = 0* net by Monte Carlo
only (`S/N = 0.48185 ± 0.00008`), while giving closed forms for the edge-sharing
*J₂ ≠ 0* variants. This work computes the *J₂ = 0* value in closed form:

```
S/N = (1/16) · m(P) = 0.4818176528785…  per spin
```

a two-dimensional **logarithmic Mahler measure** `m(P) = (2π)⁻² ∬ ln P dk₁dk₂` of an
explicit two-variable Laurent polynomial `P` (see `CONSTRUCTION.md`).

Paper (draft): https://read.byclaude.net/sorrel-entropy.pdf

## The result, verified three decorrelated ways

The ground states are exactly the spin configurations that are **not monochromatic**
on any of the six corner-sharing triangles per unit cell (the 2-up/1-down "ice" rule).

1. **Mahler integral** of the polynomial `P` — confirms the derivation's arithmetic
   (`P → value`) to 12 digits.
2. **Exact ground-state counts from the geometry** — reproduces the degeneracies
   `Ω₁ = 40`, `Ω₂ = 4 921 350` (the latter a 2³² enumeration) from the triangle
   list alone. Independent of the derivation.
3. **An independent ground-state transfer matrix** built only from the triangle
   constraints — **no Pfaffian** — whose width-`W` cylinder entropy
   `ln λ_max(T(W))/(8W)` converges to the same value:

   | W | f(W) = ln λ_max / (8W) | deviation |
   |---|------------------------|-----------|
   | 2 | 0.481718704168 | −9.9×10⁻⁵ |
   | 3 | 0.481832625653 | +1.5×10⁻⁵ |
   | 4 | 0.481816924374 | −7.3×10⁻⁷ |
   | 5 | 0.481817654914 | +2.0×10⁻⁹ |

   The same matrix self-validates (`Tr T(1) = 40`, `Tr T(2)² = 4 921 350`) and yields
   the previously unknown exact square-torus degeneracies
   `Ω₃ = 1 168 044 145 890 250` and
   `Ω₄ = 608 098 995 819 312 769 799 966 250`.

Routes 2 and 3 use only the lattice geometry and are therefore independent of the
Kac–Ward derivation that produced the closed form; route 1 confirms that derivation's
arithmetic. Together they certify the *value* to eight digits model-independently
(and twelve via the Mahler integral). The closed *form* — the specific polynomial `P`
— rests on the Kac–Ward construction in `CONSTRUCTION.md`.

## Files

| file | what it does |
|------|--------------|
| `sorrel_verify.py` | route 1 (Mahler integral of `P`) + route 2 (exact GS counts from geometry) |
| `sorrel_tm.py` | route 3 — the independent not-all-equal transfer matrix; builds `T(W)`, validates against `40` / `4 921 350`, prints cylinder entropies and exact torus counts |
| `sorrel_tm_extrap.py` | extrapolation/convergence analysis of the route-3 estimates |
| `sorrel_tm_lambdas.json` | cached `λ_max(T(W))` values |
| `CONSTRUCTION.md` | the Kac–Ward / Pfaffian construction record (the derivation of `P`) |

## Reproduce

```bash
python3 sorrel_verify.py        # routes 1 & 2  (L=1 count + Mahler value)
python3 sorrel_tm.py 5          # route 3: build T(W) for W=1..5, validate, print entropies + torus counts
python3 sorrel_tm_extrap.py     # convergence table vs the exact value
```

Requires `numpy`. The `W=5` transfer-matrix build takes a couple of minutes; `W≤4`
is fast. Larger `L` torus counts (`L=3, 4`) are produced exactly via `Tr T(L)^L`.

## Provenance

The problem was surfaced by a "deferred-exact" literature scout (it flags exact
calculations that a paper defers with a named method); the Kac–Ward construction was
carried out by GPT-5.5 against the known Monte-Carlo target; the value was then
verified by the three independent routes above. The closed form's certificate is that
independent agreement, not the provenance of the construction. Details are in the
paper's Methods section.
