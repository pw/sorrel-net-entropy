# GPT-5.5 Pro — full construction of the sorrel-net exact residual entropy (relayed by Patrick 2026-06-27)

Primary source for the result. Verified our side (see `notes/sorrel_state.md` + `sorrel_verify.py`): Mahler
integral reproduces the number to 12 digits; geometry reproduces exact GS counts L=1=40, L=2=4,921,350.
Remaining check: independent thermodynamic transfer matrix (not via Pfaffian) → 0.481817.

## Result
S/N = (1/16) m(P) = 0.4818176528784996…  (inside MC 0.48185±0.00008; above Pauling (1/4)ln(27/4)=0.477385626…;
just above the L=2 exact 0.481534). m(P) = 7.709082446055993…

## 1. Geometry and J₁ edge set (paper Table I, arXiv:1207.5836)
Primitive vectors A₁=(a,0), A₂=(a/2, √3a/2). Basis (8 sites):
- α=(0,0), β=(a/6, √3a/6), γ=(a/3, √3a/3), δ=(a/3, 0),
- ε=(a/2, √3a/6), ζ=(2a/3, √3a/3), η=(2a/3, 0), ι=(a, √3a/3).

J₂ bonds omitted (pure sorrel). 18 J₁ bonds/cell — notation u v_{mn} = bond u(R) → v(R+mA₁+nA₂):
E₁ = { αβ₀₀, αδ₀₀, αγ₀,₋₁, αη₋₁,₀,  βγ₀₀, βδ₀₀, βι₋₁,₀,  γε₀₀, γζ₀₀, γι₋₁,₀, γη₋₁,₁,
       δε₀₀, δη₀₀, δζ₀,₋₁, δι₀,₋₁,  εζ₀₀, εη₀₀, ζι₀₀ }.

Six J₁-triangles/cell:
(α,β,δ), (δ,ε,η), (γ,ε,ζ), (α,γ₀,₋₁,η₋₁,₀), (β,γ,ι₋₁,₀), (δ,ζ₀,₋₁,ι₀,₋₁).
T=0 rule = NAE on each triangle (2↑1↓ or 2↓1↑), energy −J₁ each → E₀/L² = −6J₁, N=8L².

## 2. Compact Pfaffian / Kac-Ward construction
Kac-Ward determinant (≡ Fisher-Kasteleyn Pfaffian for Ising; Cimasoni). For periodic planar graphs, free energy
per fundamental domain = torus integral of the Kac-Ward spectral determinant.

36 directed edges Ē₁ (2 per undirected edge). For e=(u→v;m,n): r_e = r_v + mA₁ + nA₂ − r_u, φ_e = arg(r_e).
ē=(v→u;−m,−n). The 36×36 Bloch turn matrix T(z,w):
  T_{e,f}(z,w) = exp( (i/2) Arg( e^{i(φ_f−φ_e)} ) ) · z^{m_e} w^{n_e}   if head(e)=tail(f), f≠ē; else 0.
z=e^{ik₁}, w=e^{ik₂}, Arg∈(−π,π]. (z^{m_f}w^{n_f} convention is gauge-equivalent, same spectral poly.)

AF Ising: x = tanh(−βJ₁) = −(1−q)/(1+q), q=e^{−2βJ₁}.
D(z,w;q) = det[I − x·T(z,w)].  Low-T: D = q¹² · 2²⁰ · P(z,w) + O(q¹³). The q¹² exactly extracts the frustrated
ground-state sector from the planar Ising determinant.

## 3. The polynomial
P(z,w) = 2251
  + 133(z+z⁻¹+w+w⁻¹+z⁻¹w+zw⁻¹)
  − 8(z⁻²w+z²w⁻¹+z⁻¹w⁻¹+zw+z⁻¹w²+zw⁻²)
  + 4(z⁻²+z²+w⁻²+w²+z⁻²w²+z²w⁻²).
Equivalently on the torus:
P(k₁,k₂) = 2251 + 266[cos k₁+cos k₂+cos(k₁−k₂)] − 16[cos(2k₁−k₂)+cos(k₁+k₂)+cos(k₁−2k₂)]
           + 8[cos 2k₁+cos 2k₂+cos 2(k₁−k₂)].
Positive on the torus: P ≥ 2251−(6·133+6·8+6·4) = 1381 > 0 (our numerics: min P = 1792). No log branch issue.

## 4. Exact entropy
Per cell: 8 ln2 + 18 ln cosh(βJ₁) = −10 ln2 − 9 ln q + o(1). Determinant contributes
½(12 ln q + 20 ln2 + ⟨ln P⟩), ⟨ln P⟩ = (1/(2π)²)∫₀^{2π}∫₀^{2π} ln P dk₁dk₂. Powers of 2 cancel exactly:
(1/L²) ln Z = −3 ln q + ½⟨ln P⟩ + o(1) = 6βJ₁ + ½⟨ln P⟩.  Since this is e^{6βJ₁L²}·Ω_L,
  **S/N = (1/16)·(1/(2π)²)∫∫ ln P dk₁dk₂ = (1/16) m(P)**,  m(P)=7.709082446055993…, S/N=0.4818176528784996…

## 5. Checks (Pro's, all reproduced our side)
L=1: Ω₁=40, ln40/8 = 0.461109931764242…   L=2: Ω₂=4,921,350, ln/32 = 0.481534170033571…
Limit 0.4818176528784996 ∈ MC 0.48185±0.00008, > Pauling 0.477385626…

## 6. Subtleties (Pro)
- 6-coordinated γ,δ need no special Kac-Ward/Fisher treatment (just more outgoing directed edges; larger Fisher
  cities, no obstruction).
- The kagome-style ground-state dimer map is messier: 4-coord sites act like ordinary dual edges, but the 6-coord
  sites touch 3 triangles → a 3-valent hyperedge constraint. So the direct vertex/dimer map is not the short route;
  the planar Ising Pfaffian goes straight through.
- Finite L×L tori: exact Z uses the four Kac-Ward/Pfaffian spin structures; in the thermodynamic entropy they
  collapse to the same BZ integral, but keep the four-sector combination before T→0 for exact finite counts.
  J₂≠0 siblings are separate ground-state reductions: J₂>0 → 2^{2L²+1}, J₂<0 → 2^{3L²}.
