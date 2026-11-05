# The order-q² pair-resolved integrand in named invariants: canonical form (Phase 4b, Task C)

Source: `translate.py` 3D n = 6 (`results/translate_3D_n6.json`); valid on 3D n = 4-7 and 2D n = 4-6 (c_universal.py; accepted: True). Each block contributes (1/|S|) Σ_g sign(g) g·[ M × (Σ terms) ] / (ε^γ − ε^ν)², g ∈ {e, (ij), (hk), (ij)(hk)}, sign −1 for each ij exchange; S is the stabilizer of M (the images listed). Every column is projected on S (and on μ ↔ λ for the four-state block): the column named is the first of its images. Band sums: μ (and λ ≠ μ) of the monomial run over the bands other than ν, γ; σ, τ over the bands outside the block's fixed bands. Dummy letters h, k are contracted with q^h q^k (multiset coefficient, as the stored label).

Total: 76 terms in 25 blocks; by state content {'2-state': 26, '3-state': 39, '4-state': 11}; by item {'g, Ω of pairs, derivatives, products': 32, 'internal band sums': 20, 'triple': 13, 'loop traces': 6, 'parts of C (T^{xy}, 𝒯)': 5}.

## M = (ε^γ − ε^ν) (ε^γ − ε^ν)   (fixed bands ν, γ; letters ijhk; S = {e, (ij), (hk), (ij)(hk)}; 14 terms)

-    -1/8  ∂_h∂_kΩ^{νγ}_{ij}   [item 2, 2-state]
-    -1/4  g^ν_{hi} Ω^{νγ}_{jk}   [item 2, 2-state]
-    -1/4  Ω^ν_{hi} g^{νγ}_{jk}   [item 2, 2-state]
-     1/4  g^γ_{hi} Ω^{νγ}_{jk}   [item 2, 2-state]
-     1/4  g^γ_{hk} Ω^{νγ}_{ij}   [item 2, 2-state]
-    -3/4  Ω^γ_{hi} g^{νγ}_{jk}   [item 2, 2-state]
-     1/2  Σ_{σ∉{ν,γ}} Re[∂_hTr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]   [item 6, 3-state]
-    -1/2  Σ_{σ∉{ν,γ}} Re[∂_iTr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]   [item 6, 3-state]
-    -1/2  Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_h ∂_j e^{σν}_k]]   [item 6, 3-state]
-    -1/2  Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_i ∂_k e^{γν}_j]]   [item 6, 3-state]
-     1/2  Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_k ∂_i e^{γν}_j]]   [item 6, 3-state]
-    -1/4  Σ_{σ∉{ν,γ}} g^{νσ}_{hk} Ω^{γσ}_{ij}   [item 6, 3-state]
-    -1/2  Σ_{σ,τ∉{ν,γ}} Im[Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k]]   [item 6, 4-state]
-     1/2  Σ_{σ,τ∉{ν,γ}} Im[Tr[e^{νσ}_h e^{σγ}_i e^{γτ}_j e^{τν}_k]]   [item 6, 4-state]

## M = (ε^γ − ε^ν) (ε^μ − ε^ν)   (fixed bands ν, γ, μ; letters ijhk; S = {e, (ij), (hk), (ij)(hk)}; 18 terms)

-     3/4  g^{νγ}_{hi} Ω^{νμ}_{jk}   [item 2, 3-state]
-     3/4  g^{νγ}_{hi} Ω^{γμ}_{jk}   [item 2, 3-state]
-    -1/4  Ω^{νγ}_{hi} g^{νμ}_{jk}   [item 2, 3-state]
-     1/4  Ω^{νγ}_{hi} g^{γμ}_{jk}   [item 2, 3-state]
-     1/2  g^{νμ}_{hi} Ω^{γμ}_{jk}   [item 2, 3-state]
-     1/2  g^{νμ}_{hk} Ω^{γμ}_{ij}   [item 2, 3-state]
-    -1/2  Ω^{νμ}_{hi} g^{γμ}_{jk}   [item 2, 3-state]
-      -1  Re[∂_hTr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]   [item 4, 3-state]
-     3/2  Re[∂_hTr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]   [item 4, 3-state]
-    -1/2  Re[Tr[e^{νγ}_i e^{γμ}_h ∂_k e^{μν}_j]]   [item 5, 3-state]
-     1/2  Re[Tr[e^{νγ}_i e^{γμ}_j ∂_h e^{μν}_k]]   [item 5, 3-state]
-     1/2  Re[Tr[e^{νμ}_i e^{μγ}_h ∂_k e^{γν}_j]]   [item 5, 3-state]
-      -1  Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γμ}_h e^{μσ}_j e^{σν}_k]]   [item 6, 4-state]
-     1/2  Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γμ}_j e^{μσ}_h e^{σν}_k]]   [item 6, 4-state]
-       1  Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_j e^{μν}_k]]   [item 6, 4-state]
-    -1/2  Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_k e^{μν}_j]]   [item 6, 4-state]
-      -1  Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νμ}_h e^{μγ}_i e^{γσ}_j e^{σν}_k]]   [item 6, 4-state]
-       1  Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νμ}_i e^{μγ}_h e^{γσ}_j e^{σν}_k]]   [item 6, 4-state]

## M = (ε^λ − ε^ν) (ε^μ − ε^ν)   (fixed bands ν, γ, μ, λ; letters ijhk; S = {e, (ij), (hk), (ij)(hk)}; μ ↔ λ symmetrized; 3 terms)

-     1/2  Im[Tr[e^{νμ}_h e^{μγ}_i e^{γλ}_j e^{λν}_k]]   [item 5, 4-state]
-      -1  Im[Tr[e^{νμ}_h e^{μγ}_i e^{γλ}_k e^{λν}_j]]   [item 5, 4-state]
-     1/2  Im[Tr[e^{νμ}_i e^{μγ}_h e^{γλ}_k e^{λν}_j]]   [item 5, 4-state]

## M = (ε^μ − ε^ν) (ε^μ − ε^ν)   (fixed bands ν, γ, μ; letters ijhk; S = {e, (ij), (hk), (ij)(hk)}; 4 terms)

-    -1/2  g^{νμ}_{hi} Ω^{γμ}_{jk}   [item 2, 3-state]
-    -1/4  g^{νμ}_{hk} Ω^{γμ}_{ij}   [item 2, 3-state]
-     1/2  Ω^{νμ}_{hi} g^{γμ}_{jk}   [item 2, 3-state]
-     1/4  Ω^{νμ}_{ij} g^{γμ}_{hk}   [item 2, 3-state]

## M = v^γ_h (ε^γ − ε^ν)   (fixed bands ν, γ; letters ijk; S = {e, (ij)}; 2 terms)

-     1/4  ∂_kΩ^{νγ}_{ij}   [item 2, 2-state]
-      -1  Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]   [item 6, 3-state]

## M = v^γ_h (ε^μ − ε^ν)   (fixed bands ν, γ, μ; letters ijk; S = {e, (ij)}; 2 terms)

-     3/2  Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]   [item 4, 3-state]
-    -3/2  Re[Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]   [item 4, 3-state]

## M = v^γ_i (ε^γ − ε^ν)   (fixed bands ν, γ; letters jhk; S = {e, (hk)}; 5 terms)

-     1/6  ∂_hΩ^{νγ}_{jk}   [item 2, 2-state]
-     1/4  T^{νγ}_{hjk}   [item 3, 2-state]
-   -1/12  Im[𝒯^{νγ}_{h,jk}]   [item 3, 2-state]
-     1/2  Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_h e^{γσ}_j e^{σν}_k]]   [item 6, 3-state]
-    -1/4  Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]   [item 6, 3-state]

## M = v^γ_i (ε^μ − ε^ν)   (fixed bands ν, γ, μ; letters jhk; S = {e, (hk)}; 2 terms)

-    -1/2  Re[Tr[e^{νγ}_h e^{γμ}_j e^{μν}_k]]   [item 4, 3-state]
-     1/2  Re[Tr[e^{νγ}_h e^{γμ}_k e^{μν}_j]]   [item 4, 3-state]

## M = v^μ_h (ε^γ − ε^ν)   (fixed bands ν, γ, μ; letters ijk; S = {e, (ij)}; 2 terms)

-    -1/2  Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]   [item 4, 3-state]
-     1/2  Re[Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]   [item 4, 3-state]

## M = v^μ_i (ε^γ − ε^ν)   (fixed bands ν, γ, μ; letters jhk; S = {e, (hk)}; 1 terms)

-    -1/2  Re[Tr[e^{νγ}_j e^{γμ}_h e^{μν}_k]]   [item 4, 3-state]

## M = v^ν_h (ε^γ − ε^ν)   (fixed bands ν, γ; letters ijk; S = {e, (ij)}; 3 terms)

-     1/4  ∂_kΩ^{νγ}_{ij}   [item 2, 2-state]
-     1/2  Im[𝒯^{νγ}_{i,jk}]   [item 3, 2-state]
-      -1  Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]   [item 6, 3-state]

## M = v^ν_h (ε^μ − ε^ν)   (fixed bands ν, γ, μ; letters ijk; S = {e, (ij)}; 2 terms)

-     1/2  Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]   [item 4, 3-state]
-    -1/2  Re[Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]   [item 4, 3-state]

## M = v^ν_i (ε^γ − ε^ν)   (fixed bands ν, γ; letters jhk; S = {e, (hk)}; 5 terms)

-     1/3  ∂_hΩ^{νγ}_{jk}   [item 2, 2-state]
-    -1/4  T^{νγ}_{hjk}   [item 3, 2-state]
-    1/12  Im[𝒯^{νγ}_{h,jk}]   [item 3, 2-state]
-     1/2  Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_h e^{γσ}_j e^{σν}_k]]   [item 6, 3-state]
-    -1/4  Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]   [item 6, 3-state]

## M = v^ν_i (ε^μ − ε^ν)   (fixed bands ν, γ, μ; letters jhk; S = {e, (hk)}; 2 terms)

-    -1/2  Re[Tr[e^{νγ}_h e^{γμ}_j e^{μν}_k]]   [item 4, 3-state]
-     1/2  Re[Tr[e^{νγ}_h e^{γμ}_k e^{μν}_j]]   [item 4, 3-state]

## M = ∂_h∂_iε^γ (ε^γ − ε^ν)   (fixed bands ν, γ; letters jk; S = {e}; 1 terms)

-     1/8  Ω^{νγ}_{jk}   [item 2, 2-state]

## M = ∂_h∂_kε^γ (ε^γ − ε^ν)   (fixed bands ν, γ; letters ij; S = {e, (ij), (hk), (ij)(hk)}; 1 terms)

-     3/4  Ω^{νγ}_{ij}   [item 2, 2-state]

## M = v^γ_h v^γ_i   (fixed bands ν, γ; letters jk; S = {e}; 1 terms)

-    -3/8  Ω^{νγ}_{jk}   [item 2, 2-state]

## M = v^γ_h v^γ_k   (fixed bands ν, γ; letters ij; S = {e, (ij), (hk), (ij)(hk)}; 1 terms)

-    -5/4  Ω^{νγ}_{ij}   [item 2, 2-state]

## M = v^γ_h v^ν_i   (fixed bands ν, γ; letters jk; S = {e}; 1 terms)

-    -3/8  Ω^{νγ}_{jk}   [item 2, 2-state]

## M = v^γ_h v^ν_k   (fixed bands ν, γ; letters ij; S = {e, (ij)}; 1 terms)

-    -3/4  Ω^{νγ}_{ij}   [item 2, 2-state]

## M = v^γ_i v^ν_h   (fixed bands ν, γ; letters jk; S = {e}; 1 terms)

-    -1/8  Ω^{νγ}_{jk}   [item 2, 2-state]

## M = ∂_h∂_iε^ν (ε^γ − ε^ν)   (fixed bands ν, γ; letters jk; S = {e}; 1 terms)

-     1/8  Ω^{νγ}_{jk}   [item 2, 2-state]

## M = ∂_h∂_kε^ν (ε^γ − ε^ν)   (fixed bands ν, γ; letters ij; S = {e, (ij), (hk), (ij)(hk)}; 1 terms)

-     1/4  Ω^{νγ}_{ij}   [item 2, 2-state]

## M = v^ν_h v^ν_i   (fixed bands ν, γ; letters jk; S = {e}; 1 terms)

-    -1/8  Ω^{νγ}_{jk}   [item 2, 2-state]

## M = v^ν_h v^ν_k   (fixed bands ν, γ; letters ij; S = {e, (ij), (hk), (ij)(hk)}; 1 terms)

-    -1/4  Ω^{νγ}_{ij}   [item 2, 2-state]

