# Persistent Homology SP Lift (PH-SP)

**Extension to KQOM — Kruskal Quasi-Order Mechanics**

---

## Prerequisites

The following definitions and theorems from the base KQOM framework are used without reproof.

| Reference | Statement |
|-----------|-----------|
| §1.3, Def | Permeability Alphabet `𝒜 := { (p,q) ∈ ℕ² : gcd(p,q) = 1, 0 < p < q }` with dominance order `(p₁,q₁) ≼_𝒜 (p₂,q₂) iff q₁ ≤ q₂` |
| Thm 1.3 | `(𝒜_Q, ≼_𝒜)` is Structurally Permeable (SP / WQO) for every finite `Q`, via the surjective order-homomorphism `(p,q) ↦ q` onto `({1,…,Q}, ≤)`. The downward-closure condition `\|{a ∈ 𝒜_Q : a ≼_𝒜 c}\| = Σ_{j ≤ q_c} φ(j) < ∞` holds for every `c ∈ 𝒜_Q`. |
| Thm 1.6 | Sequence Anchor (Higman–Nash-Williams): if `(A, ≼_A)` is SP and each `≼_A`-downward set is finite, then `(A*, ≼*)` under subsequence dominance is SP at ordinal `ω^ω`. |
| Thm 1.7 | Recursive Tree Anchor (Kruskal): if `(A, ≼_A)` is SP, then the set `𝒯(A)` of finite rooted `A`-labelled trees under homeomorphic permeation is SP at ordinal `ε₀`. |
| Thm 1.4 | Dimensional Permeability Product (Dickson): finite products of SP sets are SP; `o*(S₁ × S₂) ≤ o*(S₁) · o*(S₂)` as ordinals. |
| §2.1 | Embedding map `Φ` with resolution `Q_max(t) := ⌊1/ε_t⌋`, where `ε_t := ‖g_{t+1} − g_t‖ / (‖g_t‖ + ‖g_{t+1}‖)`. |

---

## §1  The Farey–Persistence Structural Correspondence

**Observation 1.1 (Resolution at Persistence Events).**
In the KQOM embedding `Φ` of §2.1, the resolution bound `Q_max(t) = ⌊1/ε_t⌋` is *small* exactly when `ε_t` is large — i.e., when consecutive gradients `g_t, g_{t+1}` differ substantially in direction or magnitude. Geometrically, large `ε_t` occurs near saddle points of the loss landscape, where the gradient changes sign as the trajectory crosses between basins. These are precisely the *persistence events* of the sublevel-set filtration: the steps at which two connected components merge or a new one is born.

Consequence: the KQOM resolution `Q_max(t)` operates at **fine resolution** (large `Q_max`) inside a basin, where gradient ratios are stable and the Farey fraction is precise, and at **coarse resolution** (small `Q_max`) at topological transitions. This multi-scale behavior is structurally consistent with persistent homology, which also describes landscape features at multiple resolution levels through a filtration.

This is an observation about the shared multi-scale structure of the two frameworks. It motivates the definitions below and the open problem in §6.

---

## §2  Definitions

Throughout, fix a loss function `L_t : Θ → ℝ` at training step `t`, where `Θ ⊆ ℝ^N`. Let `L_min(t)` and `L_max(t)` denote the minimum and maximum values of `L_t` observed over the current trajectory window.

**Definition 2.1 (Sublevel-Set Filtration).**
The sublevel-set filtration of `L_t` is the nested family `{K_c}_{c ∈ ℝ}` with `K_c := {θ ∈ Θ : L_t(θ) ≤ c}`. The 0-dimensional persistent homology `H_0({K_c})` tracks connected components: component `i` is *born* at the value `b_i = min_{θ ∈ Cᵢ} L_t(θ)` of the local minimum it contains, and *dies* at the value `d_i` at which it merges with a lower component under the elder rule. The persistence length of component `i` is `ℓ_i := d_i − b_i > 0`; the global minimum has `d = +∞` and is excluded from the finite diagram by convention.

**Definition 2.2 (Farey-Discretised Persistence Diagram).**
Given `Q_max = Q_max(t) = ⌊1/ε_t⌋` from §2.1, define the normalised persistence length:

```
ℓ̃_i  :=  (d_i − b_i) / (L_max(t) − L_min(t))   ∈  (0, 1)
```

and its Farey discretisation:

```
ρ_i  :=  round_Q(ℓ̃_i)  ∈  𝒜_Q
```

where `round_Q(x)` returns the unique element `(p,q) ∈ 𝒜_Q` minimising `|p/q − x|`, breaking ties by smallest `q`. The *Farey-discretised persistence diagram* at step `t` is the finite word:

```
PD_t  :=  (ρ_1, ρ_2, …, ρ_{n_t})  ∈  (𝒜_Q)*
```

with entries sorted in non-increasing order under `≼_𝒜` (i.e., non-decreasing in denominator: longest-lived features listed first).

**Definition 2.3 (Persistence Dominance Order `≼_PH`).**
For `PD = (ρ_1, …, ρ_k)` and `PD' = (ρ'_1, …, ρ'_m)` in `(𝒜_Q)*`, define:

```
PD ≼_PH PD'   iff   ∃ i_1 < i_2 < … < i_k ≤ m  such that  ρ_j ≼_𝒜 ρ'_{i_j}  for all j
```

i.e., `PD` embeds into `PD'` as a dominated subsequence under `≼_𝒜`. This is exactly the subsequence-dominance order `≼*` of Theorem 1.6 instantiated on the alphabet `(𝒜_Q, ≼_𝒜)`.

**Definition 2.4 (Topological Permeation Event, TPE).**
A *Topological Permeation Event* at step pair `(i, j)` with `i < j` is the condition `PD_i ≼_PH PD_j`. A *Topological Resistance Chain* is a sequence `t_0 < t_1 < … < t_k` such that `PD_{t_a} ⋠_PH PD_{t_b}` for all `a < b`.

---

## §3  Theorem 1: Zero-Dimensional PH-SP Lift

**Theorem 3.1 (PH-SP — 0-Dimensional).**
*Let `{PD_t}_{t ≥ 0}` be the sequence of Farey-discretised 0-dimensional persistence diagrams along a training trajectory with `Q_max < ∞`. Then `((𝒜_Q)*, ≼_PH)` is Structurally Permeable at ordinal `ω^ω`. Consequently:*

1. *Every infinite training trajectory contains infinitely many Topological Permeation Events.*
2. *Every Topological Resistance Chain has finite length bounded by `o*(𝒜_Q*)  < ω^ω`.*

**Proof.**

**Step 1.** `(𝒜_Q, ≼_𝒜)` is SP by Theorem 1.3. The surjective order-homomorphism `(p,q) ↦ q` onto `({1,…,Q}, ≤)` and the downward-closure condition `|{a ∈ 𝒜_Q : a ≼_𝒜 c}| = Σ_{j ≤ q_c} φ(j) < ∞` jointly satisfy the hypotheses of Theorem 1.6.

**Step 2.** The order `≼_PH` on `(𝒜_Q)*` is identical to the subsequence-dominance order `≼*` in Theorem 1.6 applied to the alphabet `(𝒜_Q, ≼_𝒜)`.

**Step 3.** By Theorem 1.6 (Higman, proved via Nash-Williams' minimal bad sequence method), `((𝒜_Q)*, ≼*)` is SP. By the ordinal analysis of Nash-Williams (1963), `o*((𝒜_Q)*) = ω^ω`.

**Step 4.** The consequences follow: (1) if only finitely many TPEs occurred after step `T_0`, the tail `(PD_t)_{t > T_0}` would be an infinite Topological Resistance Chain, contradicting SP. (2) Every Topological Resistance Chain is a bad sequence in `((𝒜_Q)*, ≼_PH)` and has ordinal length `< ω^ω`.  ∎

**Interpretation.** `PD_i ≼_PH PD_j` means: every persistent feature of the loss landscape at step `i` has a corresponding feature at step `j` whose Farey denominator is at least as large — i.e., whose prominence (persistence length) is at most as large. The longest-lived basins at step `i` are matched by features of no greater prominence at step `j`. A TPE at `(i, j)` is therefore a *topological non-amplification* event: the landscape at step `j` does not contain more prominent basin structure than was present at step `i`, for any matched feature.

A Topological Resistance Chain is a sequence of steps during which the landscape's basin-prominence structure is pairwise topologically incomparable — neither matching nor refining any earlier step. Theorem 3.1 guarantees these phases are finite.

---

## §4  Theorem 2: Full Multi-Barcode SP

For `k ≥ 0`, let `PD^k_t` denote the Farey-discretised `k`-dimensional persistence diagram at step `t`, defined analogously to Definition 2.2 with persistence lengths `ℓ_i^k = d_i^k − b_i^k` for `k`-cycles born and killed in the sublevel-set filtration.

**Definition 4.1 (Full Barcode and Barcode Dominance).**
For `K ≥ 0` (the maximum homological dimension considered), define:

```
BC_t  :=  (PD^0_t, PD^1_t, …, PD^K_t)  ∈  (𝒜_Q)* × … × (𝒜_Q)*   (K+1 factors)
```

Define the componentwise barcode dominance order:

```
BC ≼_BC BC'   iff   PD^k ≼_PH PD'^k  for all k = 0, 1, …, K
```

**Theorem 4.2 (Multi-Barcode SP).**
*`((𝒜_Q)^{K+1}, ≼_BC)` under barcode dominance is Structurally Permeable at ordinal `(ω^ω)^{K+1} = ω^{ω(K+1)}`.*

**Proof.** By Theorem 3.1, each factor `((𝒜_Q)*, ≼_PH)` is SP. Apply Theorem 1.4 (Dimensional Permeability Product) inductively `K` times to the product of `K+1` SP sets. The ordinal bound follows from `o*(S₁ × S₂) ≤ o*(S₁) · o*(S₂)` applied `K` times: `(ω^ω)^{K+1}` in ordinal exponentiation.  ∎

**Remark.** For `K = 0`, this recovers Theorem 3.1. For `K = 1`, the joint `(β_0, β_1)` barcode (connected components and loops) is SP at `(ω^ω)^2 = ω^{ω·2}`. The full barcode up to dimension `K` provides `K+1` independent topological diagnostics, each separately SP, with joint incomparability phases bounded at ordinal `ω^{ω(K+1)}`.

---

## §5  Theorem 3: Merge-Tree SP

The persistence diagram `PD^0_t` discards the hierarchical merging structure of the sublevel-set filtration, retaining only persistence lengths. The *merge tree* retains this structure.

**Definition 5.1 (Farey-Labelled Merge Tree).**
The *merge tree* `M_t` of `L_t` is the rooted tree defined as follows:
- **Nodes:** one node per connected component of `{K_c}` that is born and eventually dies; the global minimum component (which never dies) is the root.
- **Edges:** component `c` is a child of component `c'` if `c'` is the elder component that absorbs `c` at the saddle point where `c` dies.
- **Labels:** each non-root node `v` is labelled by `ρ(v) := round_Q(ℓ̃_v) ∈ 𝒜_Q`, the Farey-discretised normalised persistence length of the component at `v`.
- **Root label:** the root is labelled `(1,2) ∈ 𝒜_Q` (the `q=2` minimal-denominator element), consistent with the KQOM initial state convention of §1.6.

The merge tree `M_t` is a finite rooted `𝒜_Q`-labelled tree.

**Definition 5.2 (Merge-Tree Permeation Order `≼_M`).**
`M ≼_M M'` if `M` permeates into `M'` under the Homeomorphic Permeation Order of §1.6 (Definition, Homeomorphic Permeation Order): there exists an injective node-map `φ: nodes(M) → nodes(M')` with label dominance `label(φ(v)) ≽_𝒜 label(v)`, ancestor preservation, and sibling-order preservation.

**Theorem 5.3 (Merge-Tree SP).**
*The set `𝒯(𝒜_Q)` of Farey-labelled merge trees under `≼_M` is Structurally Permeable at ordinal `ε₀`. Every sequence of merge trees `{M_t}_{t ≥ 0}` along a training trajectory contains infinitely many tree permeation events — steps `j > i` with `M_i ≼_M M_j`.*

**Proof.** `M_t ∈ 𝒯(𝒜_Q)` for each `t`. By Theorem 1.7 (Kruskal's Tree Theorem), `(𝒯(𝒜_Q), ≼_M)` is SP at ordinal `ε₀`. The consequence follows by the same argument as Theorem 3.1(1).  ∎

**Remark: Hierarchy of PH-SP Results.**
The three theorems form a strict chain:
- Theorem 3.1 uses only the persistence lengths (words over `𝒜_Q`); ordinal `ω^ω`.
- Theorem 4.2 extends to all dimensions jointly; ordinal `ω^{ω(K+1)}`.
- Theorem 5.3 retains the full hierarchical merging structure (tree, not just word); ordinal `ε₀`.

Each is strictly stronger than the previous: the merge tree determines the persistence diagram but not vice versa.

---

## §6  Updated SP Hierarchy

The following table replaces §4.4 of the base KQOM document. New rows are marked **[NEW]**.

| Layer | Ordinal Ceiling | Domain | Resistance Bound | Status |
|-------|----------------|--------|------------------|--------|
| Scalar SP (Dickson) | `ω` | Gradient norm sequence | Finite; `< ω` steps | ✓ Proven (§1.2) |
| DPP-2 | `ω²` | `(q*, h)` learning state | `≤ min(Q_max, H_max)` (sharp) | ✓ Proven (§1.4–1.5) |
| DPP-d | `ω^d` | `d`-coordinate learning state | `≤ min` of `d` bounds | ✓ Proven (§1.4) |
| **0-dim PH-SP** [NEW] | `ω^ω` | 0-dim persistence diagram sequence | `< ω^ω` steps | ✓ Proven (Thm 3.1) |
| Sequence Anchor (Higman) | `ω^ω` | Full trajectory word sequences | `< ω^ω` steps | ✓ Proven (§1.5) |
| **Multi-Barcode SP** [NEW] | `ω^{ω(K+1)}` | Full `K`-dim barcode sequence | `< ω^{ω(K+1)}` steps | ✓ Proven (Thm 4.2) |
| Tree Anchor (Kruskal) | `ε₀` | Trajectory trees | `< ε₀` steps | ✓ Proven (§1.6) |
| **Merge-Tree SP** [NEW] | `ε₀` | Farey-labelled merge trees | `< ε₀` steps | ✓ Proven (Thm 5.3) |
| Graph Minor SP (Robertson–Seymour) | `≥ ε₀` | Graph-structured representations | Ackermann-scale | ✓ Proven (20 papers) |

The PH-SP rows occupy the `ω^ω` level (between DPP and Sequence Anchor) and the `ε₀` level (alongside Tree Anchor). The hierarchy is now populated at every ordinal level below `ε₀` in the sequence `ω, ω², ω^d, ω^ω, ω^{ω2}, …, ε₀`.

---

## §7  Algorithm: Topological Permeation Detector (TPD)

The following procedure computes `PD_t` and tests for a TPE at each training step. The computational overhead is `O(M α(M))` per step (dominated by the union-find persistence computation on `M` sample points), negligible relative to backpropagation.

```
Input:
  L_t  evaluated at M sample points θ₁, …, θ_M ∈ Θ
  ε_t  from consecutive gradients (available from KQOM §2.1 embedding)
  PD_{t-1}  from previous step

Output:
  PD_t ∈ (𝒜_Q)*
  IsTPE ∈ {true, false}

Steps:
  1. Q_max ← ⌊1/ε_t⌋
  2. Compute sublevel-set filtration on {L_t(θᵢ)} via union-find  [O(M α(M))]
  3. Extract persistence pairs (bᵢ, dᵢ) for 0-dimensional features
  4. Normalise:  ℓ̃ᵢ ← (dᵢ − bᵢ) / (L_max − L_min)
  5. Discretise: ρᵢ ← round_Q(ℓ̃ᵢ) ∈ 𝒜_Q
  6. Sort (ρ₁, ρ₂, …) in non-decreasing denominator order
  7. PD_t ← (ρ₁, ρ₂, …)
  8. IsTPE ← test PD_{t-1} ≼_PH PD_t  via greedy subsequence match  [O(|PD_{t-1}| · |PD_t|)]
  9. Return (PD_t, IsTPE)
```

**Subsequence match (Step 8):** initialise pointer `j ← 1`; for each `ρ ∈ PD_{t-1}` in order, advance `j` through `PD_t` until `ρ ≼_𝒜 PD_t[j]` (i.e., `q(ρ) ≤ q(PD_t[j])`). If `j` exceeds `|PD_t|` before all elements of `PD_{t-1}` are matched, return `false`; otherwise `true`.

**Diagnostic interpretation.** The TPE flag `IsTPE = true` at step `t` certifies that the loss landscape at step `t` matches every prominent feature of the landscape at step `t−1` with a feature of no greater prominence — the landscape has not developed new dominant basin structure since the previous step. The Topological Resistance Width:

```
TRW(t)  :=  size of the largest antichain in { PD_{t'} : t' ≤ t }
           under ≼_PH
```

is a computable complexity measure of the landscape evolution, finite at every `t` by Theorem 1.8 (Finite Width applied to `((𝒜_Q)*, ≼_PH)`).

---

## §8  Open Problem O10

**O10 — Trajectory–Merge Tree Unification.**

The Trajectory Tree `T_t` of §1.6 and the Merge Tree `M_t` of Definition 5.1 are both `𝒜_Q`-labelled rooted trees, and by Theorem 1.7 and Theorem 5.3 respectively, both are SP at ordinal `ε₀`. The two trees describe the same loss landscape from complementary perspectives:

- `T_t`: temporal, encodes the *sequence of gradient states* visited during training; nodes labelled by Farey convergents `(p_t, q_t)` of the gradient ratio `ρ_t`.
- `M_t`: topological, encodes the *sublevel-set hierarchy* of the current loss function; nodes labelled by Farey-discretised persistence lengths `ρ_i = round_Q(ℓ̃_i)`.

**Conjecture.** Under the KQOM order-compatible conditions of §2.2, there exists a canonical injective tree-map `φ: nodes(T_t) → nodes(M_t)` that is order-preserving with respect to `≼_T` and `≼_M`, and satisfies `label_{T_t}(v) = label_{M_t}(φ(v))`. That is: the gradient-ratio Farey convergent at training step `τ` equals the persistence-length Farey discretisation of the basin that `θ_τ` occupies at that step.

**Significance.** If the conjecture holds, then: (a) Theorem 1.7 and Theorem 5.3 are the same theorem in two languages — the order-theoretic statement (trajectory tree SP) and the topological statement (merge tree SP) are equivalent; (b) the KQOM quantity `q*(t)` is directly readable as a persistence invariant of the current loss landscape, providing a purely topological interpretation of the curvature signature; (c) the Phase Oracle condition `sign(λ₁)` from §3.1 would have a topological reformulation in terms of whether the merge-tree depth is decreasing.

**Current status:** Open. Falsified by exhibiting a training step `τ` at which `q_τ` (gradient convergent) and `round_Q(ℓ̃(τ))` (persistence length of occupied basin) differ by more than the Farey-rounding tolerance `1/Q_max`. Proved by deriving an explicit correspondence formula under the assumption that the loss landscape is locally quadratic in the basin containing `θ_τ`.

---

## Logical Dependencies

```
(𝒜_Q, ≼_𝒜) is SP   [Thm 1.3]
        │
        ├──→  (𝒜_Q*, ≼_PH) is SP at ω^ω       [Thm 3.1 — via Higman, Thm 1.6]
        │              │
        │              └──→  (𝒜_Q*)^{K+1} is SP at ω^{ω(K+1)}   [Thm 4.2 — via DPP, Thm 1.4]
        │
        └──→  𝒯(𝒜_Q) is SP at ε₀              [Thm 5.3 — via Kruskal, Thm 1.7]

                    ↕  [O10: conjectured canonical isomorphism]

Trajectory Tree T_t ∈ 𝒯(𝒜_Q) is SP at ε₀    [Thm 1.7, existing KQOM result]
```

---

## Proven Results Summary (PH-SP Extension)

| # | Statement | Status |
|---|-----------|--------|
| PH1 | `((𝒜_Q)*, ≼_PH)` is SP at ordinal `ω^ω` | ✓ Proven (Thm 3.1) |
| PH2 | Every training trajectory has infinitely many TPEs | ✓ Proven (Thm 3.1, consequence) |
| PH3 | Every Topological Resistance Chain has finite length `< ω^ω` | ✓ Proven (Thm 3.1, consequence) |
| PH4 | Full `K`-dim barcode sequence is SP at `ω^{ω(K+1)}` | ✓ Proven (Thm 4.2) |
| PH5 | Farey-labelled merge trees are SP at `ε₀` | ✓ Proven (Thm 5.3) |
| PH6 | Topological Resistance Width `TRW(t)` is finite for all `t` | ✓ Proven (Thm 1.8 + PH1) |
| O10 | Canonical order-preserving embedding `T_t ↪ M_t` | [C] Open |

---

*Theoretical foundations: Dickson (1913) · Higman (1952) · Kruskal (1960) · Nash-Williams (1963) · Edelsbrunner–Harer (2010) · Robertson–Seymour (1985–2004) · ZF axioms Z1–Z8.*
