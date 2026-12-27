# lau-hodge-theory

Hodge theory in its simplest exact case: constant-coefficient
differential forms on the flat n-torus Tⁿ (n ≤ 12), where `d = 0`,
`δ = 0`, every form is harmonic, the Hodge star is a signed permutation
matrix, and the Betti numbers are `C(n, k)`. It is finite linear algebra
with the conventions stated precisely, not a solver for forms on
general manifolds.

```toml
[dependencies]
lau-hodge-theory = "0.2.2"
```

## Why it exists

What are the Hodge star, the Hodge decomposition and the de Rham Betti
numbers when every ingredient can be written down exactly? On the flat
torus with constant coefficients they can, and this crate encodes that
case with tested sign conventions — a reference to check other
implementations' conventions against, or a teaching companion.

What it deliberately is **not**:

- **Not a PDE or mesh solver.** No discretisation, no non-constant
  coefficients, no derivatives of functions. `ExteriorDerivative`,
  `CoDerivative` and `LaplaceDeRham` are zero maps because on constant
  forms they *are* zero, not because they are stubs.
- **Not Hodge decomposition of data on graphs.** Edge flows on a graph
  (gradient + curl + harmonic) live in
  [hodge-consensus](https://github.com/SuperInstance/hodge-consensus) and
  [obstruction-consensus](https://github.com/SuperInstance/obstruction-consensus).
- **Not homology of arbitrary spaces.** Betti numbers here are those of
  the torus only; for simplicial complexes use
  [lau-algebraic-topology](https://github.com/SuperInstance/lau-algebraic-topology).

Corrected in 0.2.2 (pinned in `tests/textbook_invariants.rs`): the
`knowledge` module's docs described its three fields as "derivable
knowledge", "constrained knowledge" and "core understanding" as if they
were computed; they are the exact, co-exact and harmonic parts, and the
first two are always zero. A metaphor and an ecosystem table with
unverified figures were removed from this README.

## Theory

**Forms.** Fix `n ≤ MAX_DIM = 12`. A constant k-form is
`ω = Σ_I ω_I dx_I`, `I = (i₁ < … < i_k) ⊂ {0,…,n−1}`. The coefficient
vector has length `C(n, k)` in the **lexicographic** order of the
subsets, as produced by `k_subsets(n, k)`; in 3D the 2-form basis is
`[dx∧dy, dx∧dz, dy∧dz]`. A `DifferentialForm` is *valid* when `n ≤ 12`,
the length is `C(n, k)`, and every coefficient is finite; `k > n` gives
the valid empty form (Ωᵏ = 0). The pointwise inner product is
`⟨ω, η⟩ = Σ ω_I η_I` (the `dx_I` are orthonormal for the flat metric);
`norm` is its square root, computed with `hypot` to avoid overflow.

**Hodge star.** With the standard orientation `dx₀ ∧ … ∧ dx₍ₙ₋₁₎`,

`⋆dx_I = ε(I, Iᶜ) dx_{Iᶜ}`,

where `Iᶜ` is the increasing complement and `ε(I, Iᶜ)` the sign of the
permutation `(I, Iᶜ)`. Equivalently `dx_I ∧ ⋆dx_I = vol`, which is the
defining identity `α ∧ ⋆β = ⟨α, β⟩ vol`. So `⋆dx = dy`, `⋆dy = −dx` in
2D; `⋆dx = dy∧dz`, `⋆dy = −dx∧dz`, `⋆dz = dx∧dy` in 3D.

*Theorem (proved exhaustively, 91 cases).* For every `0 ≤ k ≤ n ≤ 12`:
`⋆⋆ = (−1)^{k(n−k)}` on Ωᵏ, and the matrix of ⋆ is orthogonal with one
`±1` per column (⋆ is an isometry). Test:
`double_star_sign_and_isometry_exhaustive`.

**Why everything else vanishes.** `d` differentiates coefficients; a
constant has derivative 0, so `dω = 0`, `δω = ±⋆d⋆ω = 0` and
`Δ = dδ + δd = 0`. Hence every constant form is harmonic, and the Hodge
decomposition `ω = dα + δβ + γ` has `dα = δβ = 0`, `γ = ω`. On the flat
torus the converse also holds: harmonic forms are exactly the constant
ones (harmonic coefficients are harmonic functions on a compact
manifold, hence constant). By the Hodge theorem
`Hᵏ_dR(Tⁿ) ≅ Harmᵏ`, giving

*Betti numbers* `b_k(Tⁿ) = C(n, k)`, `Σ b_k = 2ⁿ`, Euler characteristic
`χ = Σ (−1)ᵏ C(n, k) = 0` for `n ≥ 1` (1 for `n = 0`). Tested for every
`n = 0..=12`.

**Spectral sequence.** `HodgeSpectralSequence` records the degenerate
case: all differentials are zero, so `E₁ = E_∞`, with term
`(p, 0, b_p)` for each `p = 0..=n`. It is a bookkeeping device here, not
a spectral-sequence engine.

**Kernel.** `kernel_basis(M)` pads `M` with zero rows to at least square,
takes an SVD, and returns the right singular vectors whose singular
value is `≤ σ_max · max(m, n) · ε · 8` — an orthonormal basis of the
numerical null space. For the zero matrix every column is kernel.

## Worked examples

Hand-checkable; asserted here (doctest) and in
`tests/textbook_invariants.rs`.

```rust
use lau_hodge_theory::*;

// *dx = dy, *dy = -dx in 2D.
let dx = DifferentialForm::new(2, 1, vec![1.0, 0.0]).unwrap();
let dy = DifferentialForm::new(2, 1, vec![0.0, 1.0]).unwrap();
let star = HodgeStar::new(2, 1).unwrap();
assert_eq!(star.apply(&dx).unwrap().coefficients, vec![0.0, 1.0]);
assert_eq!(star.apply(&dy).unwrap().coefficients, vec![-1.0, 0.0]);
assert!(star.verify_double_star()); // ** = (-1)^(1*1) = -1

// In 3D, *dy = -dx^dz: basis [dx^dy, dx^dz, dy^dz].
let dy3 = DifferentialForm::new(3, 1, vec![0.0, 1.0, 0.0]).unwrap();
let s = HodgeStar::new(3, 1).unwrap().apply(&dy3).unwrap();
assert_eq!(s.coefficients, vec![0.0, -1.0, 0.0]);

// d of a constant form is zero; the decomposition is all harmonic.
assert!(ExteriorDerivative::new(2, 1).unwrap().apply(&dx).unwrap().is_zero());
let parts = hodge_decompose(&dx).unwrap();
assert!(parts.verify(1e-12));
assert!(parts.exact.is_zero() && parts.coexact.is_zero());

// Betti numbers of T^3: 1, 3, 3, 1; Euler characteristic 0.
let ss = HodgeSpectralSequence::new(3).unwrap();
assert_eq!(ss.total_cohomology(), vec![1, 3, 3, 1]);
assert_eq!(KnowledgeSpace::new(3).unwrap().euler_characteristic(), Some(0));

// Norm and inner product: |(1, 2)| = sqrt 5.
let a = DifferentialForm::new(2, 1, vec![1.0, 2.0]).unwrap();
assert_eq!(a.inner_product(&a), Some(5.0));
assert_eq!(a.norm(), 5f64.sqrt());

// Kernel of [[1, 1], [1, 1]] is spanned by (1, -1)/sqrt 2.
let m = nalgebra::DMatrix::from_row_slice(2, 2, &[1.0, 1.0, 1.0, 1.0]);
let k = kernel_basis(&m).unwrap();
assert_eq!(k.len(), 1);
assert!((k[0][0] + k[0][1]).abs() < 1e-12);
```

**Proving ground.** `cargo run --release --example proving_ground`
prints `iterations=20 count_checksum=210`; identical on Jetson AGX Thor
(aarch64) and ProArt WSL2 (x86_64), measured 2026-12-26, single-run
wall times 0.027–0.108 ms (timer-resolution scale; a smoke test, not a
benchmark). See `docs/THOR-PROVING-GROUND.md`.

## API guide

Every constructor and operation returns `Option`; nothing in the library
panics. `None` means the input was outside the stated domain.

| Signature | `None` when |
|---|---|
| `DifferentialForm::new(manifold_dim: usize, degree: usize, coefficients: Vec<f64>) -> Option<Self>` | `n > 12`, length ≠ `C(n, k)`, a non-finite coefficient |
| `DifferentialForm::zero(n, k) -> Option<Self>` | `n > 12` |
| `form.add(&other) -> Option<Self>` | either invalid, degree/dimension differ, sum not finite |
| `form.scale(s: f64) -> Option<Self>` | invalid, or a product not finite |
| `form.inner_product(&other) -> Option<f64>` | as `add` |
| `form.norm() -> f64`, `len()`, `is_empty()`, `is_valid()`, `is_zero()` (every `|c| < 1e-10`) | infallible |
| `HodgeStar::new(n, k) -> Option<HodgeStar>` | `n > 12` or `k > n` |
| `star.apply(&form) -> Option<DifferentialForm>` | form not a valid k-form in dimension n |
| `star.matrix() -> &DMatrix<f64>`, `star.verify_double_star() -> bool` | infallible |
| `ExteriorDerivative::new(n, k)`, `CoDerivative::new(n, k)`, `LaplaceDeRham::new(n, k)` | `n > 12` or `k > n` |
| `.apply(&form)` on those | wrong space; `CoDerivative` on 0-forms always `None` |
| `LaplaceDeRham::{is_harmonic, harmonic_forms, betti_number}` | `is_harmonic` is `false` for a wrong-space form |
| `hodge_decompose(&form) -> Option<HodgeDecomposition>` | invalid form or `k > n` |
| `HodgeDecomposition::verify(tol) -> bool` | — |
| `HodgeIsomorphism::new(n)`, `HodgeSpectralSequence::new(n)` | `n > 12` |
| `betti_number(k)` | returns 0 for `k > n` |
| `k_subsets(n, k) -> Option<Vec<Vec<usize>>>` | `n > 64` or more than 100 000 subsets |
| `binomial(n, k) -> usize` | saturates at `usize::MAX`; 0 for `k > n` |
| `kernel_basis(&DMatrix<f64>) -> Option<Vec<Vec<f64>>>` | non-finite entry, > 4096 rows or columns, SVD non-convergence |

`knowledge` (re-exported `KnowledgeSpace`): `KnowledgeForm::new(form,
labels)` (`None` unless one label per coefficient and the form is
valid), `decompose()`, `understanding_quality()` (1.0 for every non-zero
form, `None` for zero), `KnowledgeSpace::{new, euler_characteristic,
zero_form, analyze}`. This module is labels on the same forms; it cannot
distinguish two agents.

Costs: forms are O(C(n, k)); building a `HodgeStar` is
O(C(n, k)²) (subset lookup), at most 924² for `n = 12`; `kernel_basis` is
one SVD.

## Honest limitations

- Constant coefficients on the flat torus only; `d`, `δ`, `Δ` are zero
  maps by mathematics, so the decomposition never has non-zero exact or
  co-exact parts.
- No wedge product, interior product, pullback, or integration.
- `n ≤ 12`. Coefficients are `f64`; `is_zero` uses absolute threshold
  `1e-10`.
- `SpectralSequencePage` stores dimensions as `f64`.
- The exhaustive ⋆ test takes about 36 s in a debug build (ProArt WSL2,
  2026-12-27); it is fast in release.

## Not this? Look next

- **Disagreement / flows on a graph** (gradient vs cyclic vs harmonic
  parts of edge data)? Use
  [hodge-consensus](https://github.com/SuperInstance/hodge-consensus) or
  [obstruction-consensus](https://github.com/SuperInstance/obstruction-consensus)
  — they decompose data on a complex; this crate has no complex.
- **Homology/cohomology of a simplicial complex or network?** Use
  [lau-algebraic-topology](https://github.com/SuperInstance/lau-algebraic-topology).
- **Manifolds, tangent bundles, Stokes, degree theory?** Use
  [lau-differential-topology](https://github.com/SuperInstance/lau-differential-topology).
- **Betti numbers from a Morse function's critical points?** Use
  [lau-morse-theory](https://github.com/SuperInstance/lau-morse-theory).

## Goes with

- Recipe — convention check: build a `DifferentialForm` (`Vec<f64>` in
  lexicographic `dx_I` order) → `HodgeStar::apply` → compare with another
  library's ⋆ on the same basis; a sign mismatch is a convention
  difference (orientation or basis order), decided by
  `dx_I ∧ ⋆dx_I = vol`.
- Recipe — torus sanity check for a topology pipeline: compute Betti
  numbers of a triangulated Tⁿ in
  [lau-algebraic-topology](https://github.com/SuperInstance/lau-algebraic-topology)
  and compare with `HodgeSpectralSequence::new(n)?.total_cohomology()`
  (`Vec<usize>`); a perfect Morse function on Tⁿ in
  [lau-morse-theory](https://github.com/SuperInstance/lau-morse-theory)
  has `C(n, k)` critical points of index k — the same vector.
- `kernel_basis` (`&DMatrix<f64>` → `Vec<Vec<f64>>`) is general and can
  serve any harmonic-space computation that supplies its own Laplacian
  matrix, e.g. a graph Laplacian from
  [hodge-consensus](https://github.com/SuperInstance/hodge-consensus).
- Map: synergy `INTERCONNECTIONS.md` (SuperInstance estate catalog).

## Help improve / expand

- **Wedge product.** Add `DifferentialForm::wedge(&self, &Self) ->
  Option<Self>` in `src/lib.rs`. Pin: `dx_I ∧ ⋆dx_I = vol` for every
  basis form, `n ≤ 6`, and graded commutativity
  `α ∧ β = (−1)^{kl} β ∧ α`. Done: `cargo test` green.
- **Faster star.** Replace the `position` lookup in
  `compute_hodge_star_matrix` (`src/hodge_star.rs`) by a ranking of
  subsets. Pin: the exhaustive test still passes; debug-build time drops.
- **Non-flat metric.** A constant metric `g` (SPD matrix) gives a ⋆ with
  `√det g` and `g⁻¹` factors. Pin: `⋆⋆ = (−1)^{k(n−k)}` still holds and
  the identity metric reproduces the current matrices.

## References

- Warner, F. W. (1983). *Foundations of Differentiable Manifolds and Lie
  Groups*. Springer GTM 94. (Ch. 6: Hodge theorem.)
- Bott, R. & Tu, L. W. (1982). *Differential Forms in Algebraic
  Topology*. Springer GTM 82. (de Rham cohomology of the torus.)
- Morita, S. (2001). *Geometry of Differential Forms*. AMS Translations
  of Mathematical Monographs 201. (Hodge star sign conventions.)
- Hodge, W. V. D. (1941). *The Theory and Applications of Harmonic
  Integrals*. Cambridge University Press.

MIT. Dependencies: `nalgebra`, `serde`.
