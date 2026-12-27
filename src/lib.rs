#![deny(unsafe_code)]
//! # Constant differential forms on the flat n-torus
//!
//! This is Hodge theory in its simplest case only. Every form here has constant
//! coefficients, so `d = 0`, `delta = 0` and every form is harmonic. The crate
//! does not discretise manifolds or take derivatives of functions.
//!
//! Dimensions above [`MAX_DIM`], wrong lengths and non-finite numbers give `None`.
//!
//! # Example
//!
//! ```
//! //! Basic example for `lau-hodge-theory`, from the README quick-start (verified as a doctest where the crate includes it).
//! #![allow(unused_variables, unused_mut)]
//!
//! use lau_hodge_theory::*;
//!
//! fn main() {
//!     let dx = DifferentialForm::new(2, 1, vec![1.0, 0.0]).unwrap();
//!
//!     // ⋆dx = dy
//!     let star_dx = HodgeStar::new(2, 1).unwrap().apply(&dx).unwrap();
//!     assert_eq!(star_dx.coefficients, vec![0.0, 1.0]);
//!
//!     // d of a constant form is zero
//!     let d_dx = ExteriorDerivative::new(2, 1).unwrap().apply(&dx).unwrap();
//!     assert!(d_dx.is_zero());
//!
//!     // The 3-torus has Betti numbers 1, 3, 3, 1
//!     let ss = HodgeSpectralSequence::new(3).unwrap();
//!     assert_eq!(ss.total_cohomology(), vec![1, 3, 3, 1]);
//!
//!     let parts = hodge_decompose(&dx).unwrap();
//!     assert!(parts.verify(1e-12));
//!     assert!(parts.exact.is_zero() && parts.coexact.is_zero());
//!     println!("lau-hodge-theory basic example ok");
//! }
//! ```
//!

use nalgebra::{DMatrix, DVector};
use serde::{Deserialize, Serialize};
use std::fmt;

pub mod hodge_star;
pub mod knowledge;

pub use hodge_star::HodgeStar;
pub use knowledge::KnowledgeSpace;

#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

/// Largest manifold dimension accepted by forms and operators.
pub const MAX_DIM: usize = 12;

/// Binomial coefficient C(n, k). Saturates at `usize::MAX` when too large.
pub fn binomial(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut result = 1u128;
    for i in 0..k {
        result = match result.checked_mul((n - i) as u128) {
            Some(r) => r / (i as u128 + 1),
            None => return usize::MAX,
        };
    }
    usize::try_from(result).unwrap_or(usize::MAX)
}

/// All k-element subsets of {0, ..., n-1} in lexicographic order.
///
/// `None` if `n > 64` or there are more than 100 000 subsets.
pub fn k_subsets(n: usize, k: usize) -> Option<Vec<Vec<usize>>> {
    if n > 64 || binomial(n, k) > 100_000 {
        return None;
    }
    if k == 0 {
        return Some(vec![vec![]]);
    }
    if k > n {
        return Some(vec![]);
    }
    let mut current: Vec<usize> = (0..k).collect();
    let mut result = vec![current.clone()];
    // The rightmost position that can still move, until none can.
    while let Some(i) = (0..k).rev().find(|&i| current[i] < n - k + i) {
        current[i] += 1;
        for j in (i + 1)..k {
            current[j] = current[j - 1] + 1;
        }
        result.push(current.clone());
    }
    Some(result)
}

// ---------------------------------------------------------------------------
// Differential Form
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DifferentialForm {
    pub degree: usize,
    pub coefficients: Vec<f64>,
    pub manifold_dim: usize,
}

impl DifferentialForm {
    /// `None` if the dimension is above [`MAX_DIM`], the number of
    /// coefficients is not C(n, k), or a coefficient is not finite.
    pub fn new(manifold_dim: usize, degree: usize, coefficients: Vec<f64>) -> Option<Self> {
        let form = Self {
            degree,
            coefficients,
            manifold_dim,
        };
        form.is_valid().then_some(form)
    }

    pub fn zero(manifold_dim: usize, degree: usize) -> Option<Self> {
        if manifold_dim > MAX_DIM {
            return None;
        }
        Self::new(
            manifold_dim,
            degree,
            vec![0.0; binomial(manifold_dim, degree)],
        )
    }

    /// The fields are public, so a form built or loaded by hand may be malformed.
    pub fn is_valid(&self) -> bool {
        self.manifold_dim <= MAX_DIM
            && self.coefficients.len() == binomial(self.manifold_dim, self.degree)
            && self.coefficients.iter().all(|c| c.is_finite())
    }

    fn same_space(&self, other: &Self) -> bool {
        self.is_valid()
            && other.is_valid()
            && self.degree == other.degree
            && self.manifold_dim == other.manifold_dim
    }

    pub fn len(&self) -> usize {
        self.coefficients.len()
    }
    pub fn is_empty(&self) -> bool {
        self.coefficients.is_empty()
    }
    /// Every coefficient is below 1e-10 in size.
    pub fn is_zero(&self) -> bool {
        self.coefficients.iter().all(|c| c.abs() < 1e-10)
    }
    pub fn norm(&self) -> f64 {
        self.coefficients.iter().fold(0.0, |a, &c| a.hypot(c))
    }

    pub fn add(&self, other: &Self) -> Option<Self> {
        if !self.same_space(other) {
            return None;
        }
        Self::new(
            self.manifold_dim,
            self.degree,
            self.coefficients
                .iter()
                .zip(&other.coefficients)
                .map(|(a, b)| a + b)
                .collect(),
        )
    }

    pub fn scale(&self, s: f64) -> Option<Self> {
        Self::new(
            self.manifold_dim,
            self.degree,
            self.coefficients.iter().map(|c| c * s).collect(),
        )
    }

    pub fn inner_product(&self, other: &Self) -> Option<f64> {
        if !self.same_space(other) {
            return None;
        }
        let sum: f64 = self
            .coefficients
            .iter()
            .zip(&other.coefficients)
            .map(|(a, b)| a * b)
            .sum();
        sum.is_finite().then_some(sum)
    }
}

/// `matrix * form`, if the form lives in the operator's source space.
fn apply_matrix(
    matrix: &DMatrix<f64>,
    n: usize,
    from: usize,
    to: usize,
    form: &DifferentialForm,
) -> Option<DifferentialForm> {
    if !form.is_valid() || form.manifold_dim != n || form.degree != from {
        return None;
    }
    let v = DVector::from_vec(form.coefficients.clone());
    DifferentialForm::new(n, to, (matrix * v).iter().cloned().collect())
}

/// Operators exist for dimensions up to [`MAX_DIM`] and degrees 0 to n.
fn supported(n: usize, k: usize) -> bool {
    n <= MAX_DIM && k <= n
}

impl fmt::Display for DifferentialForm {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}-form[", self.degree)?;
        for (i, c) in self.coefficients.iter().enumerate() {
            if i > 0 {
                write!(f, ", ")?;
            }
            write!(f, "{:.4}", c)?;
        }
        write!(f, "]")
    }
}

// ---------------------------------------------------------------------------
// Exterior Derivative d: Ω^k → Ω^(k+1)
// ---------------------------------------------------------------------------

pub struct ExteriorDerivative {
    pub manifold_dim: usize,
    pub from_degree: usize,
    matrix: DMatrix<f64>,
}

impl ExteriorDerivative {
    /// The zero map: a form with constant coefficients is closed.
    pub fn new(manifold_dim: usize, from_degree: usize) -> Option<Self> {
        supported(manifold_dim, from_degree).then(|| Self {
            manifold_dim,
            from_degree,
            matrix: DMatrix::zeros(
                binomial(manifold_dim, from_degree + 1),
                binomial(manifold_dim, from_degree),
            ),
        })
    }

    pub fn apply(&self, form: &DifferentialForm) -> Option<DifferentialForm> {
        apply_matrix(
            &self.matrix,
            self.manifold_dim,
            self.from_degree,
            self.from_degree + 1,
            form,
        )
    }

    pub fn matrix(&self) -> &DMatrix<f64> {
        &self.matrix
    }
}

// ---------------------------------------------------------------------------
// Hodge Star ⋆: Ω^k → Ω^(n-k)
// ---------------------------------------------------------------------------

// Defined in hodge_star.rs, re-exported above.

// ---------------------------------------------------------------------------
// Co-derivative delta: constant forms are co-closed, so this is zero.
// ---------------------------------------------------------------------------

pub struct CoDerivative {
    pub manifold_dim: usize,
    pub from_degree: usize,
    matrix: DMatrix<f64>,
}

impl CoDerivative {
    pub fn new(manifold_dim: usize, from_degree: usize) -> Option<Self> {
        if !supported(manifold_dim, from_degree) {
            return None;
        }
        let rows = match from_degree {
            0 => 0,
            k => binomial(manifold_dim, k - 1),
        };
        Some(Self {
            manifold_dim,
            from_degree,
            matrix: DMatrix::zeros(rows, binomial(manifold_dim, from_degree)),
        })
    }

    /// `None` for 0-forms: there is no degree below 0.
    pub fn apply(&self, form: &DifferentialForm) -> Option<DifferentialForm> {
        let to = self.from_degree.checked_sub(1)?;
        apply_matrix(&self.matrix, self.manifold_dim, self.from_degree, to, form)
    }

    pub fn matrix(&self) -> &DMatrix<f64> {
        &self.matrix
    }
}

// ---------------------------------------------------------------------------
// Laplace-de Rham, zero on constant forms
// ---------------------------------------------------------------------------

#[derive(Clone)]
pub struct LaplaceDeRham {
    pub manifold_dim: usize,
    pub degree: usize,
    matrix: DMatrix<f64>,
}

impl LaplaceDeRham {
    pub fn new(manifold_dim: usize, degree: usize) -> Option<Self> {
        if !supported(manifold_dim, degree) {
            return None;
        }
        let dim = binomial(manifold_dim, degree);
        Some(Self {
            manifold_dim,
            degree,
            matrix: DMatrix::zeros(dim, dim),
        })
    }

    pub fn apply(&self, form: &DifferentialForm) -> Option<DifferentialForm> {
        apply_matrix(
            &self.matrix,
            self.manifold_dim,
            self.degree,
            self.degree,
            form,
        )
    }

    /// False for a form of another dimension or degree, or a malformed one.
    pub fn is_harmonic(&self, form: &DifferentialForm) -> bool {
        self.apply(form).is_some_and(|f| f.is_zero())
    }

    pub fn matrix(&self) -> &DMatrix<f64> {
        &self.matrix
    }

    /// The basis forms dx_I: the whole space is harmonic.
    pub fn harmonic_forms(&self) -> Vec<DifferentialForm> {
        let dim = self.matrix.ncols();
        (0..dim)
            .map(|i| DifferentialForm {
                degree: self.degree,
                manifold_dim: self.manifold_dim,
                coefficients: (0..dim).map(|j| f64::from(i == j)).collect(),
            })
            .collect()
    }

    pub fn betti_number(&self) -> usize {
        self.matrix.ncols()
    }
}

// ---------------------------------------------------------------------------
// Hodge Decomposition
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct HodgeDecomposition {
    pub exact: DifferentialForm,
    pub coexact: DifferentialForm,
    pub harmonic: DifferentialForm,
    pub original: DifferentialForm,
}

impl HodgeDecomposition {
    /// The three parts add up to the original, coefficient by coefficient.
    pub fn verify(&self, tol: f64) -> bool {
        self.exact
            .add(&self.coexact)
            .and_then(|s| s.add(&self.harmonic))
            .and_then(|s| s.add(&self.original.scale(-1.0)?))
            .is_some_and(|r| r.coefficients.iter().all(|c| c.abs() < tol))
    }
}

/// On constant forms the exact and co-exact parts are zero and the form is its
/// own harmonic part. `None` for a malformed form or a degree above n.
pub fn hodge_decompose(form: &DifferentialForm) -> Option<HodgeDecomposition> {
    if !form.is_valid() || form.degree > form.manifold_dim {
        return None;
    }
    let zero = DifferentialForm::zero(form.manifold_dim, form.degree)?;
    Some(HodgeDecomposition {
        exact: zero.clone(),
        coexact: zero,
        harmonic: form.clone(),
        original: form.clone(),
    })
}

// ---------------------------------------------------------------------------
// Hodge Isomorphism: H^k ≅ Harm^k
// ---------------------------------------------------------------------------

pub struct HodgeIsomorphism {
    pub manifold_dim: usize,
    laplacians: Vec<LaplaceDeRham>,
}

impl HodgeIsomorphism {
    pub fn new(manifold_dim: usize) -> Option<Self> {
        if manifold_dim > MAX_DIM {
            return None;
        }
        let laplacians = (0..=manifold_dim)
            .map(|k| LaplaceDeRham::new(manifold_dim, k))
            .collect::<Option<_>>()?;
        Some(Self {
            manifold_dim,
            laplacians,
        })
    }

    pub fn betti_number(&self, k: usize) -> usize {
        self.laplacians.get(k).map_or(0, |l| l.betti_number())
    }

    pub fn harmonic_representatives(&self, k: usize) -> Vec<DifferentialForm> {
        self.laplacians
            .get(k)
            .map_or_else(Vec::new, |l| l.harmonic_forms())
    }

    /// Checks that in every degree there are C(n, k) forms and each is harmonic.
    pub fn verify_isomorphism(&self) -> bool {
        self.laplacians.iter().enumerate().all(|(k, lap)| {
            let forms = lap.harmonic_forms();
            forms.len() == binomial(self.manifold_dim, k)
                && forms.iter().all(|h| lap.is_harmonic(h))
        })
    }
}

// ---------------------------------------------------------------------------
// Spectral Sequence
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SpectralSequencePage {
    pub r: usize,
    pub terms: Vec<(usize, usize, f64)>,
}

#[derive(Clone, Debug)]
pub struct HodgeSpectralSequence {
    pub manifold_dim: usize,
    pub betti_numbers: Vec<usize>,
}

impl HodgeSpectralSequence {
    pub fn new(manifold_dim: usize) -> Option<Self> {
        if manifold_dim > MAX_DIM {
            return None;
        }
        Some(Self {
            manifold_dim,
            betti_numbers: (0..=manifold_dim)
                .map(|k| binomial(manifold_dim, k))
                .collect(),
        })
    }

    fn page(&self, r: usize) -> SpectralSequencePage {
        let terms = self
            .betti_numbers
            .iter()
            .enumerate()
            .filter(|(_, &b)| b > 0)
            .map(|(p, &b)| (p, 0, b as f64))
            .collect();
        SpectralSequencePage { r, terms }
    }

    /// All differentials vanish here, so this equals [`Self::e_inf_page`].
    pub fn e1_page(&self) -> SpectralSequencePage {
        self.page(1)
    }

    pub fn e_inf_page(&self) -> SpectralSequencePage {
        self.page(usize::MAX)
    }

    pub fn total_cohomology(&self) -> Vec<usize> {
        self.betti_numbers.clone()
    }
}

// ---------------------------------------------------------------------------
// Kernel basis via SVD
// ---------------------------------------------------------------------------

/// Orthonormal basis of the null space of `matrix`.
///
/// `None` if an entry is not finite, there are more than 4096 rows or columns,
/// or the SVD does not converge.
pub fn kernel_basis(matrix: &DMatrix<f64>) -> Option<Vec<Vec<f64>>> {
    let (m, n) = matrix.shape();
    if m > 4096 || n > 4096 || matrix.iter().any(|x| !x.is_finite()) {
        return None;
    }
    if n == 0 {
        return Some(vec![]);
    }
    // Zero rows do not change the kernel, and make V square.
    let square = matrix.clone().resize(m.max(n), n, 0.0);
    let svd = square.try_svd(false, true, f64::EPSILON, 100_000)?;
    let v_t = svd.v_t?;
    let largest = svd.singular_values.max();
    let tol = largest * (m.max(n) as f64) * f64::EPSILON * 8.0;
    Some(
        (0..n)
            .filter(|&j| svd.singular_values[j] <= tol)
            .map(|j| v_t.row(j).iter().cloned().collect())
            .collect(),
    )
}
