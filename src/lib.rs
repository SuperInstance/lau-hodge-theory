#![deny(unsafe_code)]
#![warn(missing_docs)]
//! Constant differential forms on the flat n-torus: Hodge star, zero
//! `d`/`delta`/Laplacian, Hodge decomposition, Betti numbers `C(n, k)`.
//!
//! The README follows as the crate documentation; its example is a doctest.
#![doc = include_str!("../README.md")]

use nalgebra::{DMatrix, DVector};
use serde::{Deserialize, Serialize};
use std::fmt;

pub mod hodge_star;
pub mod knowledge;

pub use hodge_star::HodgeStar;
pub use knowledge::KnowledgeSpace;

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

/// A constant-coefficient k-form on the flat n-torus:
/// `sum_I coefficients[i] dx_I`, with `I` running over the k-subsets of
/// `{0, ..., n-1}` in lexicographic order (see [`k_subsets`]).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DifferentialForm {
    /// The degree k.
    pub degree: usize,
    /// One coefficient per basis form `dx_I`; length C(n, k).
    pub coefficients: Vec<f64>,
    /// The dimension n of the torus.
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

    /// The zero k-form. `None` if the dimension is above [`MAX_DIM`]. A degree
    /// above n gives the (valid) form with no coefficients.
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

    /// Number of coefficients, C(n, k) for a valid form.
    pub fn len(&self) -> usize {
        self.coefficients.len()
    }
    /// True when there are no coefficients (degree above n).
    pub fn is_empty(&self) -> bool {
        self.coefficients.is_empty()
    }
    /// Every coefficient is below 1e-10 in size.
    pub fn is_zero(&self) -> bool {
        self.coefficients.iter().all(|c| c.abs() < 1e-10)
    }
    /// Euclidean norm of the coefficients: the pointwise norm induced by the
    /// flat metric, in which the `dx_I` are orthonormal.
    pub fn norm(&self) -> f64 {
        self.coefficients.iter().fold(0.0, |a, &c| a.hypot(c))
    }

    /// Coefficient-wise sum. `None` if either form is malformed, the degrees or
    /// dimensions differ, or the sum overflows to a non-finite number.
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

    /// Multiply every coefficient by `s`. `None` if the form is malformed or a
    /// product is not finite (e.g. `s` is NaN or infinite).
    pub fn scale(&self, s: f64) -> Option<Self> {
        Self::new(
            self.manifold_dim,
            self.degree,
            self.coefficients.iter().map(|c| c * s).collect(),
        )
    }

    /// Pointwise inner product `sum_I a_I b_I` (flat metric). `None` if the
    /// spaces differ, a form is malformed, or the sum is not finite.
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

/// The exterior derivative `d: Omega^k -> Omega^(k+1)` restricted to constant
/// forms, where it is the zero map.
pub struct ExteriorDerivative {
    /// The dimension n.
    pub manifold_dim: usize,
    /// The source degree k.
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

    /// `d form` (always zero). `None` unless `form` is a valid k-form in
    /// dimension n.
    pub fn apply(&self, form: &DifferentialForm) -> Option<DifferentialForm> {
        apply_matrix(
            &self.matrix,
            self.manifold_dim,
            self.from_degree,
            self.from_degree + 1,
            form,
        )
    }

    /// The operator's matrix in the lexicographic bases (all zeros).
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

/// The codifferential `delta: Omega^k -> Omega^(k-1)` restricted to constant
/// forms, where it is the zero map.
pub struct CoDerivative {
    /// The dimension n.
    pub manifold_dim: usize,
    /// The source degree k.
    pub from_degree: usize,
    matrix: DMatrix<f64>,
}

impl CoDerivative {
    /// `None` if `manifold_dim > MAX_DIM` or `from_degree > manifold_dim`.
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

    /// The operator's matrix in the lexicographic bases (all zeros).
    pub fn matrix(&self) -> &DMatrix<f64> {
        &self.matrix
    }
}

// ---------------------------------------------------------------------------
// Laplace-de Rham, zero on constant forms
// ---------------------------------------------------------------------------

#[derive(Clone)]
/// The Hodge Laplacian `d delta + delta d` on constant k-forms: the zero map,
/// so its kernel (the harmonic forms) is the whole space.
pub struct LaplaceDeRham {
    /// The dimension n.
    pub manifold_dim: usize,
    /// The degree k.
    pub degree: usize,
    matrix: DMatrix<f64>,
}

impl LaplaceDeRham {
    /// `None` if `manifold_dim > MAX_DIM` or `degree > manifold_dim`.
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

    /// `Delta form` (always zero). `None` unless `form` is a valid k-form in
    /// dimension n.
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

    /// The operator's matrix in the lexicographic bases (all zeros).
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

    /// Dimension of the harmonic space, C(n, k): the k-th Betti number of the
    /// n-torus.
    pub fn betti_number(&self) -> usize {
        self.matrix.ncols()
    }
}

// ---------------------------------------------------------------------------
// Hodge Decomposition
// ---------------------------------------------------------------------------

/// `original = exact + coexact + harmonic`. For constant forms the first two
/// are zero.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct HodgeDecomposition {
    /// The exact part `d alpha` (zero here).
    pub exact: DifferentialForm,
    /// The co-exact part `delta beta` (zero here).
    pub coexact: DifferentialForm,
    /// The harmonic part (the whole form here).
    pub harmonic: DifferentialForm,
    /// The decomposed form.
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

/// The Hodge isomorphism `H^k(T^n; R) = Harm^k`, as harmonic representatives
/// (the basis forms `dx_I`) in every degree.
pub struct HodgeIsomorphism {
    /// The dimension n.
    pub manifold_dim: usize,
    laplacians: Vec<LaplaceDeRham>,
}

impl HodgeIsomorphism {
    /// `None` if `manifold_dim > MAX_DIM`.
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

    /// C(n, k); 0 for `k > n`.
    pub fn betti_number(&self, k: usize) -> usize {
        self.laplacians.get(k).map_or(0, |l| l.betti_number())
    }

    /// The basis forms `dx_I` of degree k; empty for `k > n`.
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

/// One page `E_r` of the spectral sequence, as its non-zero terms.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SpectralSequencePage {
    /// The page index; `usize::MAX` stands for `E_infinity`.
    pub r: usize,
    /// `(p, q, dim E_r^{p,q})` for every non-zero term; here `q = 0` and the
    /// dimension is the Betti number `b_p`, stored as `f64`.
    pub terms: Vec<(usize, usize, f64)>,
}

/// A degenerate spectral sequence for the torus: every differential is zero,
/// so `E_1 = E_infinity` and both list the Betti numbers in row `q = 0`.
#[derive(Clone, Debug)]
pub struct HodgeSpectralSequence {
    /// The dimension n.
    pub manifold_dim: usize,
    /// `C(n, k)` for `k = 0..=n`.
    pub betti_numbers: Vec<usize>,
}

impl HodgeSpectralSequence {
    /// `None` if `manifold_dim > MAX_DIM`.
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

    /// The limit page; identical in content to [`Self::e1_page`].
    pub fn e_inf_page(&self) -> SpectralSequencePage {
        self.page(usize::MAX)
    }

    /// Total Betti numbers `[b_0, ..., b_n]`.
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
