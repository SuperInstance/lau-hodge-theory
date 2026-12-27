//! Hodge star operator ⋆ on differential forms.

use crate::{apply_matrix, binomial, k_subsets, supported, DifferentialForm};
use nalgebra::DMatrix;

/// Hodge star ⋆: Ω^k → Ω^(n-k) for the flat metric and standard orientation:
/// `⋆dx_I = sign(I, I^c) dx_{I^c}`, where `sign` is the sign of the
/// permutation listing `I` then its complement, both increasing. Equivalently
/// `dx_I ∧ ⋆dx_I = dx_0 ∧ ... ∧ dx_{n-1}`.
#[derive(Clone, Debug)]
pub struct HodgeStar {
    /// The dimension n.
    pub manifold_dim: usize,
    /// The source degree k.
    pub from_degree: usize,
    matrix: DMatrix<f64>,
}

impl HodgeStar {
    /// `None` if the dimension is above [`crate::MAX_DIM`] or the degree above n.
    pub fn new(manifold_dim: usize, from_degree: usize) -> Option<Self> {
        if !supported(manifold_dim, from_degree) {
            return None;
        }
        Some(Self {
            manifold_dim,
            from_degree,
            matrix: compute_hodge_star_matrix(manifold_dim, from_degree)?,
        })
    }

    /// `*form`, an (n-k)-form. `None` unless `form` is a valid k-form in
    /// dimension n.
    pub fn apply(&self, form: &DifferentialForm) -> Option<DifferentialForm> {
        apply_matrix(
            &self.matrix,
            self.manifold_dim,
            self.from_degree,
            self.manifold_dim - self.from_degree,
            form,
        )
    }

    /// The signed permutation matrix, `C(n, n-k) x C(n, k)`.
    pub fn matrix(&self) -> &DMatrix<f64> {
        &self.matrix
    }

    /// Checks `** = (-1)^(k(n-k))` on k-forms (to relative tolerance 1e-8).
    pub fn verify_double_star(&self) -> bool {
        let k = self.from_degree;
        let n = self.manifold_dim;
        let Some(star2) = Self::new(n, n - k) else {
            return false;
        };
        let double = star2.matrix() * &self.matrix;
        let expected_sign = if (k * (n - k)).is_multiple_of(2) {
            1.0
        } else {
            -1.0
        };
        let dim = binomial(n, k);
        let identity = DMatrix::identity(dim, dim) * expected_sign;
        double.relative_eq(&identity, 1e-8, 1e-8)
    }
}

fn compute_hodge_star_matrix(n: usize, k: usize) -> Option<DMatrix<f64>> {
    let basis_k = k_subsets(n, k)?;
    let basis_nk = k_subsets(n, n - k)?;
    let mut matrix = DMatrix::zeros(basis_nk.len(), basis_k.len());

    for (j, sigma) in basis_k.iter().enumerate() {
        let complement: Vec<usize> = (0..n).filter(|x| !sigma.contains(x)).collect();
        let i = basis_nk.iter().position(|t| *t == complement)?;
        let mut perm: Vec<usize> = sigma.to_vec();
        perm.extend(&complement);
        matrix[(i, j)] = f64::from(permutation_sign(&perm));
    }
    Some(matrix)
}

fn permutation_sign(perm: &[usize]) -> i32 {
    let n = perm.len();
    let mut visited = vec![false; n];
    let mut sign = 1i32;
    for i in 0..n {
        if visited[i] {
            continue;
        }
        let mut cycle_len = 0;
        let mut j = i;
        while !visited[j] {
            visited[j] = true;
            j = perm[j];
            cycle_len += 1;
        }
        if cycle_len % 2 == 0 {
            sign *= -1;
        }
    }
    sign
}
