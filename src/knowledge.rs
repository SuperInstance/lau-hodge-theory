//! Application: Agent Knowledge as Differential Forms.
//!
//! A naming exercise: labelled constant forms. Every such form is harmonic, so
//! the decomposition cannot tell one knowledge state from another.

use crate::{hodge_decompose, DifferentialForm, HodgeIsomorphism};
use serde::{Deserialize, Serialize};

/// A knowledge form: a differential form representing an agent's knowledge state.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct KnowledgeForm {
    /// The underlying differential form.
    pub form: DifferentialForm,
    /// Semantic labels for the basis elements.
    pub labels: Vec<String>,
}

impl KnowledgeForm {
    /// Create a knowledge form from coefficients and labels.
    /// `None` if the form is malformed or there is not one label per coefficient.
    pub fn new(form: DifferentialForm, labels: Vec<String>) -> Option<Self> {
        (form.is_valid() && form.len() == labels.len()).then_some(Self { form, labels })
    }

    /// The Hodge decomposition under knowledge-flavoured field names:
    /// `derivable` = exact part, `constrained` = co-exact part,
    /// `core_understanding` = harmonic part. The names are labels only; for
    /// constant forms `derivable` and `constrained` are always zero and
    /// `core_understanding` is the whole form, so nothing about knowledge is
    /// computed. `None` for a malformed form.
    pub fn decompose(&self) -> Option<KnowledgeDecomposition> {
        let hodge = hodge_decompose(&self.form)?;
        Some(KnowledgeDecomposition {
            derivable: hodge.exact,
            constrained: hodge.coexact,
            core_understanding: hodge.harmonic,
            total: self.form.clone(),
        })
    }

    /// Norm of the harmonic part over the norm of the form. This is 1 for every
    /// non-zero constant form, and `None` for a zero or malformed one.
    pub fn understanding_quality(&self) -> Option<f64> {
        let decomp = self.decompose()?;
        let total = self.form.norm();
        let quality = decomp.core_understanding.norm() / total;
        (total > 0.0 && quality.is_finite()).then_some(quality)
    }
}

/// Decomposed knowledge state.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct KnowledgeDecomposition {
    /// Derivable knowledge (exact component dα).
    pub derivable: DifferentialForm,
    /// Constrained knowledge (co-exact component δβ).
    pub constrained: DifferentialForm,
    /// Core understanding (harmonic component γ).
    pub core_understanding: DifferentialForm,
    /// Total knowledge form.
    pub total: DifferentialForm,
}

impl KnowledgeDecomposition {
    /// Verify the decomposition.
    pub fn verify(&self) -> bool {
        crate::HodgeDecomposition {
            exact: self.derivable.clone(),
            coexact: self.constrained.clone(),
            harmonic: self.core_understanding.clone(),
            original: self.total.clone(),
        }
        .verify(1e-6)
    }
}

/// A knowledge space: the full space of knowledge forms on a topic manifold.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct KnowledgeSpace {
    /// Dimension of the knowledge manifold.
    pub manifold_dim: usize,
    /// Betti numbers.
    pub betti_numbers: Vec<usize>,
}

impl KnowledgeSpace {
    /// Create a knowledge space of given dimension.
    pub fn new(manifold_dim: usize) -> Option<Self> {
        let iso = HodgeIsomorphism::new(manifold_dim)?;
        let betti_numbers = (0..=manifold_dim).map(|k| iso.betti_number(k)).collect();
        Some(Self {
            manifold_dim,
            betti_numbers,
        })
    }

    /// The Euler characteristic: the alternating sum of the Betti numbers.
    /// `None` if it does not fit (possible only for hand-built values).
    pub fn euler_characteristic(&self) -> Option<i32> {
        let mut sum = 0i32;
        for (k, &b) in self.betti_numbers.iter().enumerate() {
            let b = i32::try_from(b).ok()?;
            sum = if k % 2 == 0 {
                sum.checked_add(b)?
            } else {
                sum.checked_sub(b)?
            };
        }
        Some(sum)
    }

    /// A zero knowledge form of the given degree.
    pub fn zero_form(&self, degree: usize) -> Option<KnowledgeForm> {
        let form = DifferentialForm::zero(self.manifold_dim, degree)?;
        let labels = vec![String::new(); form.len()];
        KnowledgeForm::new(form, labels)
    }

    /// Decompose and measure. `None` for a zero or malformed form, or one from a
    /// space of another dimension.
    pub fn analyze(&self, form: &KnowledgeForm) -> Option<KnowledgeAnalysis> {
        if form.form.manifold_dim != self.manifold_dim {
            return None;
        }
        Some(KnowledgeAnalysis {
            decomposition: form.decompose()?,
            understanding_quality: form.understanding_quality()?,
        })
    }
}

/// Analysis result for a knowledge form.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct KnowledgeAnalysis {
    /// The decomposition (derivable and constrained parts are zero).
    pub decomposition: KnowledgeDecomposition,
    /// Always 1.0 for a form that reaches this struct.
    pub understanding_quality: f64,
}
