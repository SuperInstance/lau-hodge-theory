//! Invariants stated in the README, plus regression pins for documentation
//! errors corrected in 0.2.2.

use lau_hodge_theory::knowledge::KnowledgeForm;
use lau_hodge_theory::*;
use nalgebra::DMatrix;

/// Exhaustive over all 91 pairs (n, k) with 0 <= k <= n <= 12:
/// `** = (-1)^(k(n-k))` and `*` is orthogonal (an isometry of the flat
/// pointwise inner product), with exactly one non-zero (+-1) per column.
#[test]
fn double_star_sign_and_isometry_exhaustive() {
    let mut cases = 0;
    for n in 0..=MAX_DIM {
        for k in 0..=n {
            let star = HodgeStar::new(n, k).unwrap();
            assert!(star.verify_double_star(), "n={n} k={k}");
            let m = star.matrix();
            let gram = m.transpose() * m;
            assert_eq!(gram, DMatrix::identity(binomial(n, k), binomial(n, k)));
            for col in m.column_iter() {
                assert_eq!(col.iter().filter(|v| **v != 0.0).count(), 1);
            }
            cases += 1;
        }
    }
    assert_eq!(cases, 91);
}

/// Worked example: sign convention in 2D and 3D (lexicographic bases).
#[test]
fn star_signs_by_hand() {
    let f = |n, k, c: Vec<f64>| DifferentialForm::new(n, k, c).unwrap();
    let s2 = HodgeStar::new(2, 1).unwrap();
    assert_eq!(
        s2.apply(&f(2, 1, vec![1.0, 0.0])).unwrap().coefficients,
        vec![0.0, 1.0]
    ); // *dx = dy
    assert_eq!(
        s2.apply(&f(2, 1, vec![0.0, 1.0])).unwrap().coefficients,
        vec![-1.0, 0.0]
    ); // *dy = -dx
       // 3D, 2-form basis [dx^dy, dx^dz, dy^dz].
    let s3 = HodgeStar::new(3, 1).unwrap();
    assert_eq!(
        s3.apply(&f(3, 1, vec![1.0, 0.0, 0.0]))
            .unwrap()
            .coefficients,
        vec![0.0, 0.0, 1.0]
    );
    assert_eq!(
        s3.apply(&f(3, 1, vec![0.0, 1.0, 0.0]))
            .unwrap()
            .coefficients,
        vec![0.0, -1.0, 0.0]
    );
    assert_eq!(
        s3.apply(&f(3, 1, vec![0.0, 0.0, 1.0]))
            .unwrap()
            .coefficients,
        vec![1.0, 0.0, 0.0]
    );
    // *1 = volume form, *vol = 1.
    let one = f(3, 0, vec![1.0]);
    assert_eq!(
        HodgeStar::new(3, 0)
            .unwrap()
            .apply(&one)
            .unwrap()
            .coefficients,
        vec![1.0]
    );
}

/// Betti numbers of T^n: b_k = C(n, k), sum 2^n, Euler characteristic 0 for
/// n >= 1 and 1 for n = 0. Exhaustive over n = 0..=12.
#[test]
fn torus_betti_and_euler() {
    for n in 0..=MAX_DIM {
        let ss = HodgeSpectralSequence::new(n).unwrap();
        let b = ss.total_cohomology();
        assert_eq!(b.iter().sum::<usize>(), 1 << n);
        let iso = HodgeIsomorphism::new(n).unwrap();
        assert!(iso.verify_isomorphism());
        assert_eq!(iso.betti_number(n + 1), 0);
        let chi = KnowledgeSpace::new(n)
            .unwrap()
            .euler_characteristic()
            .unwrap();
        assert_eq!(chi, i32::from(n == 0));
        assert_eq!(ss.e1_page().terms.len(), n + 1);
    }
    assert!(HodgeSpectralSequence::new(MAX_DIM + 1).is_none());
}

/// Correction: `KnowledgeForm::decompose` was documented as splitting
/// knowledge into "derivable", "constrained" and "core understanding". For
/// constant forms the first two are identically zero and quality is 1 for
/// every non-zero form — the labels compute nothing.
#[test]
fn knowledge_labels_compute_nothing() {
    for coeffs in [
        vec![1.0, 0.0, 0.0],
        vec![3.0, -4.0, 0.5],
        vec![1e-6, 0.0, 2.0],
    ] {
        let form = DifferentialForm::new(3, 1, coeffs.clone()).unwrap();
        let kf = KnowledgeForm::new(form, vec!["a".into(), "b".into(), "c".into()]).unwrap();
        let d = kf.decompose().unwrap();
        assert!(d.derivable.is_zero() && d.constrained.is_zero());
        assert_eq!(d.core_understanding.coefficients, coeffs);
        assert!((kf.understanding_quality().unwrap() - 1.0).abs() < 1e-15);
    }
    let zero = DifferentialForm::zero(3, 1).unwrap();
    let kf = KnowledgeForm::new(zero, vec![String::new(); 3]).unwrap();
    assert!(kf.understanding_quality().is_none());
}

/// Worked example: kernel of [[1, 1], [1, 1]] is spanned by (1, -1)/sqrt 2.
#[test]
fn kernel_by_hand() {
    let m = DMatrix::from_row_slice(2, 2, &[1.0, 1.0, 1.0, 1.0]);
    let k = kernel_basis(&m).unwrap();
    assert_eq!(k.len(), 1);
    let h = std::f64::consts::FRAC_1_SQRT_2;
    assert!((k[0][0].abs() - h).abs() < 1e-12 && (k[0][0] + k[0][1]).abs() < 1e-12);
    // Zero matrix: whole space. Non-finite entry: None.
    assert_eq!(kernel_basis(&DMatrix::zeros(1, 3)).unwrap().len(), 3);
    assert!(kernel_basis(&DMatrix::from_element(1, 1, f64::NAN)).is_none());
}

/// Failure modes enumerated in the API guide.
#[test]
fn failure_modes() {
    assert!(DifferentialForm::new(2, 1, vec![1.0]).is_none()); // wrong length
    assert!(DifferentialForm::new(2, 1, vec![f64::INFINITY, 0.0]).is_none());
    assert!(DifferentialForm::new(13, 0, vec![1.0]).is_none()); // above MAX_DIM
    let a = DifferentialForm::new(2, 1, vec![1.0, 2.0]).unwrap();
    let b = DifferentialForm::new(3, 1, vec![1.0, 2.0, 3.0]).unwrap();
    assert!(a.add(&b).is_none() && a.inner_product(&b).is_none());
    assert!(a.scale(f64::NAN).is_none());
    assert!(HodgeStar::new(2, 3).is_none());
    assert!(HodgeStar::new(3, 1).unwrap().apply(&a).is_none()); // wrong space
    assert!(CoDerivative::new(2, 0)
        .unwrap()
        .apply(&DifferentialForm::new(2, 0, vec![1.0]).unwrap())
        .is_none());
    // d of a top form lands in the zero-dimensional space Omega^(n+1).
    let top = DifferentialForm::new(2, 2, vec![5.0]).unwrap();
    let d = ExteriorDerivative::new(2, 2).unwrap().apply(&top).unwrap();
    assert!(d.is_empty() && d.degree == 3);
    assert_eq!(a.norm(), 5f64.sqrt());
    assert_eq!(a.inner_product(&a), Some(5.0));
}
