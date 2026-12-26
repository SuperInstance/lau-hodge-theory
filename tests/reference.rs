//! Checks against the textbook facts for constant forms on the flat n-torus,
//! computed here independently of the crate.
use lau_hodge_theory::*;
use nalgebra::DMatrix;

/// All ascending index lists of length k, by filtering bit masks.
fn subsets(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut all: Vec<Vec<usize>> = (0u32..1 << n)
        .filter(|m| m.count_ones() as usize == k)
        .map(|m| (0..n).filter(|i| m >> i & 1 == 1).collect())
        .collect();
    all.sort();
    all
}

#[test]
fn constant_forms_are_closed() {
    for n in 1..=5 {
        for k in 0..=n {
            let d = ExteriorDerivative::new(n, k).unwrap();
            assert!(d.matrix().iter().all(|&x| x == 0.0), "d n={n} k={k}");
        }
    }
}

#[test]
fn betti_numbers_are_those_of_the_torus() {
    for n in 1..=5 {
        for k in 0..=n {
            let want = subsets(n, k).len();
            assert_eq!(LaplaceDeRham::new(n, k).unwrap().betti_number(), want);
        }
    }
}

#[test]
fn hodge_star_matches_the_inversion_count() {
    for n in 1..=5 {
        for k in 0..=n {
            let star = HodgeStar::new(n, k).unwrap();
            let targets = subsets(n, n - k);
            for (j, set) in subsets(n, k).iter().enumerate() {
                let rest: Vec<usize> = (0..n).filter(|i| !set.contains(i)).collect();
                let inversions = set
                    .iter()
                    .map(|a| rest.iter().filter(|b| *b < a).count())
                    .sum::<usize>();
                let row = targets.iter().position(|t| *t == rest).unwrap();
                for i in 0..targets.len() {
                    let want = match (i == row, inversions % 2) {
                        (false, _) => 0.0,
                        (true, 0) => 1.0,
                        (true, _) => -1.0,
                    };
                    assert_eq!(star.matrix()[(i, j)], want, "n={n} k={k} ({i},{j})");
                }
            }
        }
    }
}

#[test]
fn wide_matrices_keep_their_whole_kernel() {
    let m = DMatrix::from_row_slice(1, 3, &[1.0, 1.0, 1.0]);
    let basis = kernel_basis(&m).unwrap();
    assert_eq!(basis.len(), 2);
    for v in basis {
        assert!(v.iter().sum::<f64>().abs() < 1e-9);
    }
    assert_eq!(kernel_basis(&DMatrix::zeros(0, 2)).unwrap().len(), 2);
}

#[test]
fn degree_above_the_dimension_has_no_harmonic_forms() {
    assert_eq!(HodgeIsomorphism::new(2).unwrap().betti_number(3), 0);
}

#[test]
fn bad_input_is_refused() {
    assert!(DifferentialForm::new(2, 1, vec![f64::NAN, 0.0]).is_none());
    assert!(DifferentialForm::new(2, 1, vec![1.0]).is_none());
    assert!(DifferentialForm::zero(usize::MAX, 1).is_none());
    assert!(HodgeStar::new(2, 3).is_none());
    assert!(HodgeIsomorphism::new(MAX_DIM + 1).is_none());
    assert!(k_subsets(1000, 500).is_none());
    assert_eq!(binomial(1000, 500), usize::MAX);
    assert!(kernel_basis(&DMatrix::from_element(2, 2, f64::NAN)).is_none());
    let zero = knowledge::KnowledgeSpace::new(2).unwrap().zero_form(1);
    assert!(zero.unwrap().understanding_quality().is_none());
}

#[test]
fn kernel_dimension_is_columns_minus_rank() {
    // Products of small integer factors have a known rank.
    let mut seed = 7u64;
    let mut next = move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 40) % 7) as f64 - 3.0
    };
    for _ in 0..200 {
        let rows = 1 + (next() + 3.0) as usize % 5;
        let cols = 1 + (next() + 3.0) as usize % 5;
        let r = 1 + (next() + 3.0) as usize % rows.min(cols);
        // [I; X] and [I, Y] both have rank r, so their product does too.
        let left = DMatrix::from_fn(
            rows,
            r,
            |i, j| if i < r { f64::from(i == j) } else { next() },
        );
        let right = DMatrix::from_fn(
            r,
            cols,
            |i, j| if j < r { f64::from(i == j) } else { next() },
        );
        let m = left * right;
        let basis = kernel_basis(&m).unwrap();
        assert_eq!(basis.len(), cols - r, "{m}");
        for v in basis {
            let image = &m * nalgebra::DVector::from_vec(v);
            assert!(image.iter().all(|x| x.abs() < 1e-9));
        }
    }
}
