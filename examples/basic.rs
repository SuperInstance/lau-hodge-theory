//! Basic example for `lau-hodge-theory`, from the README quick-start (verified as a doctest where the crate includes it).
#![allow(unused_variables, unused_mut)]

use lau_hodge_theory::*;

fn main() {
    let dx = DifferentialForm::new(2, 1, vec![1.0, 0.0]).unwrap();

    // ⋆dx = dy
    let star_dx = HodgeStar::new(2, 1).unwrap().apply(&dx).unwrap();
    assert_eq!(star_dx.coefficients, vec![0.0, 1.0]);

    // d of a constant form is zero
    let d_dx = ExteriorDerivative::new(2, 1).unwrap().apply(&dx).unwrap();
    assert!(d_dx.is_zero());

    // The 3-torus has Betti numbers 1, 3, 3, 1
    let ss = HodgeSpectralSequence::new(3).unwrap();
    assert_eq!(ss.total_cohomology(), vec![1, 3, 3, 1]);

    let parts = hodge_decompose(&dx).unwrap();
    assert!(parts.verify(1e-12));
    assert!(parts.exact.is_zero() && parts.coexact.is_zero());
    println!("lau-hodge-theory basic example ok");
}
