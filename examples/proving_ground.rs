//! Proving-ground harness for `lau-hodge-theory`: runs the README quick-start workload
//! 20 times, asserting its checks every iteration, and prints a deterministic
//! iteration count plus measured wall time. Same count on every machine;
//! elapsed time is the measured part. See docs/THOR-PROVING-GROUND.md.
#![allow(unused_variables, unused_mut)]

use lau_hodge_theory::*;

fn main() {
    let iterations: u64 = 20;
    let start = std::time::Instant::now();
    let mut count_checksum: u64 = 0;
    for i in 0..iterations {
        count_checksum += i + 1;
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
    }
    let elapsed_ms = start.elapsed().as_secs_f64() * 1000.0;
    println!(
        "proving_ground crate=lau-hodge-theory iterations={iterations} count_checksum={count_checksum} elapsed_ms={elapsed_ms:.3}"
    );
}
