# Changelog

All notable changes to this project will be documented in this file.

## [0.2.0]

The crate is now described as what it is: constant forms on the flat n-torus.

### Fixed
- `d` of a constant form is 0 (0.1.0 returned non-zero forms).
- Betti numbers are C(n,k) (0.1.0 returned all zeros for n = 3).
- The Hodge star matrix was transposed: in 2D, ⋆dx gave -dy.
- `kernel_basis` missed kernel vectors of matrices with more columns than rows.
- The E1 page counted each Betti number several times.

### Changed
- Constructors, `apply`, form arithmetic, `hodge_decompose`, `k_subsets`,
  `kernel_basis` and the knowledge functions return `Option` instead of panicking.
- Dimensions are limited to `MAX_DIM` = 12.
- `understanding_quality` is `None` for a zero form (was 1.0).

## [0.1.0] - 2025-01-01

### Added
- HodgeStar operator for differential forms
- KnowledgeSpace with de Rham cohomology
- Wedge product, exterior derivative, and Laplacian
- Harmonic form computation
- Spectral sequence infrastructure
- Binomial coefficient and k-subset utilities
- Integration tests with nalgebra and approx
