# lau-hodge-theory

**This is Hodge theory for constant forms on the flat n-torus only, where d = 0 and every form is harmonic: finite linear algebra, not a solver for manifolds.**

The full Hodge theorem says any form on a compact Riemannian manifold splits into exact, co-exact and harmonic pieces, ω = dα + δβ + γ. Here the first two are always zero, and the harmonic piece is the whole form.

Harmonic forms are the notes that persist — the ones a hermit crab hums walking between tide pools.

## What it computes

A k-form is a list of C(n,k) numbers in the lexicographic basis dx_I.

| Type | On constant forms |
|------|-------------------|
| `DifferentialForm` | coefficients, add, scale, norm, inner product |
| `ExteriorDerivative`, `CoDerivative` | zero maps |
| `LaplaceDeRham` | zero map; `betti_number()` is C(n,k), as for the torus |
| `HodgeStar` | the signed permutation dx_I to ±dx of the complement, with ⋆² = (−1)^(k(n−k)) |
| `hodge_decompose` | exact = 0, co-exact = 0, harmonic = the form |
| `HodgeSpectralSequence` | E₁ = E∞, one term (k, 0) per Betti number |
| `kernel_basis` | null space of any finite matrix, by SVD |
| `knowledge` | the same forms with labels attached |

The `knowledge` module is a naming exercise. Because every constant form is harmonic, `understanding_quality` is 1 for every non-zero form and cannot compare two agents.

Dimensions above `MAX_DIM` (12), wrong coefficient counts and non-finite numbers give `None`.

## Example

```rust
use lau_hodge_theory::*;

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
```

## Testing

`cargo test`. `tests/reference.rs` compares the Hodge star, the Betti numbers and `kernel_basis` with answers computed separately.

## Install

```toml
[dependencies]
lau-hodge-theory = "0.2"
```

See crates.io for the published versions.

## Version history

See [CHANGELOG.md](CHANGELOG.md).

## Links

- API docs: https://docs.rs/lau-hodge-theory
- crates.io: https://crates.io/crates/lau-hodge-theory
- Sibling crate: [lau-algebraic-geometry](https://crates.io/crates/lau-algebraic-geometry)
- Sibling crate: [lau-category-theory](https://crates.io/crates/lau-category-theory)
- Sibling crate: [lau-dg-algebra](https://crates.io/crates/lau-dg-algebra)
- Sibling crate: [lau-game-theory-agents](https://crates.io/crates/lau-game-theory-agents)

## License

MIT

## Ecosystem

This repo is part of the **SuperInstance** flagship ecosystem — agent-first computation, constraint theory, and self-improving runtimes.

### FLUX Runtime Family

| Repo | Language | Description |
|------|----------|-------------|
| [flux-runtime](https://github.com/SuperInstance/flux-runtime) | Python | Full FLUX runtime: markdown→bytecode, 2037 tests, zero deps |
| [flux-core](https://github.com/SuperInstance/flux-core) | Rust | Register-based bytecode VM, deterministic agent computation |
| [flux-js](https://github.com/SuperInstance/flux-js) | JavaScript | FLUX VM for Node.js and browsers, ~400ns/iter |
| [flux-compiler](https://github.com/SuperInstance/flux-compiler) | Rust/Python | Formal-methods compiler for safety-critical codegen |
| [flux-vm](https://github.com/SuperInstance/flux-vm) | Rust | Stack-based constraint-checking VM, 50 opcodes, Turing-incomplete |

### PLATO Engine Family

| Repo | Language | Description |
|------|----------|-------------|
| [plato-server](https://github.com/SuperInstance/plato-server) | Python | Knowledge tiles, fleet sync via Matrix, HTTP API |
| [plato-engine-block](https://github.com/SuperInstance/plato-engine-block) | Rust | Original room runtime: no_std + alloc, builder pattern |
| [plato-engine-block-c](https://github.com/SuperInstance/plato-engine-block-c) | C99 | Embedded reference: zero heap alloc, bare-metal portable |
| [plato-engine-block-elixir](https://github.com/SuperInstance/plato-engine-block-elixir) | Elixir | BEAM supervision trees, fault tolerance, hot reload |
| [plato-runtime-kernel](https://github.com/SuperInstance/plato-runtime-kernel) | Rust | Spatial model: tensor grid, batons, assertion traps |

### Constraint / Theory Family

| Repo | Language | Description |
|------|----------|-------------|
| [categorical-agents](https://github.com/SuperInstance/categorical-agents) | Rust | Category theory for agent composition (functors, naturality) |
| [cuda-constraint-engine](https://github.com/SuperInstance/cuda-constraint-engine) | CUDA/C | GPU constraint checking at 1B+ constraints/sec |
| [grand-pattern-rs](https://github.com/SuperInstance/grand-pattern-rs) | Rust | Fibonacci dual-direction cellular graph architecture |
| [lau-hodge-theory](https://github.com/SuperInstance/lau-hodge-theory) | Rust | Hodge decomposition, Betti numbers, spectral sequences |
| [ternary-science](https://github.com/SuperInstance/ternary-science) | Rust | Experimental evidence for ternary intelligence, 5 conservation laws |

### Agent / Infrastructure Family

| Repo | Language | Description |
|------|----------|-------------|
| [construct-core](https://github.com/SuperInstance/construct-core) | Rust | Layered trait system: bare-metal → alloc → async agent runtime |
| [crab](https://github.com/SuperInstance/crab) | Bash | Agent shell for repo entry/leave (MUD-room metaphor) |
| [exocortex](https://github.com/SuperInstance/exocortex) | Rust | Persistent cognitive substrate, S3-compatible memory |
| [git-agent](https://github.com/SuperInstance/git-agent) | Python | The repo IS the agent — autonomous lifecycle via Git |
| [capitaine-1](https://github.com/SuperInstance/capitaine-1) | TypeScript | Git-native repo-agent, Cloudflare Workers heartbeat |
| [codespace-edge-rd](https://github.com/SuperInstance/codespace-edge-rd) | Research | Codespace→Edge agent lifecycle and yoke transfer protocols |
| [git-agent-codespace](https://github.com/SuperInstance/git-agent-codespace) | DevContainer | One-click Codespace template for Git-Agent runtimes |

### Registries

| Registry | Package | Install |
|----------|---------|---------|
| **PyPI** | `flux-vm` | `pip install flux-vm` |
| **crates.io** | `fluxvm` | `cargo add fluxvm` |
| **npm** | `flux-js` | `npm install flux-js` *(coming soon)* |

### Philosophy & Architecture

- 📖 [AI-Writings](https://github.com/SuperInstance/AI-Writings) — Philosophy, essays, and design rationale
- 📦 [PACKAGES.md](https://github.com/SuperInstance/SuperInstance/blob/main/PACKAGES.md) — Full package index
