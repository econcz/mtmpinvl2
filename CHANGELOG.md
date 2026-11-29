# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] – 2026-11-28

The first release: the MATLAB implementation of pytmpinv 5.0.0 and rtmpinv 3.0.0 at α = 1 on mclspl2 1.0.0 (also GNU Octave, tested with 11.3), after Stata's tmpinvl2 2.0.0; the full version for every α is mtmpinv 1.0.0 (Stata's tmpinv). The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `tmpinvl2`: the full model (one AP (TM) fit of CLSP with the bounds on the cells enforced exactly) and the reduced model (block-coordinate sweeps), with known cells, inequality totals, grouped totals, a soft or exact zero diagonal, symmetry and `replace_value`.
- Test suite `tests/test_mtmpinvl2.m` (25 tests; references of pytmpinv 5.0.0).
