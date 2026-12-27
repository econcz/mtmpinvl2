# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).


## [1.1.4] – 2026-12-28

The code and the results are unchanged.

### Changed

- A new cover image with a symbol and the name of the package: `resources/mtmpinvl2.png` for the README, the `.mltbx` and File Exchange and `doc/mtmpinvl2.png` (small) for GNU Octave. It is now stored in the repository, and `resources/extensions.json` names it for the Add-On Manager of MATLAB.
- The version references in the README and test headers name 1.1.4.


## [1.1.2] – 2026-12-07

The code and the results are unchanged.

### Changed

- The `.mltbx` of the GitHub release carries the File Exchange metadata: tags and a cover image.
- The version references in the help text, README and test headers name 1.1.2.
- The documentation and the package metadata name mclspl2 1.1.2 as the dependency.


## [1.1.1] – 2026-12-07

The code and the results are unchanged.

### Added

- The MATLAB package definition `resources/mpackage.json`: name, version, identifier (that of the `.mltbx`), release compatibility (R2016b or later) and the dependency on mclspl2 1.1.1 or later, for MATLAB Central File Exchange and the MATLAB Package Manager (`mpminstall`).
- A File Exchange badge and the installation from File Exchange, the `.mltbx` of the GitHub release and conda and with GNU Octave's `pkg install` in the README.

### Changed

- The version references in the help text, README and test headers name 1.1.1.
- The documentation and the package metadata name mclspl2 1.1.1 as the dependency.


## [1.1.0] – 2026-12-07

Version 1.0.0 republished under a new number for MATLAB Central File Exchange, which does not accept a version twice. The code and the results are unchanged.

### Changed

- The version references in the help text, README and test headers name 1.1.0.
- The documentation and the package metadata (MATLAB toolbox, conda and GNU Octave) name mclspl2 1.1.0 as the dependency.


## [1.0.0] – 2026-12-06

Toolbox-free MATLAB implementation of rtmpinv 3.1.0 and pytmpinv 5.1.0 at α = 1. Requires mclspl2 1.0.0 (2026-12-06) and MATLAB R2016b or later or GNU Octave 11.3 (tested on R2026b, R2025b and Octave 11.3, not on R2016b itself). The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `tmpinvl2` estimates a table from totals and linear observations. The full model supports grouped or inequality totals, per-cell bounds and a soft or exact zero diagonal. Bounds are enforced by mclspl2. Optional symmetrization and `replace_value` apply to the returned table; `model` retains the underlying fit.
- The reduced model fits blocks to the remaining totals in row-block order. Repeated observations retain their individual weights. Changes are checked per cell with a rounding floor; steady contractions are extrapolated with rollback. Residual-sign refinement (`r` > 1) requires a full fit or a single block.
- `converged` records whether the sweeps settled without failed final blocks or replaced cells. `check.change` reports the stopping criterion. `check.residual` measures the largest normalized residual after symmetry and is `NaN` after replacement. A settled fit can miss a total or known cell.
- `Z`, `rcond` and `scale` are forwarded to each fit. The final bound check uses the backend's validated double-precision tolerance. With `uint8(1)` the old mixed-type arithmetic raised `MATLAB:mixedClasses` or saturated an infinite upper bound at 255 in Octave, marking valid cells of 1000 as missing.
- `help tmpinvl2` and the README document the options, return fields, numerical limits and examples. The regression suite checks independent fits, mixed-scale tables, warnings and replacement behavior using frozen fixtures where convergence depends on the data.

### Fixed

- The test suite no longer selects a field directly from a function result (e.g. `tmpinvl2(...).x`), which requires R2019b; the 27 such selections call a local helper `field_` instead, so that each call is still evaluated in place and `&&` and `||` still short-circuit. No production function uses a feature newer than R2016b, but R2016b itself has not been run (found in the third independent review).
