# mtmpinvl2 — Tabular Matrix Problems via Pseudoinverse Estimation for MATLAB (α = 1)

[![View mtmpinvl2 on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://www.mathworks.com/matlabcentral/fileexchange/185406-mtmpinvl2)

![mtmpinvl2: flows between rows and columns from their totals](resources/mtmpinvl2.png)

**Tabular Matrix Problems via Pseudoinverse Estimation (TMPinv)** is a two-step estimation method that reformulates structured table-based systems — such as allocation problems, transaction matrices and input–output tables — as structured least-squares problems. It is based on the [Convex Least Squares Programming (CLSP)](https://github.com/econcz/mclspl2 "Convex Least Squares Programming") framework.

TMPinv solves systems with row and column constraints, block structure and optionally reduced dimensionality in two steps:<br>
(1) it constructs a canonical constraint form and applies a pseudoinverse-based projection;<br>
(2) a convex-programming correction selects, among the equally well-fitting solutions, the one closest to the pseudoinverse estimate in the L2 norm (Ridge, i.e. α = 1, solved exactly without toolboxes).

Bounds on the cells (e.g. non-negativity, upper limits or fixed cells) are enforced exactly by CLSP; the totals and known values are fitted in least squares (see [How TMPinv Works](#how-tmpinv-works) and [Limitations](#limitations)). All calculations use double precision.

The method is described in [Bolotov (2025)](#bibliography). mtmpinvl2 1.1.4 implements the methodology of [rtmpinv 3.1.0](https://cran.r-project.org/package=rtmpinv) and [pytmpinv 5.1.0](https://github.com/econcz/pytmpinv) at α = 1 using [mclspl2 1.1.2](https://github.com/econcz/mclspl2). The corresponding Julia and Stata implementations are [TMPinv.jl](https://github.com/econcz/TMPinv.jl) and [Stata's tmpinvl2](https://github.com/econcz/stata-tmpinvl2).

The full version (every α, Optimization Toolbox) is [mtmpinv](https://github.com/econcz/mtmpinv). The [MATLAB-specific differences](#matlab-specific-differences) are listed below. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

## Contents

- [Installation](#installation)
- [How TMPinv Works](#how-tmpinv-works): [Problem Types](#problem-types), [The Canonical Form](#the-canonical-form), [The Estimator](#the-estimator), [Bounds](#bounds), [Step 2](#step-2), [Zero Diagonal and Symmetry](#zero-diagonal-and-symmetry), [Reduced (Block-Wise) Models](#reduced-block-wise-models), [`replace_value`](#replace_value)
- [Examples](#examples):
  [1. Input-Output-Type Table with x ≥ 0 and Known Cells](#1-quick-example-an-input-output-type-table-with-x--0-and-known-cells),
  [2. Lower, Upper and Cell-Specific Bounds](#2-lower-upper-and-cell-specific-bounds),
  [3. A Zero Diagonal: Soft Rows vs. Exact Zeros](#3-a-zero-diagonal-soft-rows-vs-exact-zeros),
  [4. Inconsistent Totals: ρ, Residual and Status (α = 1)](#4-inconsistent-totals-ρ-residual-and-status-α--1),
  [5. Reduced (Block-Wise) Models](#5-reduced-block-wise-models),
  [6. Reading the Results and Diagnostics](#6-reading-the-results-and-diagnostics),
  [7. `'replace_value'` and `replaced`](#7-replace_value-and-replaced)
- [User Reference](#user-reference): [TMPinv Options](#tmpinv-options), [CLSP Options](#clsp-options), [Value](#value), [Errors and Warnings](#errors-and-warnings)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [MATLAB-Specific Differences](#matlab-specific-differences)
- [What's New in 1.1.4](#whats-new-in-114)
- [Citing](#citing)
- [Acknowledgments](#acknowledgments) · [Bibliography](#bibliography) · [License](#license)

## Installation

In MATLAB, install mtmpinvl2 from [File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/185406-mtmpinvl2) (Add-Ons › Get Add-Ons) or by opening `mtmpinvl2.mltbx` from the [latest release](https://github.com/econcz/mtmpinvl2/releases/latest); either way, mclspl2 is installed as well. The conda channel ilyabolotov has the package `matlab-mtmpinvl2` (`conda install -c ilyabolotov matlab-mtmpinvl2`), with its dependencies. In GNU Octave, run `pkg install https://github.com/econcz/mclspl2/releases/download/v1.1.4/mclspl2-1.1.4.tar.gz`, then `pkg install https://github.com/econcz/mtmpinvl2/releases/download/v1.1.4/mtmpinvl2-1.1.4.tar.gz` and `pkg load mtmpinvl2`.

To use a copy of the source instead, add the folders to the path:

```matlab
addpath('path/to/mclspl2')
addpath('path/to/mtmpinvl2')
```

Use MATLAB R2016b or later (no toolboxes) or GNU Octave 11.3; the release was tested on MATLAB R2026b and R2025b and on GNU Octave 11.3, not on R2016b itself. Add both folders to the path. Use mclspl2 1.1.2 for its componentwise tolerances and Ridge polish. Run `help tmpinvl2` for the function reference.

## How TMPinv Works

### In Plain Terms

A tabular matrix problem asks for the cells of a table X ∈ ℝ^{m×p} when only some aggregate information is known: the row totals, the column totals and, possibly, some cells. The problem is usually underdetermined (there are more cells than totals) and, if the totals come from different sources, inconsistent (the row totals and the column totals do not add up to the same grand total).

`tmpinvl2` writes the problem as an allocation problem (AP (TM)) of CLSP, `clspl2('problem', 'ap', ...)`, and returns the estimated table together with the fitted CLSP model(s). CLSP solves it in two steps:

1. **Step 1** computes the minimum-norm least-squares solution with a pseudoinverse. If `bounds` on the cells are set, the bounded least-squares problem is solved instead (bounded-variable least squares, an active-set method that moves cells to and from their bounds; see [Bounds](#bounds)).
2. **Step 2** keeps the fitted vector of Step 1 fixed and chooses the feasible solution closest to the unbounded Step 1 estimate in the Ridge (L2) sense ([Step 2](#step-2)). With the default options this gives the minimum-norm bounded least-squares solution. With slacks the norm includes the slacks; with column scaling it is measured in scaled coordinates.

The totals and the known values are fitted in least squares; only the bounds are exact ([The Estimator](#the-estimator)).

### Problem Types

TMPinv covers the following variants of the problem, which can be combined:

- **Row and column totals** (`b_row`, `b_col`): the sums of the rows and of the columns of X, both required (at least 2 entries each).
- **Grouped totals** (`i`, `j`): each entry of `b_row` is the sum of `i` consecutive rows, each entry of `b_col` the sum of `j` consecutive columns, so that m = `numel(b_row)`·`i` and p = `numel(b_col)`·`j`.
- **Known values** (`M`, `b_val`): model rows on the cells (least-squares rows), typically the selection of known cells (rows of an identity matrix) with their values in `b_val`.
- **Inequality totals** (`S`): a total can be a "≤" or "≥" condition instead of an equality (a diagonal sign matrix, signed slacks).
- **Bounds** (`bounds`): lower and/or upper bounds on all cells or on each cell, e.g. non-negativity `[0 Inf]`; lo = hi fixes a cell.
- **Zero diagonal** (`zero_diagonal`) and **symmetry** (`symmetric`): see [Zero Diagonal and Symmetry](#zero-diagonal-and-symmetry).
- **Reduced (block-wise) models** (`reduced`): a large table is estimated by repeated sweeps over smaller problems on contiguous blocks ([Reduced Models](#reduced-block-wise-models)).

### The Canonical Form

```text
A z = b,      A = [ C  S ]      z = [ x ]      b = [ b_row ]
                  [ M  0 ]          [ y ]          [ b_col ]
                                                   [ b_val ]
```

- x ∈ ℝ^{m·p} is X stored row by row (`x(k)` is the cell (floor((k − 1)/p) + 1, mod(k − 1, p) + 1)), returned as the m × p matrix `result.x`; the columns of `M` and the rows of `bounds` refer to this row-major order (`reshape(X', [], 1)`), not to MATLAB's column-major `X(:)`;
- `C` are the constraint rows built by CLSP from m, p, `i` and `j`: `numel(b_row)` row-sum rows followed by `numel(b_col)` column-sum rows;
- `S` (optional) holds the slack coefficients for the totals: +1 in row k makes total k a "≤" condition and −1 a "≥" condition with nonnegative slacks (`'slack_sign', true`, the default when `S` has columns);
- `M` are the model rows with right-hand side `b_val`, e.g. the known cells; with `'zero_diagonal', true`, the rows x_kk = 0 are added to `M` (and the zeros to `b`) by CLSP;
- the bounds lb ≤ x ≤ ub are not rows of `A`: they are constraints of both steps.

The fitted CLSP model is `result.model` (a cell array of models in the reduced model): `model.A` and `model.b` are the canonical system above, and `model.status`, `model.rho` and `model.residual` report the outcome of the fit ([Example 6](#6-reading-the-results-and-diagnostics), [Value](#value)).

### The Estimator

CLSP solves the canonical system in the two steps of [In Plain Terms](#in-plain-terms). The properties that matter most in practice:

- **Soft rows, exact bounds.** The totals and the known values are *least-squares rows*. If they are consistent and compatible with the bounds, they are reproduced up to rounding (unless the cutoff `rcond` discards a direction needed to reproduce them, see the next item); otherwise, they are traded off against each other. Only the `bounds` (and the signs of the slacks of `S`) are enforced exactly; a hard-constraint mode is not implemented in CLSP.
- **ρ and `residual`.** ρ (`model.rho`) is the smallest residual norm of the *retained* system under the bounds, i.e. after the singular-value cutoff `rcond`; ρ = 0 means feasibility within this numerical rank, not that the rows hold exactly. `model.residual` = ‖`b` − `A`z‖₂ is the residual norm of the returned estimate on the original rows of `A`; it equals ρ (up to solver accuracy) unless singular values were discarded.
- **Cutoff.** `'rcond'` is passed to `clspl2`. The default relative singular-value cutoff is sqrt(max(number of nonzero rows, number of columns)·eps) for the projected design. `'cond_tolerance'` affects only the reported condition numbers.
- **Working set.** `model.fixed` reports the final working set of Step 1, i.e. the cells that the active-set method fixed at a bound; it is not the set of cells at a bound.

For the mathematical details of both steps, including the numerical-rank policy (`rcond`) and the verification of Step 2, see the [mclspl2 documentation](https://github.com/econcz/mclspl2 "Convex Least Squares Programming").

#### Bounds

`bounds` are passed to CLSP and enforced exactly in both steps:

- in Step 1 by bounded-variable least squares (BVLS: the Lawson–Hanson active-set method in the bounded form of Stark and Parker). CLSP verifies the Karush–Kuhn–Tucker (KKT) conditions in each variable's own rows. A failed verification, a failing cycle or the iteration limit triggers a continuation with Bland's rule for at most 10·n passes. A successful continuation reports *'bvls fallback'*; otherwise CLSP keeps its last feasible point (*'not converged: \<reason\>'*);
- in Step 2 as constraints of the convex program, whose solution is verified and clipped to the bounds.

An out-of-bound cell can therefore not occur in the CLSP estimate. A single pair `[lo hi]` applies to all cells, an (m·p) × 2 matrix to each cell; `NaN` and ±`Inf` denote an unbounded side.

If the totals and known values cannot be met within the bounds, the bounds are kept, and the totals are fitted in least squares: `model.rho` > 0 is then the smallest residual attainable under the bounds (Example 2).

In versions before pytmpinv 5.0.0 and rtmpinv 3.0.0, bounds were handled by a heuristic: the cells within their bounds were frozen as known values (rows of `M`), the model was re-estimated and the cells that remained out of bounds were replaced by `replace_value` (`NaN` by default). This heuristic was removed in pytmpinv 5.0.0.

#### Step 2

With `'final', true` (the default), let w* = Aₖ·zhat be the fitted vector of the bounded Step 1 problem. Aₖ is the retained design after applying the relative cutoff `rcond`. CLSP reports ρ = ‖`b` − w*‖₂ (`model.rho`) and solves

```text
z* = argmin ‖z − zhat0‖₂²   subject to   A_k z = w*,   lb ≤ x ≤ ub
```

where zhat0 is the unbounded Step 1 estimate (`model.zhat0`), the anchor of Step 2.

- **α = 1 only.** mclspl2 solves the Ridge problem with a dual Newton method and an active-set polish. It verifies the result before returning it as *'optimal'*. `'alpha'` must be empty or 1 (else an `mclspl2:input` error); for the Lasso or the Elastic Net, use [mtmpinv](https://github.com/econcz/mtmpinv).
- **Active bounds.** Without bounds (and without signed slacks), Step 2 returns the Step 1 estimate.

*'optimal'* in `status.final` means that Step 2 was solved and verified, not that the totals are met: an inconsistent table is *'optimal'* with ρ > 0 ([Example 4](#4-inconsistent-totals-ρ-residual-and-status-α--1)).

### Zero Diagonal and Symmetry

- **`'zero_diagonal', true`** adds the soft model rows x_kk = 0, k = 1, …, min(m, p), which CLSP fits in least squares like the totals: if the totals cannot be met with a zero diagonal, the diagonal cells become nonzero. A known value of a diagonal cell in `M` is kept together with its row x_kk = 0, so both are traded off (e.g. 2 × 2 totals of 2 and x₁₁ = 3 give x₁₁ = 1.2).
- **`'zero_diagonal', 'exact'`** instead sets the bounds of the diagonal cells to `[0 0]`, which makes them exactly zero; the misfit, if any, is then carried by the totals ([Example 3](#3-a-zero-diagonal-soft-rows-vs-exact-zeros)). The bounds of the diagonal cells must admit 0.

- **`'symmetric', true`** returns the symmetric table 0.5·(x + xᵀ) and requires m = p. The symmetrization is applied to `result.x` only (not to `result.model`) and after the fit:
  - the totals of a symmetric table are reproduced if `b_row` = `b_col`;
  - the bounds are preserved if they are symmetric (the bounds of the cells (k, l) and (l, k) are equal);
  - a known cell is preserved if its mirror cell is known with the same value.

For symmetry in the model itself, add symmetry rows x_kl − x_lk = 0 to `M` (with zeros in `b_val`) in a full-model solve.

### Reduced (Block-Wise) Models

With `'reduced', [r c]`, the table is split into contiguous blocks of at most (r − 1) × (c − 1) cells, and the full problem is solved by block-coordinate (Gauss–Seidel) sweeps: in each sweep, every block is fitted in turn by CLSP as an AP (TM) problem with the other blocks fixed at their current values:

- the row (column) totals of a block are the entries of `b_row` (`b_col`) minus the current sums of the other blocks' cells in these rows (columns), so that the blocks are linked through the totals of the full table;
- the known values, the `bounds` and an exact zero diagonal are mapped to the blocks, and the options of `clspl2` are passed to every block fit. `M` must consist of rows of the identity matrix. Repeated rows on the same cell (e.g. a known diagonal cell and x_kk = 0) are passed to the block of the cell as separate rows with their own values, as in the full model, and their mean is used only for the start; with `'zero_diagonal', true`, the zero diagonal is added as known zeros;
- the sweeps start from the minimum-norm table of the totals with the observed cells inserted (the mean for repeated observations). Clip this start to the bounds;
- `S` is ignored (with a warning), and grouped totals (`i`, `j` > 1) are not supported.

**When to stop.** A unit cell next to a cell of 10⁸ should not be judged against the larger cell's tolerance. For each cell, take the smallest equation scale `|target| + sum(abs(cells))` among its row, column and known values. Let `s` be the larger of that scale and the cell's magnitude. Its tolerance is `tolerance*s + 30*eps*max(norm(b), max(abs(x(:))))`, where `b` contains all totals and observed values. Divide each cell's change by its tolerance and take the maximum.

When three successive steps contract steadily by a factor q (0.5 ≤ q < 1), multiply this maximum by max(1, q/(1 − q)) to account for the estimated distance still to go. The algorithm can extrapolate along the last step by q/(1 − q), clipping to the bounds. A jump is undone if the next sweep moves more than the preceding sweep. A sweep immediately after a jump cannot declare convergence. The resulting stopping criterion is `result.check.change` (≤ 1: settled). At `sweep_limit` (default 100) an unsettled table is returned with a warning.

**Did the returned table meet the equations?** Each total and known cell is checked against sqrt(`tolerance`) times its equation scale plus four times the sum of its cells' tolerances. `result.check.residual` is the largest absolute residual in these units (≤ 1: all met). A settled table can still miss a known value. If the two grand totals agree within the smallest tolerance of a total, an unmet equation triggers a warning before symmetrization. If the grand totals disagree, the residual is reported without that warning. The check is recomputed after symmetry and becomes `NaN` if a cell is replaced.

**What the sweeps converge to.**

- **Condition.** With `r` = 1, and if every block keeps the nonzero singular directions needed for its least-squares update (as the default cutoff does, which removes only numerically negligible singular values), each block fit minimizes the full least-squares objective (totals and known values) over the cells of the block.
- **Limit.** The sweeps are then block coordinate descent on a convex problem and converge toward a least-squares fit of the full problem, which reproduces consistent totals within the bounds ([Example 5](#5-reduced-block-wise-models)); the returned table is the last sweep, i.e. this fit up to the stopping rule.
- **Not the minimum-norm fit.** If the full problem has several least-squares solutions (the usual case), the sweeps reach one of them, not necessarily the minimum-norm (Step 2) solution of the full model.
- **Blockwise cutoff.** The cutoff `rcond` is applied to each block fit separately, relative to the largest singular value of the block, so that the sweeps fit the retained systems of the blocks, not the retained system of the full model, and the result depends on the partition.

**Residual-sign refinement.** With one block and the same cell observations and backend options, the reduced model reproduces a full model without `S` for every `r`. With more than one block, `r` > 1 raises an input error.

The reason: every block fit would build its residual slacks `Q` from the residuals of its own model rows, given the current values of the other blocks, so that the objective would change between the block updates and the sweeps would not minimize a common objective. A 4 × 4 table with unit totals, a known unit diagonal and x ≥ 0, whose only solution is the identity, gave 0.625 on the diagonal with every block *'optimal'*.

**Cost and number of sweeps.** A sweep costs one CLSP fit per block, i.e. an SVD of a (r − 1 + c − 1 + k_block) × (r − 1)(c − 1) matrix instead of one of the full (m + p + k) × m·p matrix.

The number of sweeps (`result.sweeps`) depends on the problem. The cell tolerances scale with the data, so changing units generally has little effect on the count. `result.model` holds the block fits of the last sweep.

**Symmetry.** `'symmetric', true` averages the table after the sweeps with its transpose: for a symmetric problem (`b_row` = `b_col`, symmetric known values and bounds), the average is again a least-squares fit, but, like the sweeps, not necessarily the one of the full model.

### `replace_value`

Since the bounds are enforced by CLSP, `replace_value` no longer replaces out-of-bound values of the fit. It applies only to

- the cells of a (full or block) model whose bounded Step 1 did not converge (in the reduced model, a block fit of the last sweep), i.e. `model.status.step1` starts with *'not converged'* (the active-set method failed, and CLSP kept the last feasible point, which is not a verified least-squares solution), and
- the cells that violate their bounds by more than `tolerance` after the symmetrization (`'symmetric', true` with asymmetric bounds, Example 7), together with their mirror cells (so that the table stays symmetric).

The default `NaN` marks these cells as missing; `[]` keeps the estimate and leaves the mask false. `result.replaced` marks cells actually replaced. `result.model` keeps the original CLSP estimate.

## Examples

Each example is self-contained. Output is from MATLAB R2026b on macOS arm64 with mtmpinvl2 1.1.2 and mclspl2 1.1.2. The examples also ran on MATLAB R2025b and GNU Octave 11.3. Octave's seeded random draws can differ.

### 1. Quick Example: an Input-Output-Type Table with x ≥ 0 and Known Cells

```matlab
% AP (TM), based on a symmetric input-output-type table with known cell pairs
% and x >= 0

rng(123456789);

% sample (dataset)
m = 8; p = 8;                                       % matrix dimensions (m x p)
X_true = abs(randn(m, p));                          % non-negative X_true
X_true(rand(m, p) < 0.4) = 0;                       % empty cells
X_true = (X_true + X_true') / 2;                    % symmetric X_true
% cells (0-based, row by row), 15% of total
k      = randperm(m * p, round(0.15 * m * p)) - 1;
% with their mirror cells
idx    = unique([k, mod(k, p) * p + floor(k / p)]) + 1;

% model
E      = eye(m * p);
M      = E(idx, :);                                 % rows of the unit matrix
b_row  = sum(X_true, 2);                            % row sums (length m)
b_col  = sum(X_true, 1)';                           % column sums (length p)
xt     = reshape(X_true', [], 1);                   % the cells, row by row
b_val  = xt(idx);
% unique, minimum-norm (alpha = 1)
result = tmpinvl2('M', M, 'b_row', b_row, 'b_col', b_col, 'b_val', b_val, ...
                  'bounds', [0 Inf], ...            % x >= 0, enforced exactly
                  'symmetric', true);
% the same model without bounds
x_free = tmpinvl2('M', M, 'b_row', b_row, 'b_col', b_col, 'b_val', b_val, ...
                  'symmetric', true).x;

% results
disp('true X:'); fprintf([repmat(' %7.4f', 1, p) '\n'], X_true')
disp('X_hat:');  fprintf([repmat(' %7.4f', 1, p) '\n'], result.x')
xh     = reshape(result.x', [], 1);
fprintf('min(X_hat)             : %g\n', min(result.x(:)));
fprintf('min(X_hat), unbounded  : %.4f\n', min(x_free(:)));
fprintf('max |row sums - b_row| : %.2e\n', max(abs(sum(result.x, 2) - b_row)));
fprintf('max |col sums - b_col| : %.2e\n', max(abs(sum(result.x, 1)' - b_col)));
fprintf('max |known - b_val|    : %.2e\n', max(abs(xh(idx) - b_val)));
st     = result.model.status;
fprintf('status: %s / %s / %s\n', st.step1, st.final, st.solver);
fprintf('rho = %.2e, residual = %.2e, replaced = %d\n', ...
        result.model.rho, result.model.residual, nnz(result.replaced));
fprintf('R2_user_defined: %.4f\n', ...
        1 - sum((xt - xh) .^ 2) / sum((xt - mean(xt)) .^ 2));
```

Output:

```text
true X:
  0.2265  0.2549  0.0000  1.0429  0.7825  0.3359  0.9947  0.1105
  0.2549  0.0000  0.3696  0.2726  1.0613  0.7310  0.0000  1.1323
  0.0000  0.3696  0.0000  0.9216  0.0000  0.8393  0.2801  0.0000
  1.0429  0.2726  0.9216  0.7440  0.1143  0.2728  0.2686  0.5073
  0.7825  1.0613  0.0000  0.1143  0.1472  0.6253  0.7156  0.4758
  0.3359  0.7310  0.8393  0.2728  0.6253  0.0000  0.0566  0.6496
  0.9947  0.0000  0.2801  0.2686  0.7156  0.0566  0.3887  0.9172
  0.1105  1.1323  0.0000  0.5073  0.4758  0.6496  0.9172  0.0000
X_hat:
  0.4730  0.3255  0.2265  0.5261  0.7825  0.3921  0.5371  0.4851
  0.3255  0.1780  0.3696  0.3786  0.3172  0.7310  0.3896  1.1323
  0.2265  0.3696  0.0000  0.9216  0.2182  0.1455  0.2906  0.2386
  0.5261  0.3786  0.9216  0.5791  0.5178  0.4451  0.2686  0.5073
  0.7825  0.3172  0.2182  0.5178  0.4564  0.6253  0.5288  0.4758
  0.3921  0.7310  0.1455  0.4451  0.6253  0.3111  0.4562  0.4042
  0.5371  0.3896  0.2906  0.2686  0.5288  0.4562  0.6012  0.5493
  0.4851  1.1323  0.2386  0.5073  0.4758  0.4042  0.5493  0.0000
min(X_hat)             : 0
min(X_hat), unbounded  : -0.0138
max |row sums - b_row| : 2.22e-15
max |col sums - b_col| : 2.22e-15
max |known - b_val|    : 2.00e-15
status: converged / optimal / dual Newton (MATLAB)
rho = 8.81e-15, residual = 2.16e-14, replaced = 0
R2_user_defined: 0.3642
```

Without bounds, the minimum-norm estimate contains negative cells. With `'bounds'`, `[0 Inf]`, the estimate is non-negative exactly, and the totals and the known cells (chosen in mirror pairs, so that they are consistent with the symmetry) are met up to rounding.

### 2. Lower, Upper and Cell-Specific Bounds

```matlab
% AP (TM) 3 x 3 with known row and column sums: lower, upper and
% cell-specific bounds

b_row  = [1; 10; 10];                               % row sums
b_col  = [1; 10; 10];                               % column sums
lohi   = repmat([0 Inf], 9, 1);                     % x >= 0 for all cells,
lohi(5, :) = [0 4.5];                               % x_22 <= 4.5,
lohi(9, :) = [5 5];                                 % x_33 = 5 (a fixed cell)
cases  = {'unbounded       ', [];
          'bounds = [0 Inf]', [0 Inf];
          'cell-specific   ', lohi;
          'bounds = [0 4.6]', [0 4.6]};             % infeasible with the totals
for k = 1:size(cases, 1)
    result = tmpinvl2('b_row', b_row, 'b_col', b_col, 'bounds', cases{k, 2});
    model  = result.model;
    fprintf('%s: step1 = %s, rho = %.4f, residual = %.4f\n', cases{k, 1}, ...
            model.status.step1, model.rho, model.residual);
    disp(round(result.x * 1e4) / 1e4)
    fprintf('  row sums: %s column sums: %s\n', ...
            mat2str(round(sum(result.x, 2)' * 1e4) / 1e4), ...
            mat2str(round(sum(result.x, 1) * 1e4) / 1e4));
end
```

Output:

```text
unbounded       : step1 = converged, rho = 0.0000, residual = 0.0000
   -1.6667    1.3333    1.3333
    1.3333    4.3333    4.3333
    1.3333    4.3333    4.3333

  row sums: [1 10 10] column sums: [1 10 10]
bounds = [0 Inf]: step1 = converged, rho = 0.0000, residual = 0.0000
         0    0.5000    0.5000
    0.5000    4.7500    4.7500
    0.5000    4.7500    4.7500

  row sums: [1 10 10] column sums: [1 10 10]
cell-specific   : step1 = converged, rho = 0.0000, residual = 0.0000
         0    0.7500    0.2500
    0.7500    4.5000    4.7500
    0.2500    4.7500    5.0000

  row sums: [1 10 10] column sums: [1 10 10]
bounds = [0 4.6]: step1 = converged, rho = 0.4899, residual = 0.4899
         0    0.6000    0.6000
    0.6000    4.6000    4.6000
    0.6000    4.6000    4.6000

  row sums: [1.2 9.8 9.8] column sums: [1.2 9.8 9.8]
```

The unbounded minimum-norm estimate has a negative cell. With x ≥ 0, the cell x_11 is fixed at 0 and the other cells are re-estimated, so that the totals are met exactly; the cell-specific bounds (x_22 ≤ 4.5, x_33 = 5) hold exactly as well. The bounds [0 4.6] are infeasible with the totals, so the totals are fitted in least squares (ρ = 0.4899).

### 3. A Zero Diagonal: Soft Rows vs. Exact Zeros

```matlab
% AP (TM) 3 x 3 with x >= 0: a zero diagonal as soft model rows vs. exact
% zeros via bounds

b_row  = [10; 1; 1];                                % row sums
b_col  = [10; 1; 1];                                % column sums
for zd = {true, 'exact'}
    result = tmpinvl2('b_row', b_row, 'b_col', b_col, 'bounds', [0 Inf], ...
                      'zero_diagonal', zd{1});
    if ischar(zd{1}), lbl = ['''' zd{1} '''']; else, lbl = mat2str(zd{1}); end
    fprintf('zero_diagonal = %s: rho = %.4f\n', lbl, result.model.rho);
    disp(round(result.x * 1e4) / 1e4)
    fprintf('  row sums: %s column sums: %s\n', ...
            mat2str(round(sum(result.x, 2)' * 1e4) / 1e4), ...
            mat2str(round(sum(result.x, 1) * 1e4) / 1e4));
end

% AP (TM) 5 x 5 trade matrix with a zero diagonal and feasible totals
rng(42);
X_true = 2 * rand(5, 5) .* (1 - eye(5));            % zero diagonal
result = tmpinvl2('b_row', sum(X_true, 2), 'b_col', sum(X_true, 1)', ...
                  'bounds', [0 Inf], 'zero_diagonal', 'exact');
fprintf('5 x 5, zero_diagonal = ''exact'': diagonal = %s residual = %.1e\n', ...
        mat2str(diag(result.x)'), result.model.residual);
```

Output:

```text
zero_diagonal = true: rho = 5.0596
    3.2000    2.6000    2.6000
    2.6000         0         0
    2.6000         0         0

  row sums: [8.4 2.6 2.6] column sums: [8.4 2.6 2.6]
zero_diagonal = 'exact': rho = 6.5320
         0    3.6667    3.6667
    3.6667         0         0
    3.6667         0         0

  row sums: [7.3333 3.6667 3.6667] column sums: [7.3333 3.6667 3.6667]
5 x 5, zero_diagonal = 'exact': diagonal = [0 0 0 0 0] residual = 3.3e-15
```

Non-negative cells cannot meet these totals with a zero diagonal. `'zero_diagonal'`, `true` adds the rows x_kk = 0 as least-squares rows (the diagonal is fitted, here x_11 = 3.2), while `'exact'` fixes x_kk = 0 by bounds and fits the totals alone (a larger ρ). For feasible totals (the 5 × 5 table), the exact zero diagonal comes with a residual at the rounding level.

### 4. Inconsistent Totals: ρ, Residual and Status (α = 1)

```matlab
% AP (TM) 3 x 3 with inconsistent totals (row sums: 21, column sums: 22)

b_row  = [1; 10; 10];                               % row sums
b_col  = [1; 10; 11];                               % column sums
cases  = {[]; [0 Inf]};                             % bounds (alpha = 1)
for k = 1:size(cases, 1)
    result = tmpinvl2('b_row', b_row, 'b_col', b_col, 'bounds', cases{k});
    model  = result.model;
    fprintf('bounds = %s: step1 = %s, final = %s, solver = %s\n', ...
            mat2str(cases{k}), model.status.step1, ...
            model.status.final, model.status.solver);
    fprintf('  rho = %.4f, residual = %.4f, nrmse = %.4f\n', ...
            model.rho, model.residual, model.nrmse);
    disp(round(result.x * 1e4) / 1e4)
    fprintf('  row sums: %s column sums: %s\n', ...
            mat2str(round(sum(result.x, 2)' * 1e4) / 1e4), ...
            mat2str(round(sum(result.x, 1) * 1e4) / 1e4));
end
```

Output:

```text
bounds = []: step1 = converged, final = optimal, solver = none (anchor feasible)
  rho = 0.4082, residual = 0.4082, nrmse = 0.0381
   -1.7222    1.2778    1.6111
    1.2778    4.2778    4.6111
    1.2778    4.2778    4.6111

  row sums: [1.1667 10.1667 10.1667] column sums: [0.8333 9.8333 10.8333]
bounds = [0 Inf]: step1 = converged, final = optimal, solver = dual Newton (MATLAB)
  rho = 0.4082, residual = 0.4082, nrmse = 0.0381
         0    0.4167    0.7500
    0.4167    4.7083    5.0417
    0.4167    4.7083    5.0417

  row sums: [1.1667 10.1667 10.1667] column sums: [0.8333 9.8333 10.8333]
```

The row totals (21) and column totals (22) cannot both be met, so they are fitted in least squares: ρ = 0.4082 is the smallest attainable residual, with or without x ≥ 0. At α = 1, Step 2 returns the minimum-norm table among the fitted ones (the same tables as mtmpinv and pytmpinv at α = 1); other α are available in mtmpinv.

### 5. Reduced (Block-Wise) Models

```matlab
% AP (TM), based on a 40 x 40 trade matrix with a zero diagonal and 20% of
% known values, estimated as reduced models of [20 20], i.e. 3 x 3 blocks of
% at most 19 x 19 cells

rng(123456789);

% sample (dataset)
m = 40; p = 40;                                     % matrix dimensions (m x p)
% non-negative, zero diagonal
X_true = abs(randn(m, p)) .* (1 - eye(m, p));
% cells (row by row), 20% of total
idx    = randperm(m * p, round(0.2 * m * p));

% model
E      = eye(m * p);
M      = E(idx, :);                                 % rows of the unit matrix
b_row  = sum(X_true, 2);                            % row sums (length m)
b_col  = sum(X_true, 1)';                           % column sums (length p)
xt     = reshape(X_true', [], 1);                   % the cells, row by row
b_val  = xt(idx);
result = tmpinvl2('M', M, 'b_row', b_row, 'b_col', b_col, 'b_val', b_val, ...
                  'bounds', [0 Inf], ...            % x >= 0
                  'zero_diagonal', 'exact', ...     % x_kk = 0 via bounds
                  'reduced', [20 20]);              % reduced models of [20 20]

% results
shapes = unique(cellfun(@(mo) mat2str(size(mo.x)), result.model, ...
                        'UniformOutput', false));
step1  = unique(cellfun(@(mo) mo.status.step1, result.model, ...
                        'UniformOutput', false));
final  = unique(cellfun(@(mo) mo.status.final, result.model, ...
                        'UniformOutput', false));
fprintf('blocks: %d shapes: %s\n', numel(result.model), strjoin(shapes, ' '));
fprintf('sweeps: %d\n', result.sweeps);
fprintf('converged: %d  change: %.2g  residual check: %.2g\n', ...
        result.converged, result.check.change, result.check.residual);
fprintf('step1 : %s final: %s\n', strjoin(step1, ', '), strjoin(final, ', '));
fprintf('min(X_hat) = %g  max |diag(X_hat)| = %g\n', min(result.x(:)), ...
        max(abs(diag(result.x))));
xh     = reshape(result.x', [], 1);
fprintf('max |known - b_val|: %.1e\n', max(abs(xh(idx) - b_val)));
fprintf('max relative error of the totals: %.1e\n', ...
        max([abs(sum(result.x, 2) ./ b_row - 1); ...
             abs(sum(result.x, 1)' ./ b_col - 1)]));
ss_tot = sum((xt - mean(xt)) .^ 2);
fprintf('R2_user_defined: %.4f\n', 1 - sum((xt - xh) .^ 2) / ss_tot);
% the full model
full   = tmpinvl2('M', M, 'b_row', b_row, 'b_col', b_col, 'b_val', b_val, ...
                  'bounds', [0 Inf], 'zero_diagonal', 'exact');
xf     = reshape(full.x', [], 1);
fprintf(['full model: R2_user_defined = %.4f, max |X_hat - X_full| = %.4f, ' ...
         '||X_hat|| / ||X_full|| = %.4f\n'], ...
        1 - sum((xt - xf) .^ 2) / ss_tot, ...
        max(abs(result.x(:) - full.x(:))), ...
        norm(result.x, 'fro') / norm(full.x, 'fro'));
```

Output:

```text
blocks: 9 shapes: [19 19] [19 2] [2 19] [2 2]
sweeps: 13
converged: 1  change: 0.034  residual check: 4.1e-06
step1 : converged final: optimal
min(X_hat) = 0  max |diag(X_hat)| = 0
max |known - b_val|: 5.2e-11
max relative error of the totals: 1.6e-12
R2_user_defined: 0.2492
full model: R2_user_defined = 0.2613, max |X_hat - X_full| = 0.3098, ||X_hat|| / ||X_full|| = 1.0030
```

The 40 × 40 table is estimated as 9 blocks (19 + 19 + 2 rows and columns) by block-coordinate (Gauss–Seidel) sweeps. The bounds (x ≥ 0 and the exact zero diagonal) hold, and the totals and the known values are reproduced up to the sweep tolerance; the reduced solution is close to, but not equal to, that of the full model.

### 6. Reading the Results and Diagnostics

```matlab
% AP (TM) 5 x 5 with x >= 0 and 6 noisy known values (an inconsistent
% system), followed by the results

rng(10);

% sample (dataset)
m = 5; p = 5;                                       % matrix dimensions (m x p)
X_true = 3 * rand(m, p);
X_true(rand(m, p) < 0.3) = 0;                       % empty cells
idx    = randperm(m * p, 6);                        % known cells (row by row)
xt     = reshape(X_true', [], 1);

% model
E      = eye(m * p);
result = tmpinvl2('M', E(idx, :), 'b_val', xt(idx) + 0.3 * randn(6, 1), ...
                  'b_row', sum(X_true, 2), 'b_col', sum(X_true, 1)', ...
                  'bounds', [0 Inf]);
model  = result.model;                              % the CLSP model

% results
disp('X_hat:'); disp(round(result.x * 1e4) / 1e4)
fprintf('rho = %.4f, residual = %.4f, rank = %d of %d\n', ...
        model.rho, model.residual, model.rank, size(model.A, 2));
for key = {'step1', 'rho', 'final', 'solver', 'retry', 'polish', ...
           'kkt_error', 'bound_error', 'eq_error'}
    v = model.status.(key{1});
    if isempty(v), s = '[]'; elseif ischar(v), s = v;
    elseif islogical(v), s = mat2str(v);
    else, s = sprintf('%.1e', v); end
    fprintf('  %-12s %s\n', key{1}, s);
end
clspl2_summary(model)
disp('  Bootstrap t-test (NRMSE_partial):');
res    = clspl2_ttest(model, 'sample_size', 30, 'seed', 10, 'partial', true);
for key = fieldnames(res)'
    fprintf('    %s: %.6f\n', key{1}, res.(key{1}));
end
```

Output:

```text
X_hat:
    2.2449    1.3073    1.8817    1.6979    1.3908
    0.2115         0         0    2.2448    0.3785
    1.9545    1.0170         0    1.2555    1.1005
    2.1354    1.1979         0    2.9278    1.2814
    1.4599    0.5224    2.7410    0.7609    0.6059

rho = 0.2212, residual = 0.2212, rank = 15 of 25
  step1        converged
  rho          bvls
  final        optimal
  solver       dual Newton (MATLAB)
  retry        []
  polish       true
  kkt_error    2.0e-15
  bound_error  0.0e+00
  eq_error     2.9e-15
Estimator Configuration:
  Generalized inverse:    Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               true
  Regularization (alpha):            1
  Bounds (x):                 [0, Inf]
  Slack sign (S >= 0):           false
  Column scaling:                false
  Fixed variables:                   4

Numerical Stability:
  kappaC:                       1.4142
  kappaB:                       1.0648
  kappaA:                       6.2841
  rank:                             15

Goodness of Fit:
  r2_partial:                   0.9923
  nrmse:                        0.0216
  nrmse_partial:                0.0876
  z_lower:        min=         0  max=    2.7325  mean=    1.1318  sd=    0.8145
  z_upper:        min=         0  max=    3.1232  mean=    1.2936  sd=    0.9310
  x_lower:        min=         0  max=    2.7325  mean=    1.1318  sd=    0.8145
  x_upper:        min=         0  max=    3.1232  mean=    1.2936  sd=    0.9310
  y_lower:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
  y_upper:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
  Bootstrap t-test (NRMSE_partial):
    p_one_left: 0.991989
    p_one_right: 0.008011
    p_two_sided: 0.016021
    nrmse: 0.087615
    mean_null: 0.070462
    std_null: 0.036731
    failures: 0.000000
```

The noisy known values are inconsistent with the totals under x ≥ 0, so ρ > 0. `status` reports a converged bounded Step 1 and a verified Step 2 with an active-set polish. `retry` is empty because mclspl2 uses no external solver. `clspl2_summary` and `clspl2_ttest` operate directly on the fitted CLSP model.

### 7. `'replace_value'` and `replaced`

```matlab
% AP (TM) 3 x 3 symmetric table with an asymmetric cell-specific bound:
% replace_value

X_true = [0 2 1;
          2 0 3;
          1 3 0];
lohi   = repmat([0 Inf], 9, 1);                     % x >= 0
lohi(2, :) = [0 0.1];                               % x_12 <= 0.1, but not x_21
for rv = {NaN, []}
    result = tmpinvl2('b_row', sum(X_true, 2), 'b_col', sum(X_true, 1)', ...
                      'bounds', lohi, 'symmetric', true, ...
                      'replace_value', rv{1});
    [c, r] = find(result.replaced');                % replaced cells, row by row
    if isempty(r), cells = '[]'; else, cells = mat2str([r c]); end
    fprintf('replace_value = %s: replaced cells = %s\n', mat2str(rv{1}), cells);
    disp(round(result.x * 1e4) / 1e4)
end
disp('CLSP estimate before the symmetrization (x_12 <= 0.1 holds):');
disp(round(result.model.x * 1e4) / 1e4)
```

Output:

```text
replace_value = NaN: replaced cells = [1 2;2 1]
    1.2833       NaN    1.1542
       NaN    2.6167    1.8208
    1.1542    1.8208    1.0250

replace_value = []: replaced cells = []
    1.2833    0.5625    1.1542
    0.5625    2.6167    1.8208
    1.1542    1.8208    1.0250

CLSP estimate before the symmetrization (x_12 <= 0.1 holds):
    1.2833    0.1000    1.6167
    1.0250    2.6167    1.3583
    0.6917    2.2833    1.0250
```

The bound x_12 ≤ 0.1 holds in the CLSP estimate, but not after the symmetrization x = (x + xᵀ)/2, so both cells are set to the `'replace_value'` (NaN) and marked in `replaced`; with `'replace_value'`, `[]`, they keep the symmetrized values.

## User Reference

For the estimator's capabilities, configuration options and implementation details, see the [mclspl2 package](https://github.com/econcz/mclspl2 "Convex Least Squares Programming"), on which TMPinv is based, and `help tmpinvl2`.

For cross-platform reproducibility, all CLSP implementations use a modified condition number function based on singular values, with a relative cutoff equal to `cond_tolerance` times the largest singular value.

```matlab
result = tmpinvl2('S', [], 'M', [], 'b_row', B_ROW, 'b_col', B_COL, ...
                  'b_val', [], 'i', 1, 'j', 1, ...
                  'zero_diagonal', false, 'reduced', [], ...
                  'symmetric', false, 'bounds', [], ...
                  'replace_value', NaN, 'tolerance', sqrt(eps), ...
                  'iteration_limit', 50, 'r', 1, 'final', [], 'alpha', [], ...
                  'cond_tolerance', [], 'slack_sign', [], ...
                  'sweep_limit', 100)
```

`tmpinvl2` normalizes `bounds`, builds the CLSP problem(s) (the full model or the block fits of the sweeps) and applies `replace_value`.

### TMPinv Options

`'S'` : *numeric matrix* with `numel(b_row)` + `numel(b_col)` rows, optional<br>
A diagonal sign slack (surplus) matrix with entries in *{0, ±1}* (a zero-padded subset of ±I; zero columns may be omitted):<br>
- An all-zero row represents an equality total.
- A row containing +1 represents an upper total (≤) with signed slacks.
- A row containing −1 represents a lower total (≥) with signed slacks.

The row totals come first, followed by the column totals. Signed slacks y ≥ 0 (`slack_sign`) make an inequality free on its feasible side; it remains a least-squares row on its infeasible side. A conformable matrix with zero columns means no slacks. The reduced model ignores `S` with a warning if it has columns.

`'M'` : *numeric matrix* of size *k × (m·p)*, optional<br>
Each row defines a linear restriction on the solution matrix stored row by row (cell (r, c) is column (r − 1)·p + c). Supply its right-hand side in `b_val`. General linear rows are allowed in a full model. In a reduced model `M` must select individual cells (rows of an identity matrix; a cell may repeat).

`'b_row'` : *numeric vector*<br>
Right-hand side vector of row totals (of row groups if `i` > 1). Please note that both `b_row` and `b_col` must be provided, with at least 2 entries each, all finite.

`'b_col'` : *numeric vector*<br>
Right-hand side vector of column totals (of column groups if `j` > 1). A vector (also a matrix of one row or column) is accepted.

`'b_val'` : *numeric vector* of length *k*<br>
Right-hand side vector of known cell values (finite).

`'i'` : *integer*, default = *1*<br>
Number of rows in a row group: each entry of `b_row` is the sum of `i` consecutive rows, and the table has m = `numel(b_row)` · `i` rows. Not supported in the reduced model.

`'j'` : *integer*, default = *1*<br>
Number of columns in a column group: each entry of `b_col` is the sum of `j` consecutive columns, and the table has p = `numel(b_col)` · `j` columns. Not supported in the reduced model.

`'zero_diagonal'` : *logical* or `'exact'`, default = `false`<br>
If `true`, adds the soft model rows x_kk = 0 for the diagonal cells (least-squares rows, traded off against the totals in an inconsistent system). If `'exact'`, sets the bounds of the diagonal cells to (0, 0), which makes them exactly zero; their bounds in `bounds` must admit 0.

`'reduced'` : a pair of *integer*s, optional<br>
Dimensions of the reduced problem. If specified, the problem is estimated by block-coordinate sweeps over contiguous submatrices of the original table. For example, `'reduced', [6 6]` implies *5×5* data blocks (edge blocks may be smaller). Each dimension must be at least 3. See [Reduced Models](#reduced-block-wise-models).

`'sweep_limit'` : *integer*, default = *100*<br>
Maximum number of block sweeps in the reduced model (ignored in the full model). A positive whole number, capped at 2³¹ − 1. See the [per-cell stopping rule](#reduced-block-wise-models). If the limit is exhausted, a warning reports the change and `result.converged` is false.

`'symmetric'` : *logical*, default = `false`<br>
If `true`, enforces symmetry of the estimated solution matrix as x = 0.5 · (x + x'), which requires m = p. Applies to `result.x` only (after the sweeps in the reduced model). For symmetry of `result.model`, add explicit symmetry constraints to `M` in a full-model solve instead.

`'bounds'` : `[]`, a pair `[low high]` or an *(m·p) × 2* matrix, default = `[]`<br>
Bounds on cell values.<br>
If a single pair `[low high]` is given, it is applied to all m·p cells. Example: `[0 Inf]`. A matrix with m·p rows (row-major) and 2 columns gives one pair per cell. `NaN` and ±`Inf` denote an unbounded side, low = high fixes a cell and low ≤ high is required. The bounds are enforced exactly by CLSP (see [Bounds](#bounds)); in the reduced model, they are mapped to the blocks.

`'replace_value'` : *numeric*, `NaN` or `[]`, default = `NaN`<br>
Replacement value for the cells of a full or block model whose bounded Step 1 did not converge (`model.status.step1` starting with *"not converged"*), and for the cells that violate their bounds by more than `tolerance` after the symmetrization, together with their mirror cells (so that the table stays symmetric). If `[]`, no cell is replaced. The replaced cells are marked in `result.replaced`. See [`replace_value`](#replace_value).

`'tolerance'` : *numeric*, default = `sqrt(eps)`<br>
A finite positive scalar, or `[]` for the default. Used for CLSP's componentwise bound and KKT checks, residual-sign refinement and Step 2 verification. It sets the absolute tolerance of the final bound check and enters the per-cell sweep tolerance and full-table residual check.

`'iteration_limit'` : *integer*, default = *50*<br>
Limit on the bounded Step 1 passes before continuation and on the refinement loop (`r` > 1). mclspl2 caps values above 2³¹ − 1 at that limit.

`'slack_sign'` : *logical* or `[]`, default = `[]`<br>
If `true`, the slacks of `S` must be ≥ 0. If `[]`, `true` if `S` is supplied, `false` otherwise. Ignored in the reduced model.

`'cond_tolerance'` : *numeric* or `[]`, default = `[]`<br>
Relative singular-value cutoff of the condition numbers. If `[]`, the implementation uses an internal relative cutoff of `1e-14`.

### CLSP Options

The following options are passed to `clspl2` of mclspl2 (of every block fit in the reduced model); see the mclspl2 documentation for the details.

`'r'` : *integer*, default = *1*<br>
Number of refinement iterations for the pseudoinverse-based estimator (used only with model rows `M`). For `r` > 1, the misfit of the model rows is moved into residual slacks, which changes the estimator. In the reduced model with more than one block, only `r` = 1 is supported (an input error otherwise).

`'final'` : *logical* or `[]`, default = `[]` (`true`)<br>
If `true`, Step 2 (the convex correction) is solved; if `false`, `x` is the Step 1 estimate.

`'alpha'` : *numeric* or `[]`, default = `[]`<br>
The weight of Step 2. mtmpinvl2 solves Step 2 at α = 1 (Tikhonov regularization or Ridge, L2 norm) only, exactly by the dual Newton method of mclspl2, so `'alpha'` must be empty or 1 (else an `mclspl2:input` error). For the Lasso or the Elastic Net, use [mtmpinv](https://github.com/econcz/mtmpinv).

- `'Z'` supplies a projector for the generalized inverse (`[]`: identity). It must conform to each fit. Bounds, signed slacks or column scaling require a diagonal 0/1 projector.
- `'rcond'` sets the relative rank cutoff (`[]` or `false`: the default in [The Estimator](#the-estimator); `true`: `tolerance`; a numeric scalar: a cutoff in [0, 1)).
- `'scale', true` equilibrates the columns (default `false`). The minimum-norm selection then uses the scaled variables.
- `'C'` is passed through but the right-hand side contains no entries for additional constraint rows. `'m'`, `'p'` and `'b'` are accepted and ignored: the wrapper derives them. `'problem'` is reserved. Name-value arguments use character vectors (`'m'` and `'M'` are distinct). Unknown options raise an error.

### Value

A struct with the fields:

`full` : *logical*<br>
`true` if this result comes from the full (non-reduced) model.

`model` : *struct* or *cell array* of structs<br>
A single CLSP model in the full model, or a cell array of models for each reduced block in the reduced model (row-block by row-block; the fits of the last sweep). Each model holds the CLSP results, e.g. `status`, `rho`, `residual`, `zhat`, `zhat0`, `rank`, `fixed`, the condition numbers and the goodness-of-fit statistics, and can be passed to `clspl2_summary`, `clspl2_corr` and `clspl2_ttest` (e.g. `clspl2_summary(result.model{1})` for the first block).

`x` : *numeric matrix*<br>
Final estimated solution matrix of size *m × p*.

`replaced` : *logical matrix*<br>
Matrix of size *m × p* of the cells set to `'replace_value'` (all `false` if none).

`sweeps` : *integer* or `[]`<br>
Number of block sweeps in the reduced model (`[]` in the full model).

`converged` : *logical* or `[]`<br>
True if the stopping rule was met, every bounded Step 1 in the last sweep converged and no cell was replaced. This can be true for inconsistent equations. `[]` in the full model.

`check` : *struct* or `[]`<br>
`change` is the largest normalized cell change adjusted for slow contraction (≤ 1: settled). `residual` is the largest normalized residual of a total or known cell of the returned table (≤ 1: met; `NaN` if a cell was replaced). `[]` in the full model.

### Errors and Warnings

Invalid inputs raise an error with the identifier `mtmpinvl2:input` (the counterpart of *TMPinvInputError* in pytmpinv and `tmpinvError` in rtmpinv). Invalid options passed to CLSP raise an error with the identifier `mclspl2:input`.

A numerical step that does not reach its target issues a warning (`mtmpinvl2:warn` for the reduced model, `mclspl2:warn` for a CLSP fit), and the result is still returned; the outcome is recorded in `model.status` (Example 6).

## Warnings and Troubleshooting

| Message | Cause and remedy |
|---|---|
| *mtmpinvl2:input*: i must be a positive whole number. / j must be a positive whole number. | `'i'` or `'j'` is fractional (e.g. 1.9), ≤ 0, `NaN`, infinite or non-numeric. |
| *mtmpinvl2:input*: Both b_row and b_col must be provided. / Minimum length for b_row and b_col is 2. / b_row and b_col must not contain inf or NaN. | Missing, too short or non-finite totals. |
| *mtmpinvl2:input*: b_row must be a numeric vector. / b_row must be a vector … / b_row must be real, not complex. | Supply a real numeric row or column vector for each set of totals. |
| *mtmpinvl2:input*: Bounds length … does not match number of variables …. / bounds must be empty, a [low high] pair or an (m*p) x 2 matrix of [low high] pairs. / bounds must satisfy low <= high. | Malformed `'bounds'`: one pair or one row per cell (m·p rows). |
| *mtmpinvl2:input*: zero_diagonal must be true, false or 'exact'. / zero_diagonal = 'exact' requires bounds that admit 0 on the diagonal. | Invalid `'zero_diagonal'`, or bounds of a diagonal cell that exclude 0. |
| *mtmpinvl2:input*: S must have … rows. / S must be a zero-padded subset of +-I. | `'S'` must have one row per total (`numel(b_row)` + `numel(b_col)`) and entries in {0, ±1}, at most one nonzero per row and column. |
| *mtmpinvl2:input*: Both M and b_val must be defined. / M must have exactly … columns. / b_val must not contain inf or NaN. / M and b_val must have the same number of rows: … vs …. | Inconsistent known values. |
| *mtmpinvl2:input*: reduced must be a pair of whole numbers (rows, columns), each >= 3. / Each reduced block must be at least (3, 3), i.e. 2x2 data blocks. / Grouped totals (i, j > 1) are not supported in the reduced model. / r > 1 (the residual-sign refinement) is not supported in the reduced model with more than one block; …. / M must consist of rows of the identity matrix in the reduced model. / sweep_limit must be a positive whole number. | Unsupported reduced-model inputs; `'sweep_limit'` is checked in the reduced model only. |
| *mtmpinvl2:input*: symmetric = true requires a square matrix (m == p). / symmetric must be true or false. | `'symmetric'` for a non-square table, or a non-logical flag. |
| *mtmpinvl2:input*: replace_value must be empty, NaN or a number. | An invalid `'replace_value'`. |
| *mtmpinvl2:input*: tmpinv: options must be name-value pairs. / tmpinv: unknown option '…'. | Malformed name-value arguments (the prefix is *tmpinv* in both packages). |
| *mclspl2:input*: tolerance must be a finite positive number. | An invalid `'tolerance'`, also in the reduced model. |
| *mclspl2:input*: mclspl2 solves Step 2 at alpha = 1 (Ridge); alpha must be empty or 1. | An `'alpha'` other than 1; use mtmpinv for other values. |
| Warning (`mtmpinvl2:warn`): User-provided S is ignored in the reduced model. | `'S'` together with `'reduced'`. |
| Warning (`mtmpinvl2:warn`): Reduced model: the block sweeps did not converge in … sweeps (…); increase sweep_limit. | The last table is returned; it may not reproduce the totals. Increase `'sweep_limit'` or use larger blocks. |
| Warning (`mtmpinvl2:warn`): Reduced model: after … sweeps, a total or known value of the table is unmet … | The sweeps settled but an equation failed the residual check although the grand totals agree. Inspect conflicting observations or bounds and compare the full fit. |
| Warning (`mclspl2:warn`): Bounded least-squares active set did not converge (…); the active set was continued with Bland's rule (… passes) | The result is a verified bounded least-squares solution (`status.step1` = *'bvls fallback'*). |
| Warning (`mclspl2:warn`): Bounded least-squares active set did not converge (…); the last feasible estimate is kept | A cycle, the exhausted continuation or a failed KKT verification: not a verified least-squares solution, and the cells of this (block) model are set to `'replace_value'`. Try a larger `'iteration_limit'`. |
| Warning (`mclspl2:warn`): Step 2 failed (…); falling back to zhat | The Step 1 estimate (a bounded least-squares solution) is returned; try a larger `'iteration_limit'` or a different `'tolerance'`. |

## Limitations

- **Soft totals and known values.** In an inconsistent system at least one least-squares row is unmet; an individual row may still hold exactly (Examples 3, 4 and 6). Cell bounds can enforce non-negativity, upper limits, fixed values or an exact zero diagonal. Signed slacks make a total an inequality only on its feasible side.
- **Reduced model.** The sweeps of a reduced model converge toward a least-squares fit of the full problem if every block keeps the nonzero singular directions needed for its update, and not necessarily toward the minimum-norm (Step 2) solution of the full model. The estimate therefore differs from the full-model estimate when the least-squares solution is not unique (Example 5). The cutoff `rcond` is applied per block, so the result depends on the partition.

  Convergence can take several dozen sweeps of one CLSP fit per block. Inspect both `converged` and `check.residual`: they answer different questions. `M` must select cells, `r` must equal 1 with multiple blocks and grouped totals are unsupported. `S` is ignored. Only the last sweep's fits are returned.
- **Symmetrization after the fit.** `'symmetric', true` averages the estimate with its transpose after the fit: asymmetric bounds can then be violated (the cells are set to `replace_value`, Example 7), and known cells are preserved only if their mirror cells are known with the same values.
- **Step 2 needs active bounds.** Without bounds (and without signed slacks), Step 2 returns the Step 1 estimate.
- **α = 1 only.** mtmpinvl2 solves Step 2 at α = 1; the Lasso and the Elastic Net need mtmpinv (Optimization Toolbox).
- **Heuristic diagnostics.** The t-tests, the sensitivity bands and the correlogram of mclspl2 are heuristic diagnostics without statistical coverage (see the mclspl2 documentation).
- **Dense matrices.** All matrices are dense, and the number of unknowns is m·p: the canonical matrix of a full model has (m + p + k) × m·p entries, and mclspl2 computes its SVD and stores a (m·p) × (m·p) projector `Z`.

  A 40 × 40 table has 1600 unknowns in the full model (Example 5); much larger tables require the reduced model or another method (in rtmpinv's stress test, the full model exceeded 1 GB of memory from a 64 × 64 table on, while the reduced model completed 128 × 128 in about 200 MB).

## MATLAB-Specific Differences

mtmpinvl2 1.1.4 follows rtmpinv 3.1.0 at α = 1. The main differences are:

- **α = 1 only.** There is no Lasso or Elastic Net (use mtmpinv); `'alpha'` must be empty or 1, and `'solver'` is not an option.
- **Inputs.** Name-value pairs replace named R arguments. Use `[]` for an absent option and `NaN` for a missing replacement. Bounds are a numeric row pair or an (m·p) × 2 matrix. Indices start at 1. Sparse or logical table data are used as dense doubles.
- **Results.** `result.model` is a cell array of block models in the reduced model; there is no `summary` method of the result (use `clspl2_summary(result.model)` or `clspl2_summary(result.model{i})`).
- **Diagnostics.** mclspl2 uses an internal Ridge solver instead of an external convex solver. `status.retry` is empty. The solver and polish fields can differ near the numerical threshold for accepting a feasible anchor. Input errors have the identifier `mtmpinvl2:input` or `mclspl2:input`.

**Verification.** `tests/test_mtmpinvl2.m` uses independent least-squares references, known solutions and frozen inputs from TMPinv.jl. It exercises the full and reduced models, input errors, warnings and replacement after a failed block.

On 199 shared α = 1 cases (117 full and 82 reduced), both MATLAB releases and Octave agreed with rtmpinv 3.1.0 on replacement masks, convergence flags, the two reduced-check decisions (≤ 1) and the 19 table-level warnings by kind. The numeric checks need not coincide. The table difference below is `max(abs(X − X_R))` over finite cells divided by the largest magnitude in the reference table or right-hand side. This measure scales the whole case; the mixed-scale regression also checks the small diagonal cells individually.

| Runtime | Largest scaled table difference from R | Reduced fits with the same sweep count as R |
|---|---:|---:|
| MATLAB R2026b and R2025b | 1.21 × 10⁻¹³ | 81/82 (one extra sweep) |
| GNU Octave 11.3 | 4.75 × 10⁻¹¹ | 80/82 (one fewer sweep or two extra sweeps) |

Against pytmpinv 5.1.0 on the same inputs the largest scaled table difference was 4.75 × 10⁻¹¹ on MATLAB and 2.38 × 10⁻¹³ on Octave. All replacement masks and convergence flags agreed. Sweep counts, the decision to invoke a solver and the polish flags depend on floating-point rounding.

```matlab
addpath('path/to/mtmpinvl2/tests'); test_mtmpinvl2
```

## What's New in 1.1.4

Version 1.1.4 has a new cover image, which is now stored in the repository (`resources/mtmpinvl2.png`, with a small copy for GNU Octave in `doc/mtmpinvl2.png`); the code and the results are unchanged. The notes of versions 1.1.2, 1.1.1, 1.1.0 and 1.0.0 follow.

Version 1.1.2 republishes version 1.1.1 with the File Exchange metadata in the `.mltbx`: tags and a cover image; the code and the results are unchanged. The notes of versions 1.1.1, 1.1.0 and 1.0.0 follow.

Version 1.1.1 adds the MATLAB package definition `resources/mpackage.json` (version, identifier, release compatibility and dependencies) for MATLAB Central File Exchange and the MATLAB Package Manager (`mpminstall`), a File Exchange badge and the installation from File Exchange, the GitHub release, conda and GNU Octave's `pkg`; the code and the results are unchanged. The notes of versions 1.1.0 and 1.0.0 follow.

Version 1.1.0 republishes version 1.0.0 (2026-12-06) under a new number for MATLAB Central File Exchange, which does not accept a version twice; the code and the results are unchanged, and the version references in the documentation are updated. Its dependencies are mclspl2 1.1.0. The notes of version 1.0.0 follow.

The 2026-12-06 release includes full and reduced Ridge fits with the componentwise checks of mclspl2. The reduced model measures changes per cell, accelerates steady contractions and reports `converged`, `check.change` and `check.residual`. For `diag([1e8 1 1 1])` with known diagonal cells, nonnegative bounds and `[3 3]` blocks, the unit entries are recovered in 27 sweeps even after rescaling the table by 10¹⁶⁰. See [CHANGELOG.md](CHANGELOG.md).

## Citing

If you use TMPinv in your work, please cite the method:

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used:

mtmpinvl2, version 1.1.4: Tabular Matrix Problems via Pseudoinverse Estimation [MATLAB package]. [https://github.com/econcz/mtmpinvl2](https://github.com/econcz/mtmpinvl2)

```bibtex
@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@manual{mtmpinvl2,
  title   = {{mtmpinvl2}: Tabular Matrix Problems via Pseudoinverse Estimation},
  note    = {MATLAB package version 1.1.4},
  url     = {https://github.com/econcz/mtmpinvl2}
}
```

## Acknowledgments

The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

## License
MIT License — see the [LICENSE](LICENSE) file.
