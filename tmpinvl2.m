function result = tmpinvl2(varargin)
%TMPINVL2 Tabular Matrix Problems via Pseudoinverse Estimation (alpha = 1).
%     result = tmpinvl2('S', [], 'M', [], 'b_row', B_ROW, 'b_col', B_COL, 'b_val', [], 'i', 1, 'j', 1, ...
%                   'zero_diagonal', false, 'reduced', [], 'symmetric', false, 'bounds', [], ...
%                   'replace_value', NaN, 'tolerance', sqrt(eps), 'iteration_limit', 50, 'r', 1, ...
%                   'final', [], 'cond_tolerance', [], 'slack_sign', [], 'sweep_limit', 100)
%
%   tmpinvl2 normalizes bounds, builds the CLSP problem(s) (the full model,
%   or the block fits of the sweeps), and applies replace_value.
%
%   TMPinv Options:
%
%     'S' : numeric matrix with numel(b_row) + numel(b_col) rows, optional
%       A diagonal sign slack (surplus) matrix with entries in {0, +-1} (a
%       zero-padded subset of +-I; zero columns may be omitted):
%       - 0 enforces equality (== b_row or b_col),
%       - 1 enforces a lower-than-or-equal (<=) condition,
%       - -1 enforces a greater-than-or-equal (>=) condition.
%
%   The first numel(b_row) rows correspond to the row totals, and the
%   remaining numel(b_col) rows to the column totals. The conditions are
%   imposed through slacks y >= 0 (slack_sign, true by default when S is
%   supplied): a total with S_kk = +-1 is free on its feasible side and
%   remains a least-squares row on its infeasible side. Please note that, in
%   the reduced model, S is ignored (with a warning).
%
%     'M' : numeric matrix of size k x (m*p), optional
%       A model matrix with entries in {0, 1}. Each row defines a linear
%       restriction on the solution matrix stored row by row (row-major;
%       cell (r, c) is column (r - 1)*p + c). The corresponding right-hand
%       side values must be provided in b_val. This block is used to encode
%       known cell values (least-squares rows, like the totals). Please note
%       that, in the reduced model, M must consist of rows of an identity
%       matrix (known cells; a cell may repeat).
%
%     'b_row' : numeric vector
%       Right-hand side vector of row totals (of row groups if i > 1).
%       Please note that both b_row and b_col must be provided, with at
%       least 2 finite entries each.
%
%     'b_col' : numeric vector
%       Right-hand side vector of column totals (of column groups if j > 1).
%       A vector (also a matrix of one row or column) is accepted.
%
%     'b_val' : numeric vector of length k
%       Right-hand side vector of known cell values (finite).
%
%     'i' : integer, default = 1
%       Number of rows in a row group: each entry of b_row is the sum of i
%       consecutive rows, and the table has m = numel(b_row) * i rows. Not
%       supported in the reduced model.
%
%     'j' : integer, default = 1
%       Number of columns in a column group: each entry of b_col is the sum
%       of j consecutive columns, and the table has p = numel(b_col) * j
%       columns. Not supported in the reduced model.
%
%     'zero_diagonal' : logical or 'exact', default = false
%       If true, adds the soft model rows x_kk = 0 for the diagonal cells
%       (least-squares rows, traded off against the totals in an
%       inconsistent system). If 'exact', sets the bounds of the diagonal
%       cells to (0, 0), which makes them exactly zero; their bounds in
%       bounds must admit 0.
%
%     'reduced' : a pair of *integer*s, optional
%       Dimensions of the reduced problem. If specified, the problem is
%       estimated by block-coordinate sweeps over contiguous submatrices of
%       the original table. For example, 'reduced', [6 6] implies 5x5 data
%       blocks (edge blocks may be smaller). Each dimension must be at least
%       3. See Reduced Models.
%
%     'sweep_limit' : integer, default = 100
%       Maximum number of block sweeps in the reduced model (ignored in the
%       full model). The sweeps stop when the largest change of a cell
%       between two sweeps is below tolerance * max |x| (tolerance for a
%       zero table); if this is not reached within sweep_limit sweeps, a warning is issued and the
%       last table is returned. The number of sweeps performed is
%       result.sweeps.
%
%     'symmetric' : logical, default = false
%       If true, enforces symmetry of the estimated solution matrix as x =
%       0.5 * (x + x'), which requires m = p. Applies to result.x only
%       (after the sweeps in the reduced model). For symmetry of
%       result.model, add explicit symmetry constraints to M in a full-model
%       solve instead.
%
%     'bounds' : [], a pair [low high] or an (m*p) x 2 matrix, default = []
%       Bounds on cell values. If a single pair [low high] is given, it is
%       applied to all m*p cells. Example: [0 Inf]. A matrix with m*p rows
%       (row-major) and 2 columns gives one pair per cell. NaN and +-Inf
%       denote an unbounded side, low = high fixes a cell, and low <= high
%       is required. The bounds are enforced exactly by CLSP (see Bounds);
%       in the reduced model, they are mapped to the blocks.
%
%     'replace_value' : numeric, NaN or [], default = NaN
%       Replacement value for the cells of a full or block model whose
%       bounded first step did not converge (model.status.step1 starting
%       with "not converged"), and for the cells that violate their bounds
%       by more than tolerance after the symmetrization, together with their
%       mirror cells (so that the table stays symmetric). If [], no cell is
%       replaced. The replaced cells are marked in result.replaced. See
%       replace_value.
%
%     'tolerance' : numeric, default = sqrt(eps)
%       Tolerance passed to CLSP (the bound and KKT tolerances of the
%       bounded first step, the convergence of the refinement for r > 1, the
%       bound tolerance of the second-step verification sqrt(tolerance)*s_u,
%       s_u = ||zhat||_Inf (else ||zhat0||_Inf)), the tolerance of the bound
%       check of replace_value, and the convergence tolerance of the sweeps
%       of the reduced model.
%
%     'iteration_limit' : integer, default = 50
%       Maximum number of passes of the bounded first step (after which the
%       active set is continued) and of iterations of the refinement loop (r
%       > 1) in CLSP.
%
%     'slack_sign' : logical or [], default = []
%       If true, the slacks of S must be >= 0. If [], true if S is supplied,
%       false otherwise. Ignored in the reduced model.
%
%     'cond_tolerance' : numeric or [], default = []
%       Singular-value cutoff for the custom condition number function. If
%       [], the implementation uses an internal relative cutoff of 1e-14.
%
%   CLSP Options:
%
%   The following options are passed to clspl2 of mclspl2 (of every block
%   fit in the reduced model); see the mclspl2 documentation for the
%   details.
%
%     'r' : integer, default = 1
%       Number of refinement iterations for the pseudoinverse-based
%       estimator (used only with model rows M). For r > 1, the misfit of
%       the model rows is moved into residual slacks, which changes the
%       estimator. In the reduced model with more than one block, only
%       r = 1 is supported (an error otherwise).
%
%     'final' : logical or [], default = [] (true)
%       If true, Step 2 (the convex correction) is solved; if false, x is
%       the Step 1 estimate.
%
%     'alpha' : not an option
%       mtmpinvl2 solves Step 2 at alpha = 1 (Tikhonov Regularization/Ridge,
%       L2 norm) only, exactly by the dual Newton method of mclspl2; for the
%       Lasso or the Elastic Net, use mtmpinv
%       (https://github.com/econcz/mtmpinv).
%
%   The options 'Z', 'rcond' and 'scale' of clspl2 are not passed by
%   tmpinvl2 (an unknown option is an error).
%
%   Value:
%
%   A struct with the fields:
%
%     full : logical
%       true if this result comes from the full (non-reduced) model.
%
%     model : struct or cell array of structs
%       A single CLSP model in the full model, or a cell array of models for
%       each reduced block in the reduced model (row-block by row-block; the
%       fits of the last sweep). Each model holds the CLSP results, e.g.
%       status, rho, residual, zhat, zhat0, rank, fixed, the condition
%       numbers and the goodness-of-fit statistics, and can be passed to
%       clspl2_summary, clspl2_corr and clspl2_ttest (e.g.
%       clspl2_summary(result.model{1}) for the first block).
%
%     x : numeric matrix
%       Final estimated solution matrix of size m x p.
%
%     replaced : logical matrix
%       Matrix of size m x p of the cells set to 'replace_value' (all false
%       if none).
%
%     sweeps : integer or []
%       Number of block sweeps in the reduced model ([] in the full model).
%
%   Errors and Warnings:
%
%   Invalid inputs raise an error with the identifier mtmpinvl2:input (the
%   counterpart of TMPinvInputError in pytmpinv and tmpinvError in rtmpinv).
%   Invalid options passed to CLSP raise an error with the identifier
%   mclspl2:input. A numerical step that does not reach its target issues a
%   warning (mtmpinvl2:warn for the reduced model, mclspl2:warn for a CLSP
%   fit), and the result is still returned; the outcome is recorded in
%   model.status (Example 6).
%
%   Example:
%     r = tmpinvl2('b_row', [6 5 6], 'b_col', [3 6 8], 'bounds', [0 Inf]);
%     r.x
%
%   See also CLSPL2, TMPINVI.
d = struct('S', [], 'M', [], 'b_row', [], 'b_col', [], 'b_val', [], ...
           'i', 1, 'j', 1, 'zero_diagonal', false, 'reduced', [], ...
           'symmetric', false, 'bounds', [], 'replace_value', NaN, ...
           'tolerance', sqrt(eps), 'iteration_limit', 50, 'r', 1, ...
           'final', [], 'alpha', [], 'cond_tolerance', [], ...
           'slack_sign', [], 'sweep_limit', 100);
o = parse_(d, varargin);
if isempty(o.tolerance), o.tolerance = sqrt(eps); end
if ~(isscalar(o.symmetric) && (islogical(o.symmetric) || ...
        (isnumeric(o.symmetric) && isreal(o.symmetric) && ...
         (o.symmetric == 0 || o.symmetric == 1))))
    error('mtmpinvl2:input', 'symmetric must be true or false.');
end
if ~isempty(o.replace_value) && ~(isnumeric(o.replace_value) && ...
        isscalar(o.replace_value))
    error('mtmpinvl2:input', 'replace_value must be empty, NaN or a number.');
end
% (n_cells) Get cell count from arguments
if isempty(o.b_row) || isempty(o.b_col)
    error('mtmpinvl2:input', 'Both b_row and b_col must be provided.');
end
b_row = vec_(o.b_row, 'b_row'); b_col = vec_(o.b_col, 'b_col');
if numel(b_row) < 2 || numel(b_col) < 2
    error('mtmpinvl2:input', 'Minimum length for b_row and b_col is 2.');
end
if ~(all(isfinite(b_row)) && all(isfinite(b_col)))
    error('mtmpinvl2:input', 'b_row and b_col must not contain inf or NaN.');
end
i = whole_(o.i, 'i'); j = whole_(o.j, 'j');
m = numel(b_row) * i; p = numel(b_col) * j;
lohi = bounds_(o.bounds, m * p);
% (zero_diagonal) Set the bounds of the diagonal cells to [0 0]
exact = ischar(o.zero_diagonal);
if exact
    if ~strcmp(o.zero_diagonal, 'exact')
        error('mtmpinvl2:input', ...
              'zero_diagonal must be true, false or ''exact''.');
    end
    for k = 1:min(m, p)
        idx = (k - 1) * p + k;
        if lohi(idx, 1) > 0 || lohi(idx, 2) < 0
            error('mtmpinvl2:input', ['zero_diagonal = ''exact'' requires ' ...
                  'bounds that admit 0 on the diagonal.']);
        end
        lohi(idx, :) = [0 0];
    end
    zd = false;
elseif isscalar(o.zero_diagonal) && (islogical(o.zero_diagonal) || ...
        o.zero_diagonal == 0 || o.zero_diagonal == 1)
    zd = logical(o.zero_diagonal);
else
    error('mtmpinvl2:input', 'zero_diagonal must be true, false or ''exact''.');
end
if any(isfinite(lohi(:))), bnd = lohi; else, bnd = []; end
% (S), (M), (b_val) Process the parameters and assert conformity
S = o.S;
if ~isempty(S)
    n_rows = numel(b_row) + numel(b_col);
    if size(S, 1) ~= n_rows
        error('mtmpinvl2:input', 'S must have %d rows.', n_rows);
    end
    if ~all(ismember(S(:), [-1 0 1])) || max([sum(abs(S), 1), 0]) > 1 || ...
            max([sum(abs(S), 2); 0]) > 1
        error('mtmpinvl2:input', 'S must be a zero-padded subset of +-I.');
    end
end
M = o.M; b_val = o.b_val(:);
if ~isempty(M) && isempty(b_val)
    error('mtmpinvl2:input', 'Both M and b_val must be defined.');
end
if ~isempty(b_val) && isempty(M)
    error('mtmpinvl2:input', 'Both M and b_val must be defined.');
end
if ~isempty(M)
    if size(M, 2) ~= m * p
        error('mtmpinvl2:input', 'M must have exactly %d columns.', m * p);
    end
    if ~all(isfinite(b_val))
        error('mtmpinvl2:input', 'b_val must not contain inf or NaN.');
    end
    if size(M, 1) ~= numel(b_val)
        error('mtmpinvl2:input', ['M and b_val must have the same number ' ...
              'of rows: %d vs %d.'], size(M, 1), numel(b_val));
    end
end
clsp_args = {'tolerance', o.tolerance, 'iteration_limit', ...
             o.iteration_limit, 'r', o.r, 'final', o.final, 'alpha', ...
             o.alpha, 'cond_tolerance', o.cond_tolerance};
fail_ = @(mod) strncmp(mod.status.step1, 'not converged', 13);

if isempty(o.reduced)
    % perform full estimation
    if isempty(o.slack_sign), ss = ~isempty(S); else, ss = o.slack_sign; end
    model = clspl2('problem', 'ap', 'b', [b_row; b_col; b_val], 'S', S, ...
                 'M', M, 'm', m, 'p', p, 'i', i, 'j', j, ...
                 'zero_diagonal', zd, 'bounds', bnd, 'slack_sign', ss, ...
                 clsp_args{:});
    x = model.x;
    rep = repmat(fail_(model), m, p);
    full = true; sweeps = [];
else
    % perform reduced estimation by block sweeps
    red = o.reduced;
    if ~(isnumeric(red) && isreal(red) && numel(red) == 2 && ...
            all(isfinite(red)) && ...
            all(red >= 1) && all(red == round(red)))
        error('mtmpinvl2:input', ['reduced must be a pair of whole numbers ' ...
              '(rows, columns), each >= 3.']);
    end
    if any(red < 3)
        error('mtmpinvl2:input', ['Each reduced block must be at least ' ...
              '(3, 3), i.e. 2x2 data blocks.']);
    end
    if i ~= 1 || j ~= 1
        error('mtmpinvl2:input', ['Grouped totals (i, j > 1) are not ' ...
              'supported in the reduced model.']);
    end
    % the residual-sign refinement (r > 1) builds the slacks of a block from
    % the residuals of that block, which change between the block updates,
    % so that the sweeps do not minimize a common objective (a 4x4 table
    % with unit totals and a known unit diagonal, x >= 0, whose only
    % solution is the identity, gave 0.625 on the diagonal with reduced =
    % [3 3], r = 2 and every block 'optimal'); one block is the full model;
    % an invalid r is left to CLSP
    if isnumeric(o.r) && isscalar(o.r) && isreal(o.r) && isfinite(o.r) && ...
            o.r > 1 && (m > red(1) - 1 || p > red(2) - 1)
        error('mtmpinvl2:input', ['r > 1 (the residual-sign refinement) is not ' ...
              'supported in the reduced model with more than one block; ' ...
              'use r = 1 or the full model.']);
    end
    sweep_limit = whole_(o.sweep_limit, 'sweep_limit');
    m_sub = red(1) - 1; p_sub = red(2) - 1;
    if zd                                              % not processed by CLSP
        M_diag = zeros(min(m, p), m * p);
        for k = 1:min(m, p), M_diag(k, (k - 1) * p + k) = 1; end
        M = [M; M_diag]; b_val = [b_val; zeros(min(m, p), 1)];
    end
    % (cells), (vals) the cell and value of every model row
    cells = zeros(0, 1); vals = zeros(0, 1);
    if ~isempty(M)
        near0 = abs(M) <= 1e-8; near1 = abs(M - 1) <= 1e-8 + 1e-5;
        if ~(all(near0(:) | near1(:)) && all(sum(near1, 2) == 1))
            error('mtmpinvl2:input', ['M must consist of rows of the ' ...
                  'identity matrix in the reduced model.']);
        end
        [~, cells] = max(near1, [], 2);
        vals = b_val;
    end
    X_true = NaN(m * p, 1);
    for c = 1:m * p
        if any(cells == c), X_true(c) = mean(vals(cells == c)); end
    end
    X_true = reshape(X_true, p, m).';
    r_obs = floor((cells - 1) / p) + 1; c_obs = mod(cells - 1, p) + 1;
    if ~isempty(S)
        warning('mtmpinvl2:warn', ...
                'User-provided S is ignored in the reduced model.');
    end
    % (x_lb), (x_ub) bounds on the cells; the start: min-norm totals fit
    x_lb = reshape(lohi(:, 1), p, m).'; x_ub = reshape(lohi(:, 2), p, m).';
    shift = (sum(b_col) - sum(b_row)) / (m + p);
    x = (b_row + shift) / p + ((b_col - shift) / m).' - ...
        (sum(b_row) + m * shift) / (m * p);
    x(~isnan(X_true)) = X_true(~isnan(X_true));
    x = min(max(x, x_lb), x_ub);
    blocks = zeros(0, 4);
    for rs = 1:m_sub:m
        for cs = 1:p_sub:p
            blocks(end + 1, :) = [rs, min(rs + m_sub - 1, m), ...
                                  cs, min(cs + p_sub - 1, p)];   %#ok<AGROW>
        end
    end
    rep = false(m, p);
    converged = false;
    for n_sweep = 1:sweep_limit
        x_prev = x;
        model = cell(1, size(blocks, 1));
        for q = 1:size(blocks, 1)
            rs = blocks(q, 1):blocks(q, 2); cs = blocks(q, 3):blocks(q, 4);
            x_rest = x; x_rest(rs, cs) = 0;            % other blocks
            b_sub = [b_row(rs) - sum(x_rest(rs, :), 2); ...
                     b_col(cs) - sum(x_rest(:, cs), 1).'];
            M_sub = [];
            if isempty(bnd)
                B_sub = [];
            else
                idx = reshape(((rs(:) - 1) * p + cs(:).').', [], 1);
                B_sub = lohi(idx, :);
            end
            if ~isempty(M)
                inb = ismember(r_obs, rs) & ismember(c_obs, cs);
                if any(inb)                            % the original rows
                    loc = (r_obs(inb) - rs(1)) * numel(cs) + ...
                          (c_obs(inb) - cs(1)) + 1;
                    b_sub = [b_sub; vals(inb)];
                    Ib = eye(numel(rs) * numel(cs));
                    M_sub = Ib(loc, :);
                end
            end
            tmp = clspl2('problem', 'ap', 'b', b_sub, 'M', M_sub, ...
                       'm', numel(rs), 'p', numel(cs), 'bounds', B_sub, ...
                       clsp_args{:});
            model{q} = tmp;
            x(rs, cs) = tmp.x;
            rep(rs, cs) = fail_(tmp);
        end
        change = max(abs(x(:) - x_prev(:)));
        % relative to the table (1 if it is 0): with max(1, max|x|), a
        % table in units of 1e-9 stopped after one sweep
        x_max = max(abs(x(:)));
        if x_max <= 0, x_max = 1; end
        if change < o.tolerance * x_max
            converged = true;
            break;
        end
    end
    if ~converged
        warning('mtmpinvl2:warn', ['Reduced model: the block sweeps did not ' ...
                'converge in %d sweeps (max change %.3e); increase ' ...
                'sweep_limit.'], n_sweep, change);
    end
    full = false; sweeps = n_sweep;
end
% enforce symmetry
if o.symmetric
    if m ~= p
        error('mtmpinvl2:input', ...
              'symmetric = true requires a square matrix (m == p).');
    end
    x = 0.5 * (x + x.');
end
% (result) Replace non-converged and out-of-bound values
xv = reshape(x.', [], 1);
rv = reshape(rep.', [], 1) | (xv < lohi(:, 1) - o.tolerance) | ...
     (xv > lohi(:, 2) + o.tolerance);
rep = reshape(rv, p, m).';
if o.symmetric, rep = rep | rep.'; end
if isempty(o.replace_value)
    rep(:) = false;
else
    x(rep) = o.replace_value;
end
result = struct('full', full, 'model', {model}, 'x', x, 'replaced', rep, ...
                'sweeps', sweeps);
end

function o = parse_(d, args)
% name-value pairs (exact names, else case-insensitive if unique)
o = d;
if mod(numel(args), 2) ~= 0
    error('mtmpinvl2:input', 'tmpinv: options must be name-value pairs.');
end
names = fieldnames(d);
for k = 1:2:numel(args)
    hit = find(strcmp(names, args{k}), 1);
    if isempty(hit)
        hit = find(strcmpi(names, args{k}));
        if numel(hit) ~= 1, hit = []; end
    end
    if isempty(hit)
        error('mtmpinvl2:input', 'tmpinv: unknown option ''%s''.', args{k});
    end
    o.(names{hit}) = args{k + 1};
end
end

function v = vec_(v, name)
if ~(isnumeric(v) && isreal(v) && (isvector(v) || isscalar(v)))
    error('mtmpinvl2:input', '%s must be a numeric vector.', name);
end
v = full(double(v(:)));
end

function v = whole_(v, name)
if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= 1 && ...
        v == round(v))
    error('mtmpinvl2:input', '%s must be a positive whole number.', name);
end
v = full(double(v));
end

function lohi = bounds_(bounds, n)
% an n x 2 matrix of [low high] (NaN, -Inf/Inf: an unbounded side)
if isempty(bounds)
    lohi = [-Inf(n, 1), Inf(n, 1)];
    return;
end
if ~(isnumeric(bounds) && isreal(bounds) && size(bounds, 2) == 2)
    error('mtmpinvl2:input', ['bounds must be empty, a [low high] pair, or ' ...
          'an (m*p) x 2 matrix of [low high] pairs.']);
end
if size(bounds, 1) ~= 1 && size(bounds, 1) ~= n
    error('mtmpinvl2:input', ['Bounds length %d does not match number of ' ...
          'variables %d.'], size(bounds, 1), n);
end
lohi = repmat(double(bounds), n / size(bounds, 1), 1);
lo = lohi(:, 1); hi = lohi(:, 2);
lo(isnan(lo)) = -Inf; hi(isnan(hi)) = Inf;
if any(lo > hi) || any(lo == Inf) || any(hi == -Inf)
    error('mtmpinvl2:input', 'bounds must satisfy low <= high.');
end
lohi = [lo, hi];
end
