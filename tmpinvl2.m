function result = tmpinvl2(varargin)
%TMPINVL2 Tabular Matrix Problems via Pseudoinverse Estimation (alpha = 1).
%
%   Syntax
%     fit = tmpinvl2('b_row', br, 'b_col', bc)
%     fit = tmpinvl2('b_row', br, 'b_col', bc, 'Name', Value, ...)
%
%   Estimate an m-by-p table from its row and column totals. A full model
%   is one allocation problem of CLSPL2. A reduced model fits contiguous
%   blocks in turn. Both use dense double precision and require mclspl2
%   1.1.0 on the path (MATLAB R2016b or later or GNU Octave 11.3; tested
%   on R2026b, R2025b and Octave 11.3, not on R2016b itself).
%   No toolbox is required. The reference is rtmpinv 3.1.0 at alpha = 1.
%
%   Problem definition
%     'b_row', 'b_col'   Required real numeric row or column vectors with
%       at least two finite totals each. The sums need not agree.
%     'i', 'j'   Positive whole numbers (default 1). Each total covers
%       i consecutive rows or j consecutive columns. Thus m = numel(br)*i
%       and p = numel(bc)*j. At most 2^31 - 1 cells; grouped totals are
%       supported in the full model only.
%     'M', 'b_val'   Model matrix with m*p columns and one finite value
%       per row. Supply both or omit both (default []). M acts on the cells
%       ROW BY ROW: column (a-1)*p + b denotes cell (a,b), as in
%       reshape(X.',[],1). The full model accepts general linear rows.
%       In the reduced model each row must select one cell. Repeated rows
%       count as separate observations even when their values disagree.
%     'S'   Signed slack matrix with numel(br)+numel(bc) rows (row totals
%       first). At most one nonzero entry per row and per column. With
%       nonnegative slacks, +1 denotes a <= total, -1 a >= total and an
%       all-zero row an equality. An inequality is free on its feasible
%       side and fitted in least squares on its infeasible side. An empty
%       S (default) or a conformable S without columns adds no slacks.
%     'slack_sign'   With [] (default), restrict the slacks to y >= 0 if
%       S has columns. Set false to leave them free. The reduced model
%       ignores S (with a warning) and slack_sign.
%     'bounds'   [] (default), a common [lo hi] or an (m*p)-by-2 matrix in
%       row-major cell order. NaN or -Inf on the left and NaN or Inf on
%       the right denote open ends. Finite lo = hi fixes a cell exactly.
%     'zero_diagonal'   false (default), true or 'exact'. true adds soft
%       rows x(k,k) = 0 for k = 1:min(m,p), even for a cell already in M.
%       'exact' sets its bounds to [0 0]; its supplied bounds must admit 0.
%     'symmetric'   true averages X with its transpose AFTER the fit and
%       requires m = p (default false). It can move a known cell or violate
%       an asymmetric bound. To fit symmetry as soft equations instead,
%       add rows x(a,b)-x(b,a) = 0 to M in a full model.
%     'replace_value'   Real scalar (default NaN). Replace the cells of
%       a full or final-sweep block fit whose bounded Step 1 reports
%       'not converged...' and cells outside their bounds by more than
%       tolerance after averaging. With symmetry, mirror the mask first.
%       [] disables replacement and leaves the mask false.
%
%   Solver and sweep options
%     'reduced'   [] for a full model (default) or a pair [h w] of whole
%       numbers >= 3. Blocks have at most (h-1)-by-(w-1) cells. Edge
%       blocks can be smaller. Use one block to reproduce a full model
%       without S when M selects cells and the block options agree.
%     'sweep_limit'   Positive whole number (default 100). Only used for
%       the reduced model; values above 2^31 - 1 are capped at that limit.
%     'tolerance'   Positive finite scalar (default sqrt(eps); [] uses
%       the default). Passed to CLSPL2 for its componentwise checks and
%       used in the sweep rule, residual check and final bound check.
%     'iteration_limit'   Positive whole number (default 50). Controls
%       the bounded Step 1 passes and residual-sign refinement of each fit.
%       Values above 2^31 - 1 are stored at that limit by mclspl2.
%     'r'   Positive whole number (default 1). With model rows, r > 1
%       refines the residual signs and changes the estimator. This is
%       supported only in a full model or a single reduced block.
%     'final'   [] or true (default): perform Step 2. false: return Step 1.
%     'alpha'   [] or 1 only: Ridge (squared L2 distance). For the Lasso
%       or Elastic Net, use mtmpinv. There is no external solver option.
%     'cond_tolerance'   Relative cutoff for the reported condition
%       numbers (default [] uses 1e-14). Distinct from the rank cutoff.
%     'Z', 'rcond', 'scale', 'C'   Passed to CLSPL2 for each fit. Z is
%       a conformable projector (default identity). rcond is the relative
%       singular-value cutoff ([] or false: sqrt(max(nonzero rows, number
%       of columns)*eps); true: tolerance; numeric: [0,1)). scale = true
%       equilibrates columns and selects the minimum norm in the scaled
%       coordinates (default false). C would add constraint rows; there
%       are no extra RHS entries for them in this interface. The supplied
%       options must conform to each block. 'm', 'p' and 'b' are derived
%       and ignored if supplied. 'problem' is fixed at 'ap'.
%
%   Details and limitations
%     For r = 1 the design is A = [C S; M 0] with b = [br; bc; b_val].
%     Step 1 minimizes ||b - A_k*z||_2 on the retained singular directions,
%     subject to the bounds and slack signs. Step 2 picks the solution
%     closest in squared L2 distance to the unbounded pseudoinverse fit
%     at the same fitted vector. With default Z and scale this selects
%     the minimum-norm solution. An 'optimal' status need not imply zero
%     residual. Only bounds and slack signs are exact.
%
%     Reduced sweeps start from the minimum-norm table of the totals.
%     Insert the mean of each observed cell and clip to the bounds. For
%     each block, subtract the other blocks' current contributions to its
%     totals and fit its cells and known values. With r = 1 and no loss of
%     needed rank in a block this approaches a full least-squares fit.
%     With multiple solutions it need not select the full minimum-norm
%     fit. Blockwise rank cutoffs can also change the objective.
%
%     A cell's tolerance is tolerance*s + 30*eps*max(norm(b),max(abs(X(:)))).
%     Here s is the larger of the cell magnitude and the smallest equation
%     scale |b_k| + sum|x| among its row, column and known values. Divide
%     each cell's absolute change by its tolerance and take the maximum.
%     During steady contraction by q (0.5 <= q < 1), multiply this by
%     max(1,q/(1-q)) to allow for the remaining error. Extrapolate along
%     a steadily shrinking step and clip to the bounds. Undo a jump if the
%     next sweep moves more than the preceding sweep. A sweep immediately
%     after a jump cannot declare convergence.
%
%     The residual check compares each total and known value with
%     sqrt(tolerance) times its equation scale plus four times the sum of
%     its cells' tolerances. It checks the returned table after symmetry;
%     the warning about unmet equations concerns the table before symmetry.
%     Dense designs and projectors make memory a limit on large full fits.
%     The backend's sensitivity bands and bootstrap tests are heuristic.
%
%   Return value (struct)
%     full       true for one full fit; false for a reduced fit.
%     model      Full CLSPL2 struct or a cell array of last-sweep fits in
%                row-block order. These precede symmetry and replacement.
%                model.rho is the retained-system residual of Step 1 when
%                final is true; model.residual uses the original design.
%                model.status gives the Step 1 and Step 2 outcomes.
%     x          Returned m-by-p table.
%     replaced   Logical m-by-p mask of cells actually replaced.
%     sweeps     Number of block sweeps ([] for a full model).
%     converged  Reduced: the sweeps settled, no final block had a failed
%                bounded Step 1 and no cell was replaced. [] for full.
%     check      Reduced: check.change is the scaled stopping criterion
%                (<= 1: settled); check.residual is the largest scaled
%                equation residual (<= 1: met; NaN after replacement).
%                An inconsistent table can settle with residual > 1.
%                [] for a full model.
%
%   Errors and warnings
%     mtmpinvl2:input indicates malformed table data or options.
%     mclspl2:input indicates an invalid backend option or system.
%     mtmpinvl2:warn reports ignored S, an exhausted sweep limit or an
%       unmet equation at a settled table whose two grand totals agree
%       within the smallest total tolerance. Increase sweep_limit for
%       unsettled sweeps; compare conflicts with the full fit. Disagreeing
%       grand totals alone do not trigger the unmet-equation warning.
%     mclspl2:warn reports backend warnings. 'bvls fallback' is a verified
%       continuation. A failed Step 2 falls back to the Step 1 estimate;
%       this alone does not trigger replace_value. See help clspl2.
%
%   Examples
%     % Full fit: bounds hold even when the totals are inconsistent.
%     f = tmpinvl2('b_row',[1 10 10], 'b_col',[1 10 11], 'bounds',[0 Inf]);
%     disp([f.model.rho f.model.residual])       % both about 0.4082
%
%     % Known cells in row-major order. Cell (2,1) is column 3.
%     E = eye(4);
%     f = tmpinvl2('b_row',[3 7], 'b_col',[4 6], 'M',E(3,:), 'b_val',3);
%     disp(f.x)                                 % [1 2; 3 4]
%
%     % Soft versus exact diagonal zeros under incompatible totals.
%     opt = {'b_row',[10 1 1], 'b_col',[10 1 1], 'bounds',[0 Inf]};
%     soft = tmpinvl2(opt{:}, 'zero_diagonal',true);
%     hard = tmpinvl2(opt{:}, 'zero_diagonal','exact');
%     disp([diag(soft.x) diag(hard.x)])         % first row: [3.2 0]
%
%     % Reduced fit: a known diagonal spanning eight orders of magnitude.
%     d = [1e8; 1; 1; 1]; E = eye(16);
%     f = tmpinvl2('b_row',d, 'b_col',d, 'M',E(1:5:16,:), 'b_val',d, ...
%                  'bounds',[0 Inf], 'reduced',[3 3]);
%     disp([f.sweeps f.converged f.check.change f.check.residual])
%     disp(diag(f.x)./d)                        % near 1 in every row
%
%     % Impose an upper bound on (1,2) and fix (2,1) by row-major index.
%     B = repmat([0 Inf],4,1); B(2,:) = [0 2]; B(3,:) = [1 1];
%     f = tmpinvl2('b_row',[3 3], 'b_col',[2 4], 'bounds',B);
%     disp(f.x)                                 % [1 2; 1 2]
%
%     % Inspect backend diagnostics before any averaging or replacement.
%     f = tmpinvl2('b_row',[1 10 10], 'b_col',[1 10 11], 'bounds',[0 Inf]);
%     s = clspl2_summary(f.model);
%     disp(s.status.final)                      % optimal despite misfit
%     disp([s.rank s.rho s.residual])
%
%     % Averaging can violate an asymmetric bound; both cells are marked.
%     B = repmat([0 Inf],9,1); B(2,:) = [0 0.1];
%     f = tmpinvl2('b_row',[3 5 4], 'b_col',[3 5 4], ...
%                  'bounds',B, 'symmetric',true);
%     disp(f.replaced)                          % (1,2) and (2,1)
%
%   Reference
%     Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
%     Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
%     Mathematics 13(21), 3476. https://doi.org/10.3390/math13213476
%
%   See also CLSPL2, CLSPL2_SUMMARY, CLSPL2_CORR, CLSPL2_TTEST.
d = struct('S', [], 'M', [], 'b_row', [], 'b_col', [], 'b_val', [], ...
           'i', 1, 'j', 1, 'zero_diagonal', false, 'reduced', [], ...
           'symmetric', false, 'bounds', [], 'replace_value', NaN, ...
           'tolerance', sqrt(eps), 'iteration_limit', 50, 'r', 1, ...
           'final', [], 'alpha', [], 'cond_tolerance', [], ...
           'slack_sign', [], 'sweep_limit', 100);
[o, kw] = parse_(d, varargin);
if isempty(o.tolerance), o.tolerance = sqrt(eps); end % [] is the default
if ~(isscalar(o.symmetric) && (islogical(o.symmetric) || ...
        (isnumeric(o.symmetric) && isreal(o.symmetric) && ...
         (o.symmetric == 0 || o.symmetric == 1))))     % 'no' is not false
    error('mtmpinvl2:input', 'symmetric must be true or false.');
end
symmetric = logical(o.symmetric);
if ~isempty(o.replace_value) && ~(isnumeric(o.replace_value) && ...
        isreal(o.replace_value) && isscalar(o.replace_value))
    error('mtmpinvl2:input', 'replace_value must be empty, NaN or a number.');
end
% real numeric data (a complex value was rejected as "not a numeric vector")
for nm = {'S', 'M', 'b_row', 'b_col', 'b_val'}
    v = o.(nm{1});
    if isnumeric(v) && ~isreal(v)
        error('mtmpinvl2:input', '%s must be real, not complex.', nm{1});
    end
end
% (m), (p) Dimensions of the table from the totals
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
if m * p > 2147483647                                  % as in rtmpinv
    error('mtmpinvl2:input', ['i and j are too large: the table would ' ...
          'have more than %d cells.'], 2147483647);
end
lohi = bounds_(o.bounds, m * p);                       % (m*p) x 2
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
        (isnumeric(o.zero_diagonal) && isreal(o.zero_diagonal) && ...
         (o.zero_diagonal == 0 || o.zero_diagonal == 1)))
    zd = logical(o.zero_diagonal);
else
    error('mtmpinvl2:input', 'zero_diagonal must be true, false or ''exact''.');
end
if any(isfinite(lohi(:))), bnd = lohi; else, bnd = []; end
% (S), (M), (b_val) Process the parameters and assert conformity
S = o.S;
if ~isequal(S, [])
    if ~((isnumeric(S) || islogical(S)) && ismatrix(S))
        error('mtmpinvl2:input', 'S must be a numeric matrix.');
    end
    S = full(double(S));
    n_rows = numel(b_row) + numel(b_col);
    if size(S, 1) ~= n_rows
        error('mtmpinvl2:input', 'S must have %d rows.', n_rows);
    end
    if ~all(S(:) == -1 | S(:) == 0 | S(:) == 1) || ...
            max([sum(abs(S), 1), 0]) > 1 || max([sum(abs(S), 2); 0]) > 1
        error('mtmpinvl2:input', 'S must be a zero-padded subset of +-I.');
    end
    if size(S, 2) == 0, S = []; end                    % no slack columns
end
M = o.M; b_val = o.b_val;
if ~isequal(M, [])
    if isequal(b_val, [])
        error('mtmpinvl2:input', 'Both M and b_val must be defined.');
    end
    if ~((isnumeric(M) || islogical(M)) && ismatrix(M))
        error('mtmpinvl2:input', 'M must be a numeric matrix.');
    end
    M = full(double(M));
    if size(M, 2) ~= m * p
        error('mtmpinvl2:input', 'M must have exactly %d columns.', m * p);
    end
end
if ~isequal(b_val, [])
    if isequal(M, [])
        error('mtmpinvl2:input', 'Both M and b_val must be defined.');
    end
    if ~(isnumeric(b_val) || islogical(b_val))
        error('mtmpinvl2:input', 'b_val must be a numeric vector.');
    end
    b_val = full(double(b_val(:)));
    if ~all(isfinite(b_val))
        error('mtmpinvl2:input', 'b_val must not contain inf or NaN.');
    end
    if size(M, 1) ~= numel(b_val)
        error('mtmpinvl2:input', ['M and b_val must have the same number ' ...
              'of rows: %d vs %d.'], size(M, 1), numel(b_val));
    end
else
    M = []; b_val = zeros(0, 1);
end
clsp_args = [{'tolerance', o.tolerance, 'iteration_limit', ...
              o.iteration_limit, 'r', o.r, 'final', o.final, 'alpha', ...
              o.alpha, 'cond_tolerance', o.cond_tolerance}, kw];
% a fit whose bounded Step 1 kept the last feasible point
fail_ = @(mod) strncmp(mod.status.step1, 'not converged', 13);

if isempty(o.reduced)
    % (result) Full model: one CLSP fit
    if isempty(o.slack_sign), ss = ~isempty(S); else, ss = o.slack_sign; end
    model = clspl2('problem', 'ap', 'b', [b_row; b_col; b_val], 'S', S, ...
                   'M', M, 'm', m, 'p', p, 'i', i, 'j', j, ...
                   'zero_diagonal', zd, 'bounds', bnd, 'slack_sign', ss, ...
                   clsp_args{:});
    x = model.x;
    tol = model.tolerance;
    rep = repmat(fail_(model), m, p);
    is_full = true; sweeps = []; converged = []; check = [];
else
    % (result) Reduced model: block-coordinate sweeps
    red = o.reduced;
    if ~(isnumeric(red) && isreal(red) && numel(red) == 2 && ...
            all(isfinite(red(:))) && all(red(:) >= 1) && ...
            all(red(:) == round(red(:))))
        error('mtmpinvl2:input', ['reduced must be a pair of whole numbers ' ...
              '(rows, columns), each >= 3.']);
    end
    if any(red < 3)
        error('mtmpinvl2:input', ['Each reduced block must be at least ' ...
              '(3, 3), i.e. 2x2 data blocks.']);
    end
    red = min(double(red(:)).', 2147483647);
    if i ~= 1 || j ~= 1
        error('mtmpinvl2:input', ['Grouped totals (i, j > 1) are not ' ...
              'supported in the reduced model.']);
    end
    % r > 1 only with one block (the full model): the residual-sign
    % refinement builds the slacks of a block from the residuals of that
    % block, which change between the block updates, so that the sweeps do
    % not minimize a common objective (a 4x4 table with unit totals, a known
    % unit diagonal and x >= 0, whose only solution is the identity, gave
    % 0.625 on the diagonal with reduced = [3 3], r = 2 and every block
    % 'optimal'); an invalid r is left to CLSP (mclspl2:input)
    if isnumeric(o.r) && isscalar(o.r) && isreal(o.r) && isfinite(o.r) && ...
            o.r > 1 && (m > red(1) - 1 || p > red(2) - 1)
        error('mtmpinvl2:input', ...
              ['r > 1 (the residual-sign refinement) is not ' ...
               'supported in the reduced model with more than one block; ' ...
               'use r = 1 or the full model.']);
    end
    sweep_limit = min(whole_(o.sweep_limit, 'sweep_limit'), 2147483647);
    m_sub = red(1) - 1; p_sub = red(2) - 1;
    % the soft zero diagonal as known zeros (the block fits do not add it)
    if zd
        M_diag = zeros(min(m, p), m * p);
        for k = 1:min(m, p), M_diag(k, (k - 1) * p + k) = 1; end
        M = [M; M_diag]; b_val = [b_val; zeros(min(m, p), 1)];
    end
    % (cells), (vals) Cell and value of every model row, repeated cells
    % kept as separate rows; (X_true) their mean, used only as a start
    cells = zeros(0, 1); vals = zeros(0, 1);
    if ~isempty(M)
        near0 = abs(M) <= 1e-8; near1 = abs(M - 1) <= 1e-8 + 1e-5;
        if ~(all(near0(:) | near1(:)) && all(sum(near1, 2) == 1))
            error('mtmpinvl2:input', ['M must consist of rows of the ' ...
                  'identity matrix in the reduced model.']);
        end
        [~, cells] = max(near1, [], 2);
        cells = cells(:); vals = b_val;
    end
    n_obs = accumarray(cells, 1, [m * p, 1]);
    s_obs = accumarray(cells, vals, [m * p, 1]);
    X_true = NaN(m * p, 1);
    X_true(n_obs > 0) = s_obs(n_obs > 0) ./ n_obs(n_obs > 0);
    X_true = reshape(X_true, p, m).';
    r_obs = floor((cells - 1) / p) + 1; c_obs = mod(cells - 1, p) + 1;
    % (f_b) Size of the totals and known values, for the rounding floor of
    % the stopping rule and of the check
    f_b = norm_([b_row; b_col; vals]);
    if ~isempty(S)
        warning('mtmpinvl2:warn', ...
                'User-provided S is ignored in the reduced model.');
    end
    % (x_lb), (x_ub) Bounds on the cells
    x_lb = reshape(lohi(:, 1), p, m).'; x_ub = reshape(lohi(:, 2), p, m).';
    % (x) Start: the minimum-norm table of the totals, with the known values
    % inserted and clipped to the bounds
    shift = (sum(b_col) - sum(b_row)) / (m + p);      % LS shift of totals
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
    % (x) Block-coordinate (Gauss-Seidel) sweeps on the full problem
    steps = {};                                        % changes since a jump
    keep = [];                                         % (x, change) before
    q_s = [NaN, 0];                                    % last steady q, sweep
    wait = 0;                                          % no jump before it
    done = false;                                      % the rule was met
    f_q = 1;                                           % q/(1 - q), at least 1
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
            if ~isempty(cells)
                inb = ismember(r_obs, rs) & ismember(c_obs, cs);
                if any(inb)                            % the original rows
                    loc = (r_obs(inb) - rs(1)) * numel(cs) + ...
                          (c_obs(inb) - cs(1)) + 1;
                    b_sub = [b_sub; vals(inb)];        %#ok<AGROW>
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
        % every cell within tol of its own scale (normwise, tol*max|x|
        % stopped a 4x4 table with a cell of 1e8 and a known unit diagonal
        % after 22 sweeps at 0 to 0.22 on the diagonal, while the unit cells
        % still moved by 0.5 per sweep), in units of its tolerance (<= 1:
        % settled); an all-zero table stops at once
        tol = tmp.tolerance;                           % validated double
        t_x = tol * scale_(x, b_row, b_col, cells, vals);
        fl_x = floor_(x, f_b);
        change = ratio_(abs(x - x_prev), t_x, fl_x);
        % a pending extrapolation (below) is kept if the sweep from it
        % changed the table less than the sweep before it; otherwise the
        % table before it is restored (early sweeps are not yet in their
        % asymptotic contraction) and no extrapolation follows for 10
        % sweeps; a kept one does not end the sweeps (a sweep from it can
        % barely move a cell that the next sweep moves 60 times as much)
        jumped = ~isempty(keep);
        if jumped
            if change > keep.change
                x = keep.x; change = keep.change;
                steps = {}; keep = []; wait = n_sweep + 10;
                continue;
            end
            keep = []; steps = {};
        end
        % (q) A steady contraction of the last three sweeps: with q close
        % to 1, a change within tolerance can leave an error of
        % change*q/(1 - q), so that the rule asks for that estimate; the
        % last steady q counts for 10 sweeps (the ratios of a slow
        % contraction fluctuate, and an extrapolation restarts the steps)
        steps{end + 1} = x - x_prev;                   %#ok<AGROW>
        steps = steps(max(1, numel(steps) - 2):end);
        qn = contraction_(steps, t_x + fl_x);
        if ~isnan(qn), q_s = [qn, n_sweep]; end
        if n_sweep - q_s(2) < 10, q_e = q_s(1); else, q_e = NaN; end
        if ~isnan(q_e), f_q = max(1, q_e / (1 - q_e)); else, f_q = 1; end
        if change * f_q <= 1 && ~jumped
            done = true;
            break;
        end
        % (x) Extrapolation of the steady contraction: the error decays as
        % q^k along the last step, and x + q/(1 - q)*(x - x_prev), clipped
        % to the bounds, skips its tail; the next sweep starts from it, and
        % the one after it decides convergence
        if ~isnan(qn) && n_sweep >= wait && n_sweep + 1 < sweep_limit
            keep = struct('x', x, 'change', change);
            x = min(max(x + qn / (1 - qn) * steps{end}, x_lb), x_ub);
        end
    end
    if ~done
        % with the factor of a slow contraction
        if f_q > 1
            slow = sprintf('; times q/(1 - q) = %.3g of a slow contraction, %.3e', ...
                           f_q, change * f_q);
        else
            slow = '';
        end
        warning('mtmpinvl2:warn', '%s', sprintf(['Reduced model: the block ' ...
                'sweeps did not converge in %d sweeps (largest change of ' ...
                'a cell %.3e times its tolerance%s); increase ' ...
                'sweep_limit.'], n_sweep, change, slow));
    end
    % (check) Every total and known value of the full table; a settled
    % sweep can still be far from the fit if the sweeps contract slowly or
    % if known values or bounds conflict with the totals. Totals that
    % disagree cannot be met by any table (their least-squares fit misses
    % them, as in the full model), so that they are only reported in
    % result.check
    [chk_res, agree] = check_(x, b_row, b_col, cells, vals, tol, f_b);
    if done && agree && chk_res > 1
        warning('mtmpinvl2:warn', '%s', sprintf(['Reduced model: after %d ' ...
                'sweeps, a total or known value of the table is unmet by ' ...
                '%.3e times its tolerance, although the row and column ' ...
                'totals agree (known values or bounds that conflict with ' ...
                'the totals, or sweeps that stopped far from the fit); ' ...
                'compare with the full model.'], n_sweep, chk_res));
    end
    is_full = false; sweeps = n_sweep;
    % the sweeps settled and every block fit of the last sweep converged
    % (set to false below if a cell is replaced)
    converged = done && ~any(rep(:));
    check = struct('change', change * f_q, 'residual', chk_res);
end
% (x) Symmetrize the table after the fit
if symmetric
    if m ~= p
        error('mtmpinvl2:input', ...
              'symmetric = true requires a square matrix (m == p).');
    end
    x = 0.5 * (x + x.');
    % the residual of the returned table (the warning above concerns the
    % sweeps: the symmetrization can miss a known value whose mirror cell
    % differs, as in the full model)
    if ~is_full
        check.residual = check_(x, b_row, b_col, cells, vals, tol, f_b);
    end
end
% (result) Replace non-converged and out-of-bound values
xv = reshape(x.', [], 1);
rv = reshape(rep.', [], 1) | (xv < lohi(:, 1) - tol) | ...
     (xv > lohi(:, 2) + tol);
rep = reshape(rv, p, m).';
if symmetric, rep = rep | rep.'; end                   % mirrored cells
if isempty(o.replace_value)
    rep(:) = false;
else
    x(rep) = o.replace_value;
end
% a replaced cell is not a settled one
if ~is_full && any(rep(:))
    converged = false;
    check.residual = NaN;
end
result = struct('full', is_full, 'model', {model}, 'x', x, 'replaced', rep, ...
                'sweeps', sweeps, 'converged', converged, 'check', check);
end

function [o, kw] = parse_(d, args)
% name-value pairs (exact names, else case-insensitive if unique: 'm' and
% 'M' differ); the options C, Z, rcond and scale are passed to clspl2 (kw),
% m, p and b are ignored (set by tmpinvl2), problem is an error
o = d;
if mod(numel(args), 2) ~= 0
    error('mtmpinvl2:input', 'tmpinv: options must be name-value pairs.');
end
own = fieldnames(d);
pass = {'C'; 'Z'; 'rcond'; 'scale'};
skip = {'m'; 'p'; 'b'};
names = [own; pass; skip; {'problem'}];
kw = {};
for k = 1:2:numel(args)
    name = args{k};
    if ~ischar(name)
        error('mtmpinvl2:input', 'tmpinv: option names must be strings.');
    end
    hit = find(strcmp(names, name), 1);
    if isempty(hit)
        hit = find(strcmpi(names, name));
        if numel(hit) ~= 1, hit = []; end
    end
    if isempty(hit)
        error('mtmpinvl2:input', 'tmpinv: unknown option ''%s''.', name);
    end
    nm = names{hit};
    if hit <= numel(own)
        o.(nm) = args{k + 1};
    elseif any(strcmp(pass, nm))
        kw = [kw, {nm, args{k + 1}}];                  %#ok<AGROW>
    elseif strcmp(nm, 'problem')
        error('mtmpinvl2:input', ['option problem is set by tmpinvl2 ' ...
              '(problem = ''ap'') and cannot be passed.']);
    end                                                % m, p, b: ignored
end
end

function v = vec_(v, name)
% a real vector, or a matrix of one row or column
if ~((isnumeric(v) || islogical(v)) && isreal(v))
    error('mtmpinvl2:input', '%s must be a numeric vector.', name);
end
if ~ismatrix(v) || min(size(v)) > 1
    error('mtmpinvl2:input', ['%s must be a vector (or a matrix of one ' ...
          'row or column), got shape (%s).'], name, ...
          strjoin(arrayfun(@num2str, size(v), 'UniformOutput', false), ', '));
end
v = full(double(v(:)));
end

function v = whole_(v, name)
% a scalar, finite, positive whole number
if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= 1 && ...
        v == round(v))
    error('mtmpinvl2:input', '%s must be a positive whole number.', name);
end
v = full(double(v));
end

function lohi = bounds_(bounds, n)
% an n x 2 matrix of [low high] (NaN, -Inf/Inf: an unbounded side)
if isequal(bounds, [])
    lohi = [-Inf(n, 1), Inf(n, 1)];
    return;
end
if (isnumeric(bounds) || islogical(bounds)) && ~isreal(bounds)
    error('mtmpinvl2:input', 'bounds must be real, not complex.');
end
if isnumeric(bounds) && isempty(bounds)               % e.g. zeros(0, 2)
    error('mtmpinvl2:input', ['Bounds length 0 does not match number of ' ...
          'variables %d.'], n);
end
if ~((isnumeric(bounds) || islogical(bounds)) && ismatrix(bounds) && ...
        size(bounds, 2) == 2)
    error('mtmpinvl2:input', ['bounds must be empty, a [low high] pair or ' ...
          'an (m*p) x 2 matrix of [low high] pairs.']);
end
if size(bounds, 1) ~= 1 && size(bounds, 1) ~= n
    error('mtmpinvl2:input', ['Bounds length %d does not match number of ' ...
          'variables %d.'], size(bounds, 1), n);
end
lohi = repmat(full(double(bounds)), n / size(bounds, 1), 1);
lo = lohi(:, 1); hi = lohi(:, 2);
lo(isnan(lo)) = -Inf; hi(isnan(hi)) = Inf;
if any(lo > hi) || any(lo == Inf) || any(hi == -Inf)
    error('mtmpinvl2:input', 'bounds must satisfy low <= high.');
end
lohi = [lo, hi];
end

function s = norm_(v)
% ||v||_2, scaled by max|v| (no overflow above 1.3e154 or underflow below
% 1e-154); 0 for an empty or all-zero v
s = max([abs(v(:)); 0]);
if s > 0, s = s * sqrt(sum((v(:) / s) .^ 2)); end
end

function [row, col, val] = terms_(x, b_row, b_col, cells, vals)
% the terms |b_k| + sum |x_ij| of the row totals, the column totals and the
% known values (row-major cells, values vals) of x
a = abs(x); ar = reshape(a.', [], 1);
row = abs(b_row) + sum(a, 2); col = abs(b_col) + sum(a, 1).';
val = abs(vals) + ar(cells);
end

function e = residuals_(x, b_row, b_col, cells, vals)
% the residuals of the row totals, the column totals and the known values
xr = reshape(x.', [], 1);
e = [sum(x, 2) - b_row; sum(x, 1).' - b_col; xr(cells) - vals];
end

function s = scale_(x, b_row, b_col, cells, vals)
% the scale of each cell for the stopping rule of the sweeps:
% max(|x_ij|, the smallest terms of its row, column and known values). A
% cell enters its row, its column and its known values; a change within
% tolerance of the smallest of them meets each of them to its own scale.
% Cells that tend to 0 keep the scale of their row or column.
[row, col, val] = terms_(x, b_row, b_col, cells, vals);
s = min(row + zeros(1, numel(col)), col.' + zeros(numel(row), 1));
if ~isempty(cells)                                     % repeated: smallest
    s_val = accumarray(cells, val, [numel(x), 1], @min, Inf);
    s = min(s, reshape(s_val, size(x, 2), size(x, 1)).');
end
s = max(abs(x), s);
end

function f = floor_(x, f_b)
% the rounding floor 30*eps*max(||b||_2, max|x|) of the sweeps (the floor
% of the row check of CLSP); it scales with the units and is 0 for an
% all-zero table
f = 30 * eps * max([f_b; abs(x(:)); 0]);
end

function r = ratio_(d, t, fl)
% max d_k/(t_k + fl), the largest change or residual d in units of its
% tolerance t + fl (0 for none, Inf for a nonzero d with a zero tolerance)
tl = t + fl;
ok = ~isnan(tl) & tl > 0;
q = zeros(size(d));
q(ok) = d(ok) ./ tl(ok);
q(~ok & ~isnan(d) & d > 0) = Inf;
r = max([q(:); 0]);
end

function q = contraction_(steps, t)
% the factor q by which the last three steps of the sweeps contract, or NaN
% if they do not contract steadily. Each step is measured by the root mean
% square of its cells in units of their tolerances t (of the last sweep);
% q is steady if 0.5 <= q < 1 and the two ratios differ by at most
% 0.25*(1 - q), which bounds the error of q/(1 - q) by about a quarter.
q = NaN;
if numel(steps) < 3, return; end
ok = ~isnan(t) & t > 0;
c = zeros(1, 3);
for k = 1:3
    v = zeros(size(t));
    v(ok) = steps{k}(ok) ./ t(ok);
    c(k) = sqrt(mean(v(:) .^ 2));
end
if any(isnan(c)) || c(1) <= 0 || c(2) <= 0, return; end
q3 = c(3) / c(2); q1 = c(2) / c(1);
if 0.5 <= q3 && q3 < 1 && abs(q3 - q1) <= 0.25 * (1 - q3), q = q3; end
end

function [res, agree] = check_(x, b_row, b_col, cells, vals, tol, f_b)
% the largest residual of a total or known value of x in units of its
% tolerance (<= 1: met; NaN for a cell of NaN) and whether the row and
% column totals agree. The tolerance of an equation is sqrt(tol)*(its
% terms), as the row check of CLSP, plus 4 times the tolerances of the
% stopping rule of its cells, 4*sum(tol*s_ij + floor): a settled cell lies
% within about one of them of the fit, or within q/(1 - q) <= 4 of them if
% its own contraction q <= 0.8 is slower than the one measured. The totals
% agree if their sums differ by at most the smallest tolerance of a total.
[row, col, val] = terms_(x, b_row, b_col, cells, vals);
t_x = 4 * (tol * scale_(x, b_row, b_col, cells, vals) + floor_(x, f_b));
tr = reshape(t_x.', [], 1);
tol_k = [sqrt(tol) * row + sum(t_x, 2); sqrt(tol) * col + sum(t_x, 1).'; ...
         sqrt(tol) * val + tr(cells)];
e = abs(residuals_(x, b_row, b_col, cells, vals));
agree = abs(sum(b_row) - sum(b_col)) <= ...
        min(tol_k(1:numel(b_row) + numel(b_col)));
if any(isnan(e)), res = NaN; else, res = ratio_(e, tol_k, 0); end
end
