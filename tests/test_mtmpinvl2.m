function test_mtmpinvl2()
%TEST_MTMPINVL2 Regression and acceptance tests of mtmpinvl2 1.1.0 (MATLAB
%   and GNU Octave): a port of the tests of rtmpinv 3.1.0 (itself ported
%   from the tests of pytmpinv 5.1.0) at alpha = 1, with the regressions of
%   rtmpinv 3.0.1 and 3.1.0 and the MATLAB-specific input checks. The
%   references are computed in the tests with base MATLAB and clspl2 only.
%   The tests whose expectations depend on the data (sweep counts,
%   convergence, warnings) use the frozen inputs of fixtures_mtmpinvl2.m (the
%   fixtures of TMPinv.jl 1.0.0); the others draw their tables with rng and
%   hold for any data. Requires mclspl2 on the path (a sibling folder is
%   added automatically).
here = fileparts(fileparts(mfilename('fullpath')));
path0 = path;
addpath(here); addpath(fullfile(here, 'tests'));
sibling = fullfile(fileparts(here), 'mclspl2');
if exist(sibling, 'dir'), addpath(sibling); end
w0 = warning('off', 'mclspl2:warn'); w1 = warning('off', 'mtmpinvl2:warn');
s0 = rng; mock_off_();
cleanup = onCleanup(@() restore_(path0, w0, w1, s0)); %#ok<NASGU>
run_tests_();
end

function run_tests_()
F = fixtures_mtmpinvl2();
n = 0; fails = {};
    function check(cond, name)
        n = n + 1;
        if ~(islogical(cond) || isnumeric(cond)) || isempty(cond) || ...
                ~all(cond(:))
            fails{end + 1} = name;
        end
    end
TOL = 1e-8;
X_AP = [.50 .25 .25; .25 4.75 5.0; .25 5.0 4.75];       % known AP case
B_ROW = sum(X_AP, 2); B_COL = sum(X_AP, 1).';          % [1 10 10]
X_AP_NN = [0 .5 .5; .5 4.75 4.75; .5 4.75 4.75];       % min-norm, x >= 0
I16 = eye(16); M4 = I16([1 6 11 16], :);               % the 4 x 4 diagonal
D8 = diag([1e8 1 1 1]);                                % mixed scales

% 0. Backend under test
r = tmpinvl2('b_row', B_ROW, 'b_col', B_COL, 'bounds', [0 Inf]);
check(isfield(r.model.status, 'retry') && islogical(r.model.status.polish), ...
      '0 mclspl2 1.1.0 (retry, logical polish)');

% 1. Full model with known totals
res = tmpinvl2('b_row', B_ROW, 'b_col', B_COL);
A = ap_matrix_(3, 3);
check(res.full && isstruct(res.model) && isequal(size(res.x), [3 3]) && ...
      ~any(res.replaced(:)), '1 full model');
check(close_(vecr_(res.x), min_norm_(A, [B_ROW; B_COL])), '1 min-norm');
check(abs(res.x(1, 1) + 5 / 3) < TOL, '1 negative cell');
check(close_(sum(res.x, 2), B_ROW) && close_(sum(res.x, 1).', B_COL), ...
      '1 totals');
check(strcmp(res.model.status.step1, 'converged') && ...
      strcmp(res.model.status.rho, 'pinv'), '1 status');
check(isempty(res.sweeps) && isempty(res.converged) && isempty(res.check) && ...
      all(isfield(res, {'converged', 'check'})), '1 no sweeps');

res = tmpinvl2('b_row', B_ROW, 'b_col', B_COL, 'bounds', [0 Inf]);
check(close_(res.x, X_AP_NN) && min(res.x(:)) >= 0, '2 non-negative');
check(close_(sum(res.x, 2), B_ROW) && close_(sum(res.x, 1).', B_COL), ...
      '2 totals');
check(conv_(res.model) && strcmp(res.model.status.rho, 'bvls') && ...
      isequal(find(res.model.fixed), 1) && res.model.residual < TOL && ...
      ~any(res.replaced(:)), '2 status');

% zero totals with x >= 0 are not replaced (the exact table)
res = tmpinvl2('b_row', [0 5.5], 'b_col', [0 5.5], 'bounds', [0 Inf]);
check(~any(res.replaced(:)) && strcmp(res.model.status.step1, 'converged') && ...
      close_(res.x, [0 0; 0 5.5], 1e-12), '3 zero totals');

for seed = 0:4                                         % random tables
    X = table_(seed, 6, 7);
    res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf]);
    check(min(res.x(:)) >= 0 && conv_(res.model) && ...
          close_(sum(res.x, 2), sum(X, 2), 1e-7) && ...
          close_(sum(res.x, 1), sum(X, 1), 1e-7) && ...
          res.model.residual < 1e-7, sprintf('4 random table %d', seed));
end

X = table_(11, 5, 5); hi = max(X(:));                  % upper bounds
res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 hi]);
check(min(res.x(:)) >= 0 && max(res.x(:)) <= hi && ...
      close_(sum(res.x, 2), sum(X, 2), 1e-7), '5 upper bound, feasible');
res = tmpinvl2('b_row', B_ROW, 'b_col', B_COL, 'bounds', [0 4.6]);
ref = bounded_ls_(ap_matrix_(3, 3), [B_ROW; B_COL], zeros(9, 1), ...
                  4.6 * ones(9, 1));
check(min(res.x(:)) >= 0 && max(res.x(:)) <= 4.6 && ref.res > 0.1 && ...
      abs(res.model.rho - ref.res) < 1e-8 && ...
      abs(res.model.residual - ref.res) < 1e-7 && conv_(res.model), ...
      '5 upper bound, infeasible');

X = table_(12, 4, 5); v = vecr_(X);                    % per-cell bounds
lohi = [zeros(20, 1), v + 0.1]; lohi(4, :) = [v(4) v(4)];
res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', lohi);
xr = vecr_(res.x);
check(all(xr >= lohi(:, 1)) && all(xr <= lohi(:, 2)) && xr(4) == v(4) && ...
      close_(sum(res.x, 2), sum(X, 2), 1e-7) && conv_(res.model), ...
      '6 per-cell bounds');

for seed = 0:5                                         % canonical system
    rng(100 + seed);
    m = 4; p = 5; E = eye(m * p); idx = randperm(m * p, 3);
    M = E(idx, :);
    b_row = 1 + 3 * rand(m, 1); b_col = 1 + 3 * rand(p, 1);  % inconsistent
    b_val = randn(3, 1);
    lb = -rand(m * p, 1); lb(rand(m * p, 1) >= 0.8) = -Inf;
    ub = 0.2 + 0.8 * rand(m * p, 1); ub(rand(m * p, 1) >= 0.5) = Inf;
    A = [ap_matrix_(m, p); M]; b = [b_row; b_col; b_val];
    ref = bounded_ls_(A, b, lb, ub);
    ok = true;
    for final = [false true]
        res = tmpinvl2('b_row', b_row, 'b_col', b_col, 'M', M, ...
                       'b_val', b_val, 'bounds', [lb ub], 'final', final);
        x = vecr_(res.x);
        ok = ok && all(x >= lb) && all(x <= ub) && ...
             close_(res.model.A, A, 0) && ...
             abs(norm(b - A * x) - ref.res) < 1e-8 && ...
             close_(A * x, A * ref.z, 1e-6);
        if final
            ok = ok && abs(res.model.rho - ref.res) < 1e-8 && conv_(res.model);
        end
    end
    check(ok, sprintf('7 canonical system %d', seed));
end

% 2. Known values, symmetry, zero diagonal and grouped totals
X = table_(21, 5, 6); rng(21); idx = randperm(30, 8); E = eye(30);
M = E(idx, :); xv = vecr_(X); b_val = xv(idx);
for bounds = {[], [0 Inf]}
    res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'M', M, ...
                   'b_val', b_val, 'bounds', bounds{1});
    xr = vecr_(res.x);
    check(close_(xr(idx), b_val, 1e-7) && ...
          close_(sum(res.x, 2), sum(X, 2), 1e-7) && ...
          isequal(size(res.model.A), [11 + 8, 30]), '8 known values');
end
check(min(res.x(:)) >= 0, '8 known values, x >= 0');
check(throws_(@() tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), ...
                           'M', M), 'b_val') && ...
      throws_(@() tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), ...
                           'M', M(:, 1:29), 'b_val', b_val), 'columns'), ...
      '8 known values, errors');

X = table_(31, 5, 5); X = (X + X') / 2;
res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf], ...
               'symmetric', true);
check(isequal(res.x, res.x.') && min(res.x(:)) >= 0 && ...
      close_(sum(res.x, 2), sum(X, 2), 1e-7) && ~any(res.replaced(:)), ...
      '9 symmetric');
check(throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 1 1], ...
                           'symmetric', true), 'square'), '9 square');

kw = {'b_row', [10 1 1], 'b_col', [10 1 1], 'bounds', [0 Inf]};
soft = tmpinvl2(kw{:}, 'zero_diagonal', true);         % soft rows
exact = tmpinvl2(kw{:}, 'zero_diagonal', 'exact');     % lo = hi = 0
check(abs(soft.x(1, 1) - 3.2) < 1e-7 && size(soft.model.A, 1) == 6 + 3, ...
      '10 soft zero diagonal');
check(all(diag(exact.x) == 0) && min(exact.x(:)) >= 0 && ...
      size(exact.model.A, 1) == 6 && ...
      close_(exact.x, [0 11 11; 11 0 0; 11 0 0] / 3, 1e-7), ...
      '10 exact zero diagonal');
X = table_(32, 4, 4) .* (1 - eye(4));
res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf], ...
               'zero_diagonal', 'exact');
check(all(diag(res.x) == 0) && close_(sum(res.x, 2), sum(X, 2), 1e-7), ...
      '10 exact, feasible');
check(throws_(@() tmpinvl2('b_row', [10 1 1], 'b_col', [10 1 1], ...
                           'bounds', [1 2], 'zero_diagonal', 'exact'), ...
              'admit 0') && ...
      throws_(@() tmpinvl2(kw{:}, 'zero_diagonal', 'hard'), ...
              'zero_diagonal'), '10 errors');

% a known diagonal cell and its soft zero row are both fitted
kw = {'b_row', [2 2], 'b_col', [2 2], 'M', [1 0 0 0], 'b_val', 3, ...
      'zero_diagonal', true};
ref = [1.2 1.1; 1.1 0.6];
check(close_(field_(tmpinvl2(kw{:}), 'x'), ref, 1e-8), '11 diagonal cell, full');
[res, w] = reduced_(kw{:}, 'reduced', [3 3]);          % the check warns
check(numel(w) == 1 && ~isempty(strfind(w{1}, 'unmet')) && ...
      close_(res.x, ref, 1e-8), '11 diagonal cell, reduced');
X = F.T33; idx = F.T33_IDX(:); E = eye(30); xv = vecr_(X);  % repeated cells
kw = {'b_row', sum(X, 2) + 0.1, 'b_col', sum(X, 1), 'M', E(idx, :), ...
      'b_val', xv(idx) + 0.2 * (idx == 1)};
rho = ls_residual_(field_(tmpinvl2(kw{:}), 'x'), kw);
[res, w] = reduced_(kw{:}, 'reduced', [4 4], 'sweep_limit', 1000);
check(isempty(w) && rho > 0.1 && abs(ls_residual_(res.x, kw) - rho) < 1e-7, ...
      '11 repeated cells, reduced');

kw = {'b_row', [2 2], 'b_col', [2 2], 'M', [1 0 0 0; 1 0 0 0], ...
      'b_val', [3 0]};
for c = {{1, [1.5 0.5 0.5 1.5]}, {3, [7 5 5 7] / 6}}  % one block = full
    full = tmpinvl2(kw{:}, 'r', c{1}{1});
    [res, w] = reduced_(kw{:}, 'r', c{1}{1}, 'reduced', [3 3]);
    check(numel(w) == 1 && ~isempty(strfind(w{1}, 'unmet')) && ...
          close_(vecr_(full.x), c{1}{2}, 1e-8) && ...
          close_(vecr_(res.x), c{1}{2}, 1e-8) && ...
          abs(res.model{1}.rho - full.model.rho) < 1e-10, ...
          sprintf('12 one block, r = %d', c{1}{1}));
end
check(abs(field_(tmpinvl2(kw{:}), 'model', 'rho') - sqrt(4.5)) < 1e-10, '12 rho');

X = table_(41, 4, 6);                                  % grouped totals
b_row = [sum(sum(X(1:2, :))); sum(sum(X(3:4, :)))];
cs = sum(X, 1); b_col = cs([1 3 5]) + cs([2 4 6]);
res = tmpinvl2('b_row', b_row, 'b_col', b_col, 'i', 2, 'j', 2, ...
               'bounds', [0 Inf]);
check(isequal(size(res.x), [4 6]) && min(res.x(:)) >= 0 && ...
      close_([sum(sum(res.x(1:2, :))); sum(sum(res.x(3:4, :)))], b_row, ...
             1e-7), '13 grouped totals');
S = zeros(5, 1); S(1) = 1;
res = tmpinvl2('b_row', b_row, 'b_col', b_col, 'i', 2, 'j', 2, 'S', S);
check(res.model.slack_sign && isequal(size(res.model.A), [5 25]), ...
      '13 S with grouped totals');

S = zeros(6, 1); S(1) = 1;                             % row 1 <= 2
kw = {'b_row', [2 10 10], 'b_col', [1 10 10], 'bounds', [0 Inf], 'S', S};
res = tmpinvl2(kw{:});
check(res.model.slack_sign && min(res.model.y) >= 0 && ...
      sum(res.x(1, :)) <= 2 + 1e-8 && res.model.residual < 1e-7, ...
      '14 inequality total');
check(~field_(tmpinvl2(kw{:}, 'slack_sign', false), 'model', 'slack_sign') && ...
      ~field_(tmpinvl2('b_row', B_ROW, 'b_col', B_COL), 'model', 'slack_sign'), ...
      '14 slack_sign');
check(throws_(@() tmpinvl2(kw{:}, 'S', zeros(5, 1)), 'rows') && ...
      throws_(@() tmpinvl2(kw{:}, 'S', 2 * S), '+-I'), '14 S errors');

% 3. Reduced (block-wise) models
X = F.T51;
res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf], ...
               'reduced', [7 7]);
shapes = cellfun(@(v) size(v.x), res.model, 'UniformOutput', false);
check(~res.full && isequal(size(res.x), [14 11]) && ...
      isequal(shapes, {[6 6], [6 5], [6 6], [6 5], [2 6], [2 5]}), ...
      '15 block shapes');
check(min(res.x(:)) >= 0 && all(cellfun(@conv_, res.model)) && ...
      res.sweeps >= 1 && res.sweeps < 100 && res.converged && ...
      res.check.change <= 1 && res.check.residual <= 1, '15 sweeps');
k = 1; ok = true;
for r0 = 1:6:14
    for c0 = 1:6:11
        rs = r0:min(r0 + 5, 14); cs = c0:min(c0 + 5, 11);
        rest = res.x; rest(rs, cs) = 0;                % other blocks
        nr = numel(rs); b_k = res.model{k}.b(:);
        ok = ok && isequal(res.x(rs, cs), res.model{k}.x) && ...
             close_(b_k(1:nr), sum(X(rs, :), 2) - sum(rest(rs, :), 2), ...
                    1e-6) && ...
             close_(b_k(nr + 1:end), (sum(X(:, cs), 1) - ...
                                      sum(rest(:, cs), 1)).', 1e-6) && ...
             size(res.model{k}.A, 2) == numel(rs) * numel(cs);  % no slacks
        k = k + 1;
    end
end
check(ok, '15 remaining totals');

X = F.T52; idx = F.T52_IDX(:); E = eye(144); xv = vecr_(X);
kw = {'b_row', sum(X, 2), 'b_col', sum(X, 1), 'M', E(idx, :), ...
      'b_val', xv(idx), 'bounds', [0 Inf], 'zero_diagonal', 'exact'};
full = tmpinvl2(kw{:});
res = tmpinvl2(kw{:}, 'reduced', [13 13]);             % one block = full
check(numel(res.model) == 1 && res.sweeps <= 2 && ...
      close_(res.x, full.x, 1e-10), '16 one block');
for red = {[7 7], [4 5]}                               % 2 x 2, 4 x 3 blocks
    res = tmpinvl2(kw{:}, 'reduced', red{1});
    check(min(res.x(:)) >= 0 && all(diag(res.x) == 0) && ...
          res.sweeps > 1 && res.sweeps < 100 && ...
          close_(sum(res.x, 2) ./ sum(X, 2), 1, 1e-7) && ...
          close_(sum(res.x, 1) ./ sum(X, 1), 1, 1e-7) && ...
          ls_residual_(res.x, kw) < 1e-6, ...
          sprintf('16 reduced %s', mat2str(red{1})));
end
X = F.N52; xv = vecr_(X); E = eye(72);
kw = {'b_row', sum(X, 2), 'b_col', sum(X, 1) + 0.1};   % inconsistent
res = tmpinvl2(kw{:}, 'reduced', [4 4]);               % min-norm start
check(res.sweeps == 1 && close_(res.x, field_(tmpinvl2(kw{:}), 'x'), 1e-10), ...
      '16 minimum-norm start');
idx = [3 17 40 41 66] + 1;
kw = [kw, {'M', E(idx, :), 'b_val', xv(idx) + 0.2}];
rho = ls_residual_(field_(tmpinvl2(kw{:}), 'x'), kw);
res = tmpinvl2(kw{:}, 'reduced', [4 4]);
check(rho > 0.1 && abs(ls_residual_(res.x, kw) - rho) < 1e-7, ...
      '16 least-squares fit');

X = F.T55;                                             % min-norm x < 0
kw = {'b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf], ...
      'reduced', [6 6]};
[res, w] = reduced_(kw{:}, 'sweep_limit', 1);
check(numel(w) == 1 && ~isempty(strfind(w{1}, 'sweep_limit')) && ...
      res.sweeps == 1 && numel(res.model) == 4 && ~res.converged, ...
      '17 sweep_limit warning');
[res, w] = reduced_(kw{:});
check(isempty(w) && res.sweeps > 1 && res.converged, '17 no warning');
check(throws_(@() tmpinvl2(kw{:}, 'sweep_limit', 0), 'sweep_limit'), ...
      '17 sweep_limit error');

X = F.FB_X; idx = F.FB_IDX(:); E = eye(100); xv = vecr_(X);
kw = {'b_row', sum(X, 2), 'b_col', sum(X, 1), 'M', E(idx, :), ...
      'b_val', min(xv(idx), 1.5)};
full = tmpinvl2(kw{:}, 'bounds', [0 1.5]);
check(any(strcmp(full.model.status.step1, {'converged', 'bvls fallback'})) ...
      && ~any(isnan(full.x(:))) && abs(full.model.rho - F.FB_RHO_R) < 1e-9, ...
      '18 full model, rho of rtmpinv');
res = tmpinvl2(kw{:}, 'bounds', [0 1.5], 'reduced', [6 6]);
check(min(res.x(:)) >= 0 && max(res.x(:)) <= 1.5 && ...
      abs(ls_residual_(res.x, kw) - ls_residual_(full.x, kw)) < 1e-6, ...
      '18 reduced, per-cell bounds');
ro = floor((idx - 1) / 10); co = mod(idx - 1, 10);
check(isequal(cellfun(@(v) size(v.A, 1) - 10, res.model), ...
              [sum(ro < 5 & co < 5), sum(ro < 5 & co >= 5), ...
               sum(ro >= 5 & co < 5), sum(ro >= 5 & co >= 5)]), ...
      '18 known values per block');
kw = {'b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf], ...
      'reduced', [6 6]};
res = tmpinvl2(kw{:}, 'zero_diagonal', 'exact');
check(all(diag(res.x) == 0), '18 exact zero diagonal');
res = tmpinvl2(kw{:}, 'zero_diagonal', true);          % as M rows
check(isequal(cellfun(@(v) size(v.A, 1), res.model), [15 10 10 15]), ...
      '18 soft zero diagonal');

X = F.T56 .* (1 - eye(9)); X = (X + X') / 2;
res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf], ...
               'zero_diagonal', 'exact', 'symmetric', true, 'reduced', [5 5]);
check(isequal(res.x, res.x.') && min(res.x(:)) >= 0 && ...
      close_(sum(res.x, 2), sum(X, 2), 1e-7) && res.sweeps > 1 && ...
      all(diag(res.x) == 0) && ~any(res.replaced(:)) && res.converged && ...
      res.check.residual <= 1, '19 reduced, symmetric');

X = table_(54, 6, 6);
kw = {'b_row', sum(X, 2), 'b_col', sum(X, 1)};
check(throws_(@() tmpinvl2(kw{:}, 'reduced', [2 4]), '(3, 3)'), ...
      '20 block size');
check(throws_(@() tmpinvl2('b_row', [sum(sum(X(1:2, :))), ...
                                     sum(sum(X(3:4, :))), ...
                                     sum(sum(X(5:6, :)))], ...
                           'b_col', sum(X, 1), 'i', 2, 'reduced', [4 4]), ...
              'Grouped'), '20 grouped');
check(throws_(@() tmpinvl2(kw{:}, 'M', ones(1, 36), 'b_val', 1, ...
                           'reduced', [4 4]), 'identity'), '20 M rows');
lastwarn('');
tmpinvl2(kw{:}, 'S', eye(12), 'reduced', [4 4]);
[msg, id] = lastwarn;
check(strcmp(id, 'mtmpinvl2:warn') && ~isempty(strfind(msg, 'ignored')), ...
      '20 S warning');

% 4. Inconsistent totals, Step 2 and the passed options
b_row = [1 10 10]; b_col = [1 10 11];                  % 21 vs 22
A = ap_matrix_(3, 3); b = [b_row b_col].';
res = tmpinvl2('b_row', b_row, 'b_col', b_col);
rr = norm(b - A * min_norm_(A, b));
check(abs(res.model.rho - rr) < 1e-8 && abs(res.model.residual - rr) < 1e-8, ...
      '21 inconsistent, unbounded');
res = tmpinvl2('b_row', b_row, 'b_col', b_col, 'bounds', [0 Inf]);
rr = bounded_ls_(A, b, zeros(9, 1), Inf(9, 1)); rr = rr.res;
check(abs(res.model.rho - rr) < 1e-8 && abs(rr - 0.408248) < 1e-6 && ...
      abs(res.model.residual - res.model.rho) < 1e-7 && ...
      strcmp(res.model.status.step1, 'converged') && ...
      strcmp(res.model.status.final, 'optimal') && min(res.x(:)) >= 0 && ...
      ~close_(sum(res.x, 1), b_col, 1e-3), '21 inconsistent, x >= 0');

kw = {'b_row', B_ROW, 'b_col', B_COL, 'bounds', [0 Inf]};
check(throws_(@() tmpinvl2(kw{:}, 'alpha', [0 1]), 'alpha', 'mclspl2:') && ...
      throws_(@() tmpinvl2(kw{:}, 'alpha', [0 1], 'reduced', [3 3]), ...
              'alpha', 'mclspl2:') && ...
      throws_(@() tmpinvl2(kw{:}, 'alpha', 0.5), 'alpha', 'mclspl2:'), ...
      '22 alpha must be empty or 1');
check(field_(tmpinvl2(kw{:}), 'model', 'alpha') == 1 && ...
      field_(tmpinvl2(kw{:}, 'alpha', 1), 'model', 'alpha') == 1, '22 alpha = 1');

X = table_(61, 4, 4); idx = [2 7 12]; xv = vecr_(X);
kw = {'b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf], ...
      'M', I16(idx, :), 'b_val', xv(idx) + 0.1};
mdl = field_(tmpinvl2(kw{:}, 'tolerance', 1e-10, 'iteration_limit', 20, ...
               'rcond', 1e-6, 'scale', true, 'r', 3, ...
               'cond_tolerance', 1e-12), 'model');
check(mdl.tolerance == 1e-10 && mdl.iteration_limit == 20 && ...
      mdl.rcond == 1e-6 && mdl.status.scale && mdl.r_max == 3 && ...
      mdl.cond_tolerance == 1e-12, '23 options passed to CLSP');
res = tmpinvl2(kw{:}, 'final', false);
check(strcmp(res.model.status.final, 'skipped') && isnan(res.model.rho) && ...
      close_(vecr_(res.x), res.model.zhat(1:16), 0), '23 final = false');
% passed through as in rtmpinv: m, p and b are ignored, problem is an
% error, C is passed to clspl2 (its rows do not match b)
res = tmpinvl2(kw{:}, 'm', 5, 'p', 7, 'b', 1:3);
check(isequal(res.x, field_(tmpinvl2(kw{:}), 'x')), '23 m, p and b ignored');
check(throws_(@() tmpinvl2(kw{:}, 'problem', 'cmls'), 'problem') && ...
      throws_(@() tmpinvl2(kw{:}, 'C', ones(1, 16)), 'rows', ...
              'mclspl2:') && ...
      throws_(@() tmpinvl2(kw{:}, 'solver', 'CLARABEL'), 'solver') && ...
      throws_(@() tmpinvl2(kw{:}, 'rcond', 2), 'rcond', 'mclspl2:'), ...
      '23 pass-through errors');
res = tmpinvl2('b_row', B_ROW, 'b_col', B_COL, 'Z', eye(9));
check(close_(res.x, ...
             field_(tmpinvl2('b_row', B_ROW, 'b_col', B_COL), 'x'), 1e-12), ...
      '23 Z passed');

% 5. Bounds input and replace_value
kw = {'b_row', B_ROW, 'b_col', B_COL};
ref = field_(tmpinvl2(kw{:}, 'bounds', [0 Inf]), 'x');
ok = true;
for bounds = {[0 NaN], repmat([0 Inf], 9, 1), [zeros(9, 1) NaN(9, 1)], ...
              single([0 Inf])}
    ok = ok && close_(field_(tmpinvl2(kw{:}, 'bounds', bounds{1}), 'x'), ref, 1e-10);
end
check(ok, '24 bounds forms');
ok = true;
for bounds = {[NaN NaN], [-Inf Inf], repmat([-Inf NaN], 9, 1)}
    res = tmpinvl2(kw{:}, 'bounds', bounds{1});
    ok = ok && isempty(res.model.bounds) && res.x(1, 1) < 0;
end
check(ok, '24 unbounded forms');
bad = {{repmat([0 Inf], 8, 1), 'length'}, {[2 1], 'low <= high'}, ...
       {[Inf NaN], 'low <= high'}, {[NaN -Inf], 'low <= high'}, ...
       {zeros(9, 3), 'pair'}, {'x', 'pair'}, {zeros(9, 1), 'pair'}, ...
       {{0, 1}, 'pair'}, {[0 2 + 7i], 'bounds must be real, not complex.'}, ...
       {[zeros(9, 1), (2 + 7i) * ones(9, 1)], 'real, not complex'}, ...
       {zeros(0, 2), 'Bounds length 0'}, {zeros(1, 0), 'Bounds length 0'}};
ok = true;
for k = 1:numel(bad)
    ok = ok && throws_(@() tmpinvl2(kw{:}, 'bounds', bad{k}{1}), bad{k}{2}) ...
         && throws_(@() tmpinvl2(kw{:}, 'bounds', bad{k}{1}, ...
                                 'zero_diagonal', 'exact'), bad{k}{2});
end
check(ok, '24 malformed bounds');
check(throws_(@() tmpinvl2('b_row', 1, 'b_col', [1 2]), 'Minimum') && ...
      throws_(@() tmpinvl2('b_row', [1 2]), 'Both'), '24 totals');

% replace_value: the cells of a fit whose bounded Step 1 did not converge
% (a clspl2 that reports it, as rtmpinv's tests replace rclsp's .bvls())
kw = {'b_row', B_ROW, 'b_col', B_COL, 'bounds', [0 Inf]};
mock_(@(k) true);
res = tmpinvl2(kw{:});
check(strcmp(res.model.status.step1, 'not converged: test') && ...
      all(isnan(res.x(:))) && all(res.replaced(:)) && ...
      all(isfinite(res.model.x(:))), '25 replaced by NaN');
res = tmpinvl2(kw{:}, 'replace_value', []);
check(~any(res.replaced(:)) && min(res.x(:)) >= 0, '25 not replaced');
res = tmpinvl2(kw{:}, 'replace_value', -1);
check(all(res.x(:) == -1), '25 replaced by -1');
X = F.T71;
calls = mock_(@(k) mod(k, 4) == 2);                    % the second block
res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf], ...
               'reduced', [5 5]);
mask = false(8); mask(1:4, 5:8) = true;
check(calls() == 4 * res.sweeps && isequal(res.replaced, mask) && ...
      all(isnan(res.x(mask))) && all(res.x(~mask) >= 0), ...
      '25 replaced block');
kw = {'b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', [0 Inf], ...
      'reduced', [5 5]};
for rv = {NaN, []}                                     % converged is false
    mock_(@(k) mod(k, 4) == 2);
    [res, w] = reduced_(kw{:}, 'replace_value', rv{1});
    ok = isempty(w) && res.check.change <= 1 && ~res.converged;
    if isempty(rv{1})
        ok = ok && ~any(res.replaced(:)) && isfinite(res.check.residual);
    else
        ok = ok && any(res.replaced(:)) && isnan(res.check.residual);
    end
    check(ok, sprintf('41 converged false, replace_value %s', mat2str(rv{1})));
end
mock_off_();
res = tmpinvl2(kw{:});
check(res.converged && ~any(res.replaced(:)), '41 converged without mock');

X = [0 2 1; 2 0 3; 1 3 0];                             % asymmetric bounds
lohi = repmat([0 Inf], 9, 1); lohi(2, :) = [0 0.1];    % x_12 <= 0.1 only
res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', lohi, ...
               'symmetric', true);
mask = false(3); mask(1, 2) = true; mask(2, 1) = true;
check(isequal(res.replaced, mask) && all(isnan(res.x(mask))) && ...
      all(res.x(~mask) >= 0) && res.model.x(1, 2) <= 0.1, ...
      '26 replaced after the symmetrization');
res = tmpinvl2('b_row', sum(X, 2), 'b_col', sum(X, 1), 'bounds', lohi, ...
               'symmetric', true, 'replace_value', []);
check(~any(res.replaced(:)) && res.x(1, 2) > 0.1 && isequal(res.x, res.x.'), ...
      '26 not replaced');

ok = true;                                             % i and j
for v = {1.9, 0, -1, NaN, Inf, [1 2], '1', true, complex(1, 0)}
    ok = ok && throws_(@() tmpinvl2('b_row', [2 2], 'b_col', [2 2], ...
                                    'i', v{1}), ...
                       'i must be a positive whole number') && ...
         throws_(@() tmpinvl2('b_row', [2 2], 'b_col', [2 2], 'j', v{1}), ...
                 'j must be a positive whole number');
end
check(ok && isequal(size(field_(tmpinvl2('b_row', [2 2], 'b_col', [2 2], ...
                                  'i', 1), 'x')), [2 2]), '27 i and j');

ok = true;                                             % malformed inputs
for v = {'x', [1 2], {1}, true, 1i}
    ok = ok && throws_(@() tmpinvl2('b_row', [1 1], 'b_col', [1 1], ...
                                    'replace_value', v{1}), ...
                       'replace_value must be empty, NaN or a number');
end
check(ok, '29 replace_value');
check(throws_(@() tmpinvl2('b_row', [1 3], 'b_col', [3 1], ...
                           'symmetric', 'no'), ...
              'symmetric must be true or false') && ...
      throws_(@() tmpinvl2('b_row', [1i 3], 'b_col', [3 1]), ...
              'b_row must be real, not complex') && ...
      throws_(@() tmpinvl2('b_row', [1 3], 'b_col', [3 1], 'S', ...
                           [1i; 0; 0; 0]), 'S must be real, not complex') ...
      && throws_(@() tmpinvl2('b_row', {1, [2 3]}, 'b_col', [1 2]), ...
                 'b_row must be a numeric vector') && ...
      throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], ...
                           'reduced', {1, [2 3]}), ...
              'reduced must be a pair of whole numbers') && ...
      throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'S', @(x) 0), ...
              'S must be a numeric matrix') && ...
      throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'M', 'abcd', ...
                           'b_val', 1), 'M must be a numeric matrix') && ...
      throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'M', ...
                           [1 0 0 0], 'b_val', 'a'), ...
              'b_val must be a numeric vector'), '29 malformed data');
check(throws_(@() tmpinvl2('b_row', [1 2]), 'Both b_row') && ...
      throws_(@() tmpinvl2('b_row', [1 2], 'b_col'), 'name-value pairs') && ...
      throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 3, 4), ...
              'option names must be strings') && ...
      throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'foo', 1), ...
              'unknown option ''foo'''), '29 name-value pairs');

ok = true;                                             % shapes and sizes
for c = {{zeros(2, 2, 2), [0 0]}, {[0 0], zeros(2, 2, 2)}, ...
         {zeros(2, 2), [0 0]}}
    ok = ok && throws_(@() tmpinvl2('b_row', c{1}{1}, 'b_col', c{1}{2}), ...
                       'must be a vector (or a matrix of one row or column)');
end
check(ok && isequal(size(field_(tmpinvl2('b_row', [0; 0], 'b_col', [0 0]), 'x')), ...
                    [2 2]), '30 totals shape');
check(throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'i', 1e300), ...
              'i and j are too large') && ...
      throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'j', 1e300), ...
              'i and j are too large') && ...
      throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'i', 2^20, ...
                           'j', 2^20), 'i and j are too large'), ...
      '30 huge groups');
ok = true;
for zd = {NaN, [true false], 'yes', {true}, 2, struct()}
    ok = ok && throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], ...
                                    'zero_diagonal', zd{1}), ...
                       'zero_diagonal must be true, false or ''exact''');
end
check(ok, '30 zero_diagonal');
check(throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], ...
                           'M', zeros(1, 2, 2), 'b_val', 1), ...
              'M must be a numeric matrix'), '37 M as an array');
fit = tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'iteration_limit', 1e300);
check(fit.model.iteration_limit == 2^31 - 1, '30 iteration_limit 1e300');

ref = tmpinvl2('b_row', [1 2], 'b_col', [1 2]);        % defaults
ok = true;
for kw = {{'tolerance', []}, {'S', zeros(4, 0)}}
    fit = tmpinvl2('b_row', [1 2], 'b_col', [1 2], kw{1}{:});
    ok = ok && isequal(fit.x, ref.x) && ~any(fit.replaced(:)) && ...
         ~fit.model.slack_sign;
end
check(ok, '31 tolerance [] and S without columns');
check(throws_(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], ...
                           'S', zeros(3, 0)), 'S must have 4 rows'), ...
      '31 S without columns, rows');
kw = {'b_row', 1:6, 'b_col', 1:6, 'reduced', [3 3]};
check(isequal(field_(tmpinvl2(kw{:}, 'tolerance', []), 'x'), ...
              field_(tmpinvl2(kw{:}), 'x')), ...
      '31 reduced tolerance []');
ok = true;
for tol = {'a', [1e-8 1e-8], -1}
    ok = ok && throws_(@() tmpinvl2(kw{:}, 'tolerance', tol{1}), ...
                       'tolerance must be a finite positive number', ...
                       'mclspl2:');
end
check(ok, '31 invalid tolerance');
for red = {[], [3 3]}
    % Unbounded cells of 1000 exceed intmax('uint8'). Adding the raw
    % uint8 tolerance to +Inf raised mixedClasses or saturated at 255.
    kw = {'b_row', [2000 2000], 'b_col', [2000 2000], 'reduced', red{1}};
    a = tmpinvl2(kw{:}, 'tolerance', uint8(1));
    b = tmpinvl2(kw{:}, 'tolerance', 1);
    check(close_(a.x, 1000) && isequal(a.x, b.x) && ~any(a.replaced(:)), ...
          '31 integer tolerance in the final bound check');
end

kw = {'b_row', [1 2 3 4], 'b_col', [1 2 3 4]};         % reduced, sweep_limit
ok = true;
for v = {[3.9 3], [3 + 2i, 3], '33', [true true], [3 3 99], [3 NaN], ...
         [Inf 3], [0 3], {3, 3}, @() 3}
    ok = ok && throws_(@() tmpinvl2(kw{:}, 'reduced', v{1}), ...
                       'reduced must be a pair of whole numbers');
end
check(ok && throws_(@() tmpinvl2(kw{:}, 'reduced', [2 3]), '(3, 3)'), ...
      '33 reduced');
ref = tmpinvl2(kw{:}, 'reduced', [3 3]);
check(isequal(field_(tmpinvl2(kw{:}, 'reduced', int32([3 3])), 'x'), ref.x) && ...
      isequal(field_(tmpinvl2(kw{:}, 'reduced', [3; 3]), 'x'), ref.x) && ...
      isequal(field_(tmpinvl2(kw{:}, 'reduced', [1e10 1e10]), 'x'), ...
              field_(tmpinvl2(kw{:}, 'reduced', [5 5]), 'x')), '33 reduced forms');
kw = [kw, {'reduced', [3 3]}];
ok = true;
for s = {@() 3, '3', 'a', NaN, Inf, 1.9, 0, -1, [3 3], complex(3, 0), ...
         true, {3}}
    ok = ok && throws_(@() tmpinvl2(kw{:}, 'sweep_limit', s{1}), ...
                       'sweep_limit must be a positive whole number');
end
check(ok, '33 sweep_limit');
ok = true;
for s = {5, int8(5), 1e300}
    ok = ok && isequal(field_(tmpinvl2(kw{:}, 'sweep_limit', s{1}), 'x'), ref.x);
end
check(ok && field_(tmpinvl2('b_row', [1 2], 'b_col', [1 2], ...
                     'sweep_limit', 'ignored'), 'full'), '33 sweep_limit forms');

m = tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'bounds', ...
             [0 .1; 0 Inf; 0 Inf; 0 Inf], 'alpha', 1);
check(strcmp(m.model.status.final, 'optimal') && ...
      close_(vecr_(m.x), [.1 .9 .9 1.1], 1e-8), '34 bounded Ridge');

% 3.0.1: r > 1 in the reduced model and the units of the reduced model
kw = {'b_row', ones(4, 1), 'b_col', ones(4, 1), 'M', M4, ...
      'b_val', ones(4, 1), 'bounds', [0 Inf]};
check(throws_(@() tmpinvl2(kw{:}, 'r', 2, 'reduced', [3 3]), 'r > 1'), ...
      '35 reduced r > 1');
check(close_(field_(tmpinvl2(kw{:}, 'r', 1, 'reduced', [3 3]), 'x'), ...
             eye(4), 1e-6) && ...
      close_(field_(tmpinvl2(kw{:}, 'r', 2), 'x'), eye(4), 1e-8), '35 identity');
T4 = [7 1 4 0; 1 8 2 4; 0 2 9 3; 3 5 1 6];
for s = [1 1e-4 1e-9 1e6]
    res = tmpinvl2('b_row', sum(T4, 2) * s, 'b_col', sum(T4, 1)' * s, ...
                   'M', M4, 'b_val', diag(T4) * s, 'bounds', [0 Inf], ...
                   'reduced', [3 3]);
    if s == 1, r0 = res; end
    check(all(isfinite(res.x(:))) && isequal(res.sweeps, r0.sweeps) && ...
          max(abs(res.x(:) / s - r0.x(:))) < 1e-6 * (1 + max(abs(r0.x(:)))), ...
          sprintf('36 units %g', s));
end

% 3.1.0: the stopping rule and the check of the reduced model
for bounds = {[0 Inf], [0 2e8]}                        % every cell settles
    [res, w] = d8_(1, 'bounds', bounds{1});
    check(rclose_(diag(res.x), diag(D8), 1e-6) && isempty(w) && ...
          res.converged && res.check.change <= 1 && ...
          res.check.residual <= 1, ...
          sprintf('38 diag(1e8, 1, 1, 1), bounds %s', mat2str(bounds{1})));
end
for u = [1e-9 1e6 1e160]                               % the same sweeps
    [out, w] = d8_(u);
    check(out.sweeps == res.sweeps && isempty(w) && out.converged && ...
          rclose_(diag(out.x), diag(D8) * u, 1e-6), ...
          sprintf('38 diag(1e8, 1, 1, 1) in units of %g', u));
end
check(res.sweeps == 27, '38 27 sweeps, as in rtmpinv');
[out, w] = d8_(1, 'sweep_limit', res.sweeps - 1);      % q/(1 - q)
check(~out.converged && out.check.change > 1 && numel(w) == 1 && ...
      ~isempty(strfind(w{1}, 'sweep_limit')) && ...
      ~isempty(strfind(w{1}, sprintf('%.3e', out.check.change))) && ...
      ~isempty(strfind(w{1}, 'q/(1 - q)')), '38 limit warning');

[res, w] = reduced_('b_row', zeros(4, 1), 'b_col', zeros(4, 1), ...
                    'bounds', [0 Inf], 'reduced', [3 3]);
check(res.sweeps == 1 && res.converged && isempty(w) && ...
      isequal(res.check, struct('change', 0, 'residual', 0)) && ...
      all(res.x(:) == 0), '39 zero table');
for k = 1:numel(F.ZERO_ROWS)                           % zero rows
    X = F.ZERO_ROWS{k}.X; idx = F.ZERO_ROWS{k}.idx;
    E = eye(numel(X)); xv = vecr_(X);
    [res, w] = reduced_('b_row', sum(X, 2), 'b_col', sum(X, 1), ...
                        'M', E(idx, :), 'b_val', xv(idx), ...
                        'bounds', [0 Inf], 'reduced', [4 4]);
    check(isempty(w) && res.converged && res.check.residual <= 1 && ...
          sum(sum(res.x(sum(X, 2) == 0, :))) < 1e-11 && ...
          close_(sum(res.x, 2), sum(X, 2), 1e-8), ...
          sprintf('39 zero rows %d', k));
end

for k = 1:numel(F.DISAGREE)                            % disagreeing totals
    X = F.DISAGREE{k}.X; idx = F.DISAGREE{k}.idx;
    E = eye(numel(X)); xv = vecr_(X);
    kw = {'b_row', sum(X, 2), 'b_val', xv(idx), 'M', E(idx, :), ...
          'b_col', F.DISAGREE{k}.b_col, 'bounds', [0 Inf]};
    [res, w] = reduced_(kw{:}, 'reduced', [4 4]);
    check(isempty(w) && res.converged && res.check.residual > 1 && ...
          abs(ls_residual_(res.x, kw) - ...
              ls_residual_(field_(tmpinvl2(kw{:}), 'x'), kw)) < 1e-7, ...
          sprintf('40 disagreeing totals %d', k));
end
[res, w] = reduced_('b_row', [2 2 2], 'b_col', [2 2 2], ...
                    'M', [1 zeros(1, 8)], 'b_val', 3, 'bounds', [0 Inf], ...
                    'reduced', [3 3]);                  % a conflict: warned
check(res.converged && numel(w) == 1 && ~isempty(strfind(w{1}, 'unmet')) ...
      && res.check.residual > 1, '40 conflicting known value');

kw = {'b_row', [1 3], 'b_col', [3 1], 'reduced', [3 3]};
before = tmpinvl2(kw{:});
[after, w] = reduced_(kw{:}, 'symmetric', true);
check(before.check.residual <= 1 && isempty(w) && after.converged && ...
      after.check.residual > 1 && isequal(after.x, after.x.') && ...
      isequal(before.x, after.model{1}.x), '40 residual after symmetry');

% Backend regressions (mclspl2 fits in the terms of their rows)
r = tmpinvl2('b_row', [6 5 6], 'b_col', [3 6 8], 'bounds', [0 Inf]);
check(max(abs(r.x(:) - reshape([10 19 25; 7 16 22; 10 19 25] / 9, ...
                               [], 1))) < 1e-12, 'M1 full x');
M7 = zeros(1, 9); M7(1) = 2^-27; M7(9) = 1;            % genuine small sigma
B7 = zeros(9, 2); B7([1 2 4 5], :) = repmat([-Inf Inf], 4, 1);
r = tmpinvl2('b_row', [1 0 0], 'b_col', [1 0 0], 'M', M7, 'b_val', 1, ...
             'bounds', B7);
check(r.model.residual < 1e-5, 'M7 free-set direction kept');
d11 = 2^-27; H = 2^40; q11 = 1 / d11;                  % large fixed cells
X11 = [H + q11, -q11, -H; -q11, -H + q11, H; -H, H, 0];
v11 = reshape(X11.', [], 1); B11 = [v11 v11];
B11([1 2 4 5], :) = repmat([-Inf Inf], 4, 1);
M11 = zeros(1, 9); M11([1 3]) = d11; M11(9) = 1;
r = tmpinvl2('b_row', [0 0 0], 'b_col', [0 0 0], 'M', M11, 'b_val', 1, ...
             'bounds', B11, 'final', false);
check(r.model.residual < 0.01, 'M11 direction under large offsets');
r = tmpinvl2('b_row', [0 0], 'b_col', [0 0], 'bounds', [0 0], ...
             'S', zeros(4, 1));
check(all(r.x(:) == 0), 'M12 zero free column');
un = 1e-12;                                            % tiny units
r = tmpinvl2('b_row', [un 0 0], 'b_col', [un 0 0], 'M', M7, 'b_val', un, ...
             'bounds', B7, 'final', false);
check(r.model.residual / un < 1e-6, 'M13 Step 1 in tiny units');
r = tmpinvl2('b_row', [-1 -1 -1], 'b_col', [-1 -1 -1], 'bounds', [0 Inf], ...
             'reduced', [3 3]);
check(all(abs(r.x(:)) < 1e-12), 'M8 reduced blocks at their bounds');

if isempty(fails)
    fprintf('mtmpinvl2: all %d tests passed\n', n);
else
    fprintf('mtmpinvl2: %d of %d tests failed:\n', numel(fails), n);
    fprintf('  %s\n', fails{:});
    error('mtmpinvl2:test', 'tests failed');
end
end

% ancillary functions (independent references computed with base MATLAB)
function A = ap_matrix_(m, p)                          % row, then column sums
A = [kron(eye(m), ones(1, p)); kron(ones(1, m), eye(p))];
end

function v = vecr_(X)                                  % row-major vec
v = reshape(X.', [], 1);
end

function z = min_norm_(A, b)                           % Moore-Penrose
[U, s, V] = svd(A, 'econ'); s = diag(s);
k = s > max(size(A)) * eps * s(1);
z = V(:, k) * ((U(:, k)' * b) ./ s(k));
end

function out = bounded_ls_(A, b, lb, ub)
% bounded least squares: cyclic coordinate descent, then an exact
% least-squares solve on the free set (z and ||b - Az||)
n = size(A, 2); z = min(max(zeros(n, 1), lb), ub);
d = sum(A .^ 2, 1).'; rr = b - A * z;
for it = 1:200000
    dmax = 0;
    for k = find(d > 0 & lb < ub).'
        zk = min(max(z(k) + A(:, k)' * rr / d(k), lb(k)), ub(k));
        dz = zk - z(k);
        if dz ~= 0
            rr = rr - A(:, k) * dz; z(k) = zk; dmax = max(dmax, abs(dz));
        end
    end
    if dmax < 1e-14, break; end
end
free = z > lb + 1e-9 & z < ub - 1e-9;                  % free set
zp = z; zp(~free) = min(max(z(~free), lb(~free)), ub(~free));
at_l = ~free & abs(z - lb) <= 1e-9; zp(at_l) = lb(at_l);
at_u = ~free & abs(z - ub) <= 1e-9; zp(at_u) = ub(at_u);
if any(free)
    [U, s, V] = svd(A(:, free), 'econ'); s = diag(s);
    k = s > 1e-12 * s(1);
    zp(free) = V(:, k) * ((U(:, k)' * (b - A(:, ~free) * zp(~free))) ./ s(k));
end
if all(zp >= lb - 1e-12) && all(zp <= ub + 1e-12) && ...
        norm(b - A * zp) <= norm(b - A * z) + 1e-12
    z = min(max(zp, lb), ub);
end
out = struct('z', z, 'res', norm(b - A * z));
end

function X = table_(seed, m, p, empty)                 % random table
if nargin < 4, empty = 0.3; end
rng(seed);
X = 3 * rand(m, p);
X(rand(m, p) < empty) = 0;
end

function ok = close_(a, b, tol)
if nargin < 3, tol = 1e-8; end
if isscalar(b), b = b * ones(size(a)); end             % a scalar reference
ok = isequal(numel(a), numel(b)) && all(abs(a(:) - b(:)) <= tol);
end

function ok = rclose_(a, b, rtol)                      % relative, per entry
ok = all(abs(a(:) - b(:)) <= rtol * abs(b(:)));
end

function ok = conv_(model)
ok = any(strcmp(model.status.step1, {'converged', 'bvls fallback'})) && ...
     ~strncmp(model.status.final, 'fallback', 8);
end

function r = ls_residual_(x, kw)
% ||b - Ax|| of the full problem (totals and known values)
o = struct('M', [], 'b_val', []);
for k = 1:2:numel(kw), o.(kw{k}) = kw{k + 1}; end
A = ap_matrix_(size(x, 1), size(x, 2));
if ~isempty(o.M), A = [A; o.M]; end
r = norm([o.b_row(:); o.b_col(:); o.b_val(:)] - A * vecr_(x));
end

function ok = throws_(f, text, prefix)
% an error of mtmpinvl2 (or of the given prefix) whose message contains text
if nargin < 3, prefix = 'mtmpinvl2:'; end
ok = false;
try
    f();
catch err
    ok = strncmp(err.identifier, prefix, numel(prefix)) && ...
         ~isempty(strfind(err.message, text));
end
end

function [res, w] = reduced_(varargin)
% tmpinvl2(...) and the message of its last "Reduced model" warning (the
% warnings are silenced; the warnings of the sweeps follow those of the
% block fits, and at most one of them is issued)
lastwarn('');
res = tmpinvl2(varargin{:});
[msg, id] = lastwarn;
w = {};
if strcmp(id, 'mtmpinvl2:warn') && strncmp(msg, 'Reduced model', 13)
    w = {msg};
end
end

function [res, w] = d8_(u, varargin)
% reduced_() of diag(1e8, 1, 1, 1) in units of u, every diagonal cell
% known, x >= 0 and reduced = [3 3] (the options in varargin replace them)
X = diag([1e8 1 1 1]) * u; I16 = eye(16);
kw = {'b_row', sum(X, 2), 'b_col', sum(X, 1), 'M', I16([1 6 11 16], :), ...
      'b_val', diag(X), 'bounds', [0 Inf], 'reduced', [3 3]};
for k = 1:2:numel(varargin)
    hit = find(strcmp(kw(1:2:end), varargin{k}));
    if isempty(hit), kw = [kw, varargin(k:k + 1)];     %#ok<AGROW>
    else, kw{2 * hit} = varargin{k + 1}; end
end
[res, w] = reduced_(kw{:});
end

function calls = mock_(fail)
% a clspl2 that reports a bounded Step 1 that did not converge when
% fail(k) for its k-th call (as rtmpinv's tests replace rclsp's internal
% .bvls()), until mock_off_(); calls() is the number of calls
global MTMPINVL2_MOCK
mock_off_();
d = tempname; mkdir(d);
fid = fopen(fullfile(d, 'clspl2.m'), 'w');
fprintf(fid, '%s\n', 'function model = clspl2(varargin)', ...
        'global MTMPINVL2_MOCK', ...
        'model = MTMPINVL2_MOCK.real(varargin{:});', ...
        'MTMPINVL2_MOCK.calls = MTMPINVL2_MOCK.calls + 1;', ...
        'if MTMPINVL2_MOCK.fail(MTMPINVL2_MOCK.calls)', ...
        '    model.status.step1 = ''not converged: test'';', 'end', 'end');
fclose(fid);
MTMPINVL2_MOCK = struct('real', @clspl2, 'calls', 0, 'fail', fail, 'dir', d);
addpath(d); rehash;
calls = @() mock_calls_();
end

function k = mock_calls_()
global MTMPINVL2_MOCK
k = MTMPINVL2_MOCK.calls;
end

function mock_off_()
% the real clspl2 again
global MTMPINVL2_MOCK
if ~isempty(MTMPINVL2_MOCK)
    d = MTMPINVL2_MOCK.dir;
    rmpath(d);
    MTMPINVL2_MOCK = [];
    delete(fullfile(d, 'clspl2.m'));
    rmdir(d);
    rehash;
end
end

function restore_(path0, w0, w1, s0)
mock_off_(); path(path0); warning(w0); warning(w1); rng(s0);
end

function v = field_(s, varargin)
% FIELD_ s.(varargin{1}).(varargin{2})...: the field of a returned
% structure; f(...).x indexes a call result, which requires R2019b
v = s;
for k = 1:numel(varargin), v = v.(varargin{k}); end
end
