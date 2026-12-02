function test_mtmpinvl2()
%TEST_MTMPINVL2 Tests of mtmpinvl2 (MATLAB and GNU Octave): references of
%   pytmpinv 5.0.0 at alpha = 1 (full and reduced models, both zero-diagonal
%   modes, symmetry, replace_value) and the input errors. Requires mclspl2 on
%   the path (a sibling folder is added automatically).
here = fileparts(fileparts(mfilename('fullpath')));
addpath(here); addpath(fullfile(fileparts(here), 'mclspl2'));
warning('off', 'mclspl2:warn'); warning('off', 'mtmpinvl2:warn');
n = 0; fails = {};
    function check(cond, name)
        n = n + 1;
        if ~cond, fails{end + 1} = name; end
    end
    function ok = throws(f)
        ok = false;
        try, f(); catch err, ok = strncmp(err.identifier, 'mtmpinvl2:', 10); end
    end
rm = @(x) reshape(x.', [], 1);

r = tmpinvl2('b_row', [6 5 6], 'b_col', [3 6 8], 'bounds', [0 Inf]);
check(r.full && isempty(r.sweeps) && isstruct(r.model), 'full model');
check(max(abs(r.x(:) - reshape([10 19 25; 7 16 22; 10 19 25] / 9, [], 1))) < 1e-12, 'full x');
e = tmpinvl2('b_row', [6 5 6], 'b_col', [3 6 8], 'bounds', [0 Inf], 'zero_diagonal', 'exact');
check(max(abs(rm(e.x) - [0; 2.1666666666666647; 3.8333333333333357; 0.8333333333333323; 0; 4.16666666666667; 2.166666666666667; 3.8333333333333366; 0])) < 1e-9, 'exact zero diagonal');
s = tmpinvl2('b_row', [6 5 6], 'b_col', [6 5 6], 'symmetric', true, 'bounds', [0 Inf], 'zero_diagonal', true);
check(max(abs(s.x(:) - reshape(s.x.', [], 1))) < 1e-12, 'symmetric');
check(max(abs(rm(s.x) - [0; 2.5; 3.5; 2.5; 0; 2.5; 3.5; 2.5; 0])) < 1e-9, 'symmetric x');
red = tmpinvl2('b_row', [4 5 6 5], 'b_col', [5 5 5 5], 'bounds', [0 Inf], 'reduced', [3 3]);
check(~red.full && red.sweeps == 1 && numel(red.model) == 4, 'reduced model');
check(max(abs(rm(red.x) - [1 1 1 1 1.25 1.25 1.25 1.25 1.5 1.5 1.5 1.5 1.25 1.25 1.25 1.25].')) < 1e-12, 'reduced x');
lohi = repmat([0 Inf], 9, 1); lohi(2, :) = [0 0.1];
q = tmpinvl2('b_row', [6 5 6], 'b_col', [6 5 6], 'symmetric', true, 'bounds', lohi, 'replace_value', -1);
check(q.replaced(1, 2) && q.replaced(2, 1) && q.x(1, 2) == -1, 'replace_value');
q = tmpinvl2('b_row', [6 5 6], 'b_col', [6 5 6], 'symmetric', true, 'bounds', lohi, 'replace_value', []);
check(~any(q.replaced(:)) && q.x(1, 2) > 0.1, 'no replacement');
S = zeros(6, 1); S(1) = 1;
k = tmpinvl2('b_row', [6 5 6], 'b_col', [3 6 8], 'S', S, 'bounds', [0 Inf]);
check(sum(k.x(1, :)) <= 6 + 1e-8 && k.model.slack_sign, 'inequality total');

check(throws(@() tmpinvl2('b_row', 1, 'b_col', [1 2])), 'short totals');
check(throws(@() tmpinvl2('b_col', [1 2])), 'missing b_row');
check(throws(@() tmpinvl2('b_row', [1 Inf], 'b_col', [1 2])), 'inf total');
check(throws(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'bounds', [1 0])), 'bounds');
check(throws(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'zero_diagonal', 'soft')), 'zero_diagonal');
check(throws(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2], 'M', [1 0 0 0])), 'M without b_val');
check(throws(@() tmpinvl2('b_row', [1 2], 'b_col', [1 2 3], 'symmetric', true)), 'symmetric shape');
check(throws(@() tmpinvl2('b_row', [4 5 6 5], 'b_col', ones(1, 4), 'reduced', [2 3])), 'reduced size');
check(throws(@() tmpinvl2('b_row', [6 5 6], 'b_col', [3 6 8], 'symmetric', struct())), 'M3 symmetric');
M7 = zeros(1, 9); M7(1) = 2^-27; M7(9) = 1;            % genuine small sv
B7 = zeros(9, 2); B7([1 2 4 5], :) = repmat([-Inf Inf], 4, 1);
r = tmpinvl2('b_row', [1 0 0], 'b_col', [1 0 0], 'M', M7, 'b_val', 1, 'bounds', B7);
check(r.model.residual < 1e-5, 'M7 free-set direction kept');
d11 = 2^-27; H = 2^40; q11 = 1 / d11;                  % large fixed cells
X11 = [H + q11, -q11, -H; -q11, -H + q11, H; -H, H, 0];
v11 = reshape(X11.', [], 1); B11 = [v11 v11]; B11([1 2 4 5], :) = repmat([-Inf Inf], 4, 1);
M11 = zeros(1, 9); M11([1 3]) = d11; M11(9) = 1;
r = tmpinvl2('b_row', [0 0 0], 'b_col', [0 0 0], 'M', M11, 'b_val', 1, 'bounds', B11, 'final', false);
check(r.model.residual < 0.01, 'M11 direction under large offsets');
r = tmpinvl2('b_row', [0 0], 'b_col', [0 0], 'bounds', [0 0], 'S', zeros(4, 1));
check(all(r.x(:) == 0), 'M12 zero free column');
un = 1e-12;                                            % tiny units
r = tmpinvl2('b_row', [un 0 0], 'b_col', [un 0 0], 'M', M7, 'b_val', un, 'bounds', B7, 'final', false);
check(r.model.residual / un < 1e-6, 'M13 Step 1 in tiny units');
r = tmpinvl2('b_row', [-1 -1 -1], 'b_col', [-1 -1 -1], 'bounds', [0 Inf], 'reduced', [3 3]);
check(all(abs(r.x(:)) < 1e-12), 'M8 reduced blocks at their bounds');
check(throws(@() tmpinvl2('b_row', [1 1], 'b_col', [1 1], 'j', 1 + 1i)) && ...
      throws(@() tmpinvl2('b_row', ones(4, 1), 'b_col', ones(4, 1), 'reduced', [3 3], 'sweep_limit', 1 + 1i)), 'M9 complex');

% 1.0.1: r > 1 and units in the reduced model
M4 = zeros(4, 16); for k = 1:4, M4(k, (k - 1) * 4 + k) = 1; end
kw = {'b_row', ones(4, 1), 'b_col', ones(4, 1), 'M', M4, 'b_val', ones(4, 1), ...
      'bounds', [0 Inf]};
check(throws(@() tmpinvl2(kw{:}, 'r', 2, 'reduced', [3 3])), '1.0.1 reduced r > 1');
r = tmpinvl2(kw{:}, 'r', 1, 'reduced', [3 3]);
check(max(abs(r.x(:) - reshape(eye(4), [], 1))) < 1e-6, '1.0.1 reduced r = 1');
r = tmpinvl2(kw{:}, 'r', 2);
check(max(abs(r.x(:) - reshape(eye(4), [], 1))) < 1e-8, '1.0.1 full r = 2');
T4 = [7 1 4 0; 1 8 2 4; 0 2 9 3; 3 5 1 6];
for s = [1 1e-4 1e-9 1e6]
    r = tmpinvl2('b_row', sum(T4, 2) * s, 'b_col', sum(T4, 1)' * s, 'M', M4, ...
            'b_val', diag(T4) * s, 'bounds', [0 Inf], 'reduced', [3 3]);
    if s == 1, r0 = r; end
    check(all(isfinite(r.x(:))) && isequal(r.sweeps, r0.sweeps) && ...
          max(abs(r.x(:) / s - r0.x(:))) < 1e-6 * (1 + max(abs(r0.x(:)))), ...
          sprintf('1.0.1 reduced units %g', s));
end

if isempty(fails)
    fprintf('mtmpinvl2: all %d tests passed\n', n);
else
    fprintf('mtmpinvl2: %d of %d tests failed:\n', numel(fails), n);
    fprintf('  %s\n', fails{:});
    error('mtmpinvl2:test', 'tests failed');
end
end
