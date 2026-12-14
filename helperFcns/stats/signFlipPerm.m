function [p,pMin,rMean] = signFlipPerm(r,opts)
% signFlipPerm  Exact sign-flip permutation test that a set of values is centred on zero.
%
%   p = signFlipPerm(r)                  r a vector: one test
%   p = signFlipPerm(R,'dim',1)          R a matrix: one test per column
%   p = signFlipPerm(R,'dim',2)          one test per row
%   p = signFlipPerm(R,'dim','all')      every value of R in a single test
%   [p,pMin,rMean] = signFlipPerm(r,'sided','two','maxExact',14,'nPerm',4000,'seed',0)
%
%   Give it one number per independent repetition, typically one per trial:
%   the response of that trial minus its own baseline. Under the null
%   hypothesis (no response) each number is noise that is as likely to be
%   positive as negative, so flipping the sign of any subset of them gives
%   data that were just as likely as the data observed. With n numbers there
%   are 2^n such sign patterns. p is the fraction of them whose sum is at
%   least as large as the observed sum.
%
%   Up to 'maxExact' values every pattern is enumerated and p is exact.
%   Above that, 'nPerm' random patterns are drawn and the observed pattern
%   is counted with them, so p is never zero (Phipson & Smyth 2010).
%
%   One test or several: 
%   ------------------------------
%   All the values of one test are treated as repetitions of the same
%   measurement. That is right for the trials of one cell. It is wrong for a
%   trials-by-cells matrix taken as a whole: 6 trials of 3 cells pooled into
%   "18 trials" is a different test with a much smaller p. So a vector is
%   one test, and for a matrix 'dim' names the dimension that holds the
%   trials: 1 tests each column, 2 tests each row, and 'all' pools every
%   value on purpose. A matrix passed without 'dim' is NOT pooled: it is
%   tested column by column, as most MATLAB functions would, with a warning
%   (signFlipPerm:matrixWithoutDim) because the layout was not stated.
%
%   What the test assumes
%   ---------------------
%   1. The values of one test are independent of each other.
%   2. Under the null hypothesis each value is SYMMETRIC about zero; a mean
%      of zero is not enough. A difference of two window means from the same
%      trial (response window minus baseline window) is close to symmetric
%      even when the signal itself is skewed. A peak is not: the largest of
%      several noise samples is positive on average, so "peak minus
%      baseline" rejects far too often. Left-skewed values also reject too
%      often one-sided. To check, run the same test on a stretch of the
%      recording with no stimulus: it should pass at about the rate alpha.
%
%   The smallest p it can return (pMin)
%   -----------------------------------
%   The observed data are themselves one of the 2^n equally likely sign
%   patterns, and that pattern always reaches its own sum. So p cannot be
%   below 1/2^n however strong the response: 1/16 for 4 values, 1/32 for 5,
%   1/64 for 6, 1/1024 for 10. One-sided, a test at alpha = 0.05 therefore
%   needs at least 5 values and one at alpha = 0.025 at least 6; with fewer,
%   nothing can pass. Two-sided the floor is twice that, because the pattern
%   with every sign flipped has the same absolute sum. A value that is
%   exactly zero is unchanged by a flip, so it does not count towards n in
%   pMin. In the Monte Carlo regime the floor is 1/(nPerm + 1): the observed
%   pattern, counted once among the nPerm draws. With the defaults that is
%   1/4001, which is HIGHER than the exact floor at 14 values (1/16384);
%   raise 'nPerm' or 'maxExact' when smaller p-values are needed, for
%   example to correct for many tests.
%   pMin is returned so that "not significant" can be told apart from
%   "could not have been significant with this many trials".
%
%   Inputs
%     r   vector, or matrix with 'dim'. NaN and Inf entries are dropped test
%         by test, so columns padded with NaN to different trial counts work.
%
%   Name-value
%     'dim'        1, 2 or 'all'; see above. Not needed for a vector.
%     'sided'      'one' (default): is the sum larger than chance, that is,
%                  an INCREASE. To test for a decrease pass -r.
%                  'two': is the sum far from zero in either direction.
%     'maxExact'   enumerate all 2^n patterns up to this many values.
%                  Default 14 (16384 patterns). The patterns take 8*n*2^n
%                  bytes: 2 MB at 14, 170 MB at 20.
%     'nPerm'      random patterns drawn above maxExact. Default 4000.
%     'seed'       seed of the random patterns. Default 0. Every test of a
%                  matrix uses the same seed, so the result for a column
%                  equals a call on that column alone.
%     'minTrials'  with fewer values than this p is NaN. Default 4.
%
%   Outputs
%     Scalars for one test; 1-by-nColumns for 'dim',1; nRows-by-1 for 'dim',2.
%     p      the p-value; NaN with fewer than 'minTrials' values.
%     pMin   the smallest p this test could have returned.
%     rMean  mean of the values that entered the test.
%
%   Example
%     nTrials = 8;
%     nCells = 3;
%     baseline = randn(nTrials,nCells);        % per-trial baseline-window mean
%     response = randn(nTrials,nCells);        % per-trial response-window mean
%     response(:,1) = response(:,1) + 2;       % only cell 1 responds
%     [p,pMin] = signFlipPerm(response - baseline,'dim',1)
%     % p and pMin are 1-by-3 row vectors: one value per column, that is, per
%     % cell, in column order. Every pMin is 1/2^8 = 0.0039 because every
%     % cell has 8 trials. With 'dim',2 on the transposed matrix they would
%     % be 3-by-1; for a single vector they are scalars.
%
%   References
%     Fisher RA (1935) The Design of Experiments, chapter III (the
%       randomization test on paired differences).
%     Phipson B, Smyth GK (2010) Permutation P-values should never be zero.
%       Stat Appl Genet Mol Biol 9: Article 39.
%     See also: https://github.com/netneurolab/netneurotools/blob/main/netneurotools/stats/permutation_test.py

arguments
    r double
    opts.dim {mustBeDim} = []
    opts.sided (1,:) char {mustBeMember(opts.sided,{'one','two'})} = 'one'
    opts.maxExact (1,1) double {mustBeInteger,mustBeNonnegative} = 14
    opts.nPerm (1,1) double {mustBeInteger,mustBePositive} = 4000
    opts.seed (1,1) double = 0
    opts.minTrials (1,1) double = 4
end

dim = trialDimension(r,opts.dim);
if isequal(dim,1)
    samples = num2cell(r,1);
    outSize = [1 size(r,2)];
elseif isequal(dim,2)
    samples = num2cell(r,2);
    outSize = [size(r,1) 1];
else
    samples = {r};
    outSize = [1 1];
end

p = nan(outSize);
pMin = nan(outSize);
rMean = nan(outSize);
for k = 1:numel(samples)
    [p(k),pMin(k),rMean(k)] = oneTest(samples{k}(:),opts);
end
end

%% ---- one sign-flip permutation test on one set of values ----
function [p,pMin,rMean] = oneTest(r,opts)
p = NaN;
pMin = NaN;
rMean = NaN;
r = r(isfinite(r));
n = numel(r);
if n == 0
    return
end
rMean = mean(r);

exact = n <= opts.maxExact;
if exact
    % the observed pattern always counts; two-sided, so does its mirror
    % image. Flipping an exact zero changes nothing, hence nnz and not n.
    nReached = 1 + strcmp(opts.sided,'two');
    pMin = min(1,nReached/2^nnz(r));
else
    pMin = 1/(opts.nPerm + 1);
end
if n < opts.minTrials
    return
end

obs = sum(r);
if exact
    % eg n = 3
    % dec2bin      signs
    % 000        -1 -1 -1    every value flipped
    % 001        -1 -1 +1
    % 010        -1 +1 -1
    % 011        -1 +1 +1
    % 100        +1 -1 -1
    % 101        +1 -1 +1
    % 110        +1 +1 -1
    % 111        +1 +1 +1    nothing flipped: the data as observed
    signs = 2*(dec2bin(0:2^n-1,n) - '0') - 1;      % 2^n-by-n of +1/-1, every pattern once
    null = signs*r;

else 
    % monte carlo
    stream = RandStream('threefry','Seed',opts.seed);
    signs = 2*(rand(stream,opts.nPerm,n) > 0.5) - 1;
    null = [signs*r; obs];                          % the observed pattern, counted once
end

% Two patterns with the same sum can differ in the last bits. The tolerance
% that calls them equal scales with the data, so p does not depend on the
% units the values are in.
tol = 1e-12*sum(abs(r));
switch opts.sided
    case 'one'
        p = mean(null >= obs - tol);
    case 'two'
        p = mean(abs(null) >= abs(obs) - tol);
end
end

%% ---- which dimension holds the trials ----
function dim = trialDimension(r,dim)
if ~isempty(dim)
    if isnumeric(dim) && ~ismatrix(r)
        error('signFlipPerm:dimNeedsMatrix', ...
            ['''dim'',%d needs a vector or a matrix, and r has %d dimensions. ' ...
             'Pass ''dim'',''all'' to put every value in one test.'],dim,ndims(r));
    end
    if ~isnumeric(dim)
        dim = 'all';
    end
    return
end
if isvector(r) || isempty(r)
    dim = 'all';
elseif ismatrix(r)
    warning('signFlipPerm:matrixWithoutDim', ...
        ['r is a %d-by-%d matrix and ''dim'' was not given. Each of its %d columns is ' ...
         'tested separately, with the %d rows as trials; the columns are not pooled. ' ...
         'State the layout to silence this warning: ''dim'',1 (trials down the rows), ' ...
         '''dim'',2 (trials along the columns) or ''dim'',''all'' (every value is a ' ...
         'trial of one single test).'],size(r,1),size(r,2),size(r,2),size(r,1));
    dim = 1;
else
    error('signFlipPerm:arrayWithoutDim', ...
        ['r has %d dimensions and ''dim'' was not given. Pass a vector, a matrix with ' ...
         '''dim'',1 or ''dim'',2, or ''dim'',''all'' to put every value in one test.'],ndims(r));
end
end

%% ---- validator for 'dim' ----
function mustBeDim(dim)
isAll = (ischar(dim) || isstring(dim)) && isscalar(string(dim)) && strcmpi(dim,'all');
isOneOrTwo = isnumeric(dim) && isscalar(dim) && any(dim == [1 2]);
if ~(isempty(dim) || isAll || isOneOrTwo)
    error('signFlipPerm:badDim','''dim'' must be 1, 2 or ''all''.');
end
end
