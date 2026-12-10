function testSignFlipPerm()
% testSignFlipPerm  Unit test for the exact sign-flip permutation test.
% Pins the p-value against an independent enumeration, the smallest
% attainable p in each regime, independence from the units of the data, and
% the rule that a matrix is never pooled into one test unless that is asked
% for. The statistical checks (false-positive rate, power, what happens when
% the symmetry assumption is broken) run on simulated noise with a fixed seed.
addpath(fileparts(fileparts(mfilename('fullpath'))));   % tests/ root
testConfig();

prevRng = rng;
restoreRng = onCleanup(@() rng(prevRng));
rng(1,'twister');

% CASE 1: exact p equals an independent enumeration, one- and two-sided
for n = 4:10
    for rep = 1:5
        r = 0.1*randn(n,1) + 0.03;
        [want1,want2] = bruteForce(r);
        got1 = signFlipPerm(r);
        got2 = signFlipPerm(r,'sided','two');
        assert(abs(got1 - want1) < 1e-15,'one-sided p wrong at n = %d: %g vs %g',n,got1,want1);
        assert(abs(got2 - want2) < 1e-15,'two-sided p wrong at n = %d: %g vs %g',n,got2,want2);
    end
end

% CASE 2: values that can be worked out by hand
allPos = [0.8 1.1 0.4 0.9 1.3 0.6];
assert(signFlipPerm(allPos) == 1/64,'6 positive values: one-sided p must be 1/64');
assert(signFlipPerm(allPos,'sided','two') == 2/64,'6 positive values: two-sided p must be 2/64');
% one small negative value: only "flip nothing" and "flip the negative one" reach the sum
assert(signFlipPerm([0.8 1.1 0.4 0.9 1.3 -0.1]) == 2/64,'5 of 6 positive: p must be 2/64');
assert(signFlipPerm(-allPos) == 1,'a clear decrease is not an increase: one-sided p must be 1');
assert(signFlipPerm(-allPos,'sided','two') == 2/64,'two-sided must see the decrease');
assert(signFlipPerm(allPos) == signFlipPerm(allPos'),'row and column vectors must agree');
[~,~,m] = signFlipPerm(allPos);
assert(abs(m - mean(allPos)) < 1e-15,'rMean is the mean of the values');

% CASE 3: pMin is the smallest p the test could have returned
[p,pMin] = signFlipPerm(allPos);
assert(pMin == 1/64 && p == pMin,'exact one-sided floor is 1/2^n');
[p,pMin] = signFlipPerm(allPos,'sided','two');
assert(pMin == 2/64 && p == pMin,'exact two-sided floor is 2/2^n');
% an exact zero is unchanged by a flip: 4 informative values out of 6
[p,pMin] = signFlipPerm([0 0 1 2 3 4]);
assert(pMin == 1/16 && p == pMin,'zeros do not count towards the floor');
[p,pMin] = signFlipPerm(zeros(1,6));
assert(p == 1 && pMin == 1,'all zeros: p = pMin = 1');
% Monte Carlo regime: the observed pattern counted once among nPerm draws
big = abs(randn(1,20)) + 0.1;
[p,pMin] = signFlipPerm(big);
assert(pMin == 1/4001 && p == pMin,'Monte Carlo floor is 1/(nPerm+1), got pMin %g, p %g',pMin,p);
[p,pMin] = signFlipPerm(big,'nPerm',999);
assert(pMin == 1/1000 && p == pMin,'Monte Carlo floor follows nPerm');
[p,pMin] = signFlipPerm(big(1:16),'maxExact',16);
assert(pMin == 1/2^16 && p == pMin,'raising maxExact restores the exact floor');
% the floor is reported even when there are too few values to test
[p,pMin] = signFlipPerm([1 2 3]);
assert(isnan(p) && pMin == 1/8,'below minTrials: p NaN, pMin still 1/2^n');

% CASE 4: p does not depend on the units of the data
r = 0.1*randn(8,1) + 0.03;
p0 = signFlipPerm(r);
for s = 10.^[-15 -12 -9 -3 3 9 15]
    assert(signFlipPerm(r*s) == p0,'p changed when the data were multiplied by %g',s);
end
% tied sums: integers give the exact answer, and any multiple must match it
for rep = 1:50
    k = randi([-3 6],10,1);
    want = signFlipPerm(k);
    for c = pi*10.^[-14 -6 0 3 6 12]
        assert(signFlipPerm(k*c) == want,'tied data: p changed at scale %g',c);
    end
end

% CASE 5: NaN and Inf are dropped; too few values give NaN
assert(signFlipPerm([1 2 NaN 3 4 Inf]) == 1/16,'non-finite values must be dropped');
assert(isnan(signFlipPerm([])),'empty input: p NaN');
assert(isnan(signFlipPerm(5)),'one value: p NaN');
assert(signFlipPerm([1 2 3],'minTrials',3) == 1/8,'minTrials is adjustable');
assert(signFlipPerm(int16([1 2 3 4 -1])) == signFlipPerm([1 2 3 4 -1]),'integer input');

% CASE 6: a vector never warns
lastwarn('');
signFlipPerm(allPos);
signFlipPerm(allPos');
[~,id] = lastwarn;
assert(isempty(id),'a vector must not warn (%s)',id);

% CASE 7: a matrix is one test per column or row when 'dim' says so, and
% each result equals the call on that column or row alone
R = randn(6,3);
R(:,1) = abs(R(:,1)) + 0.1;                 % column 1 all positive
R(5:6,3) = NaN;                             % column 3 has 4 trials
lastwarn('');
[pC,pMinC,mC] = signFlipPerm(R,'dim',1);
[pR,pMinR] = signFlipPerm(R','dim',2);
[~,id] = lastwarn;
assert(isempty(id),'a matrix with ''dim'' must not warn (%s)',id);
assert(isequal(size(pC),[1 3]) && isequal(size(pR),[3 1]),'output shape follows dim');
for j = 1:3
    [pj,pMinj,mj] = signFlipPerm(R(:,j));
    assert(pC(j) == pj && pMinC(j) == pMinj && mC(j) == mj,'column %d differs from its own test',j);
    assert(pR(j) == pj && pMinR(j) == pMinj,'row %d differs from its own test',j);
end
assert(pC(1) == 1/64 && pMinC(3) == 1/16,'per-column trial counts');
% Monte Carlo columns too (the same seed for every column)
Rbig = randn(20,2) + 0.4;
pB = signFlipPerm(Rbig,'dim',1,'seed',3);
assert(pB(1) == signFlipPerm(Rbig(:,1),'seed',3) && pB(2) == signFlipPerm(Rbig(:,2),'seed',3), ...
    'Monte Carlo columns differ from their own tests');

% CASE 8: pooling a matrix happens only on request
lastwarn('');
pAll = signFlipPerm(R,'dim','all');
[~,id] = lastwarn;
assert(isempty(id),'''dim'',''all'' must not warn (%s)',id);
assert(isscalar(pAll) && pAll == signFlipPerm(R(:)),'''dim'',''all'' is the test on every value');
assert(signFlipPerm(R,'dim',"all") == pAll,'string "all" accepted');

% CASE 9: a matrix without 'dim' warns and is NOT pooled
warnState = warning('on','signFlipPerm:matrixWithoutDim');
restoreWarn = onCleanup(@() warning(warnState));
lastwarn('');
[~,pDefault] = evalc('signFlipPerm(R)');                    % evalc keeps the warning text out of the log
[~,id] = lastwarn;
assert(strcmp(id,'signFlipPerm:matrixWithoutDim'),'a matrix without ''dim'' must warn, got "%s"',id);
assert(isequaln(pDefault,pC),'a matrix without ''dim'' must be tested column by column');
assert(~isequaln(pDefault,pAll),'a matrix without ''dim'' must not be pooled');

% CASE 10: arrays with more than two dimensions need 'dim','all'; bad options error
A = randn(4,3,2);
assert(threw(@() signFlipPerm(A)),'a 3-D array without ''dim'' must error');
assert(threw(@() signFlipPerm(A,'dim',1)),'a 3-D array with ''dim'',1 must error');
assert(signFlipPerm(A,'dim','all') == signFlipPerm(A(:)),'a 3-D array pools with ''dim'',''all''');
assert(threw(@() signFlipPerm(allPos,'dim',3)),'''dim'',3 must error');
assert(threw(@() signFlipPerm(allPos,'dim','rows')),'''dim'',''rows'' must error');
assert(threw(@() signFlipPerm(allPos,'sided','less')),'''sided'',''less'' must error');

% CASE 11: Monte Carlo is reproducible and agrees with the enumeration
r = randn(30,1) + 0.3;
assert(signFlipPerm(r) == signFlipPerm(r),'same seed, same p');
pSeeds = arrayfun(@(s) signFlipPerm(r,'seed',s),0:5);
assert(numel(unique(pSeeds)) > 1,'other seeds draw other patterns');
worst = 0;
for rep = 1:100
    r = randn(12,1) + 0.4;
    worst = max(worst,abs(signFlipPerm(r) - signFlipPerm(r,'maxExact',0)));
end
assert(worst < 0.03,'Monte Carlo strays from the exact p by %g',worst);

% CASE 12: false-positive rate under symmetric noise is at most alpha, in
% both regimes, and the test has power when there is an effect
nSim = 2000;
se = sqrt(0.05*0.95/nSim);
ns = [6 10 20];
minPower = [0.3 0.8 0.95];                  % a 1 SD effect; 6 trials can do little
for k = 1:numel(ns)
    n = ns(k);
    pNull = nan(nSim,1);
    pEffect = nan(nSim,1);
    for i = 1:nSim
        pNull(i) = signFlipPerm(randn(n,1),'seed',i);
        pEffect(i) = signFlipPerm(randn(n,1) + 1,'seed',i);
    end
    fpr = mean(pNull <= 0.05);
    assert(fpr <= 0.05 + 3*se,'n = %d: false-positive rate %.3f above 0.05',n,fpr);
    assert(fpr >= 0.02,'n = %d: false-positive rate %.3f, far too conservative',n,fpr);
    power = mean(pEffect <= 0.05);
    assert(power > minPower(k),'n = %d: power %.2f on a 1 SD effect',n,power);
end

% CASE 13: the symmetry assumption, as the help text states it. Skewed
% frames, 10 trials: a difference of window means stays near alpha; a peak
% minus baseline and left-skewed values do not. These pin the documented
% limits of the test, they are not properties to rely on.
n = 10;
[pDiff,pPeak,pLeft] = deal(nan(nSim,1));
for i = 1:nSim
    F = -log(rand(n,15));                                   % right-skewed noise, 15 frames
    pDiff(i) = signFlipPerm(mean(F(:,6:9),2) - mean(F(:,1:5),2));
    pPeak(i) = signFlipPerm(max(F(:,6:9),[],2) - mean(F(:,1:5),2));
    pLeft(i) = signFlipPerm(1 + log(rand(n,1)));            % zero mean, left-skewed
end
assert(mean(pDiff <= 0.05) <= 0.05 + 3*se,'window-mean difference: rate %.3f',mean(pDiff <= 0.05));
assert(mean(pPeak <= 0.05) > 0.5,'peak minus baseline should reject far too often (%.2f)',mean(pPeak <= 0.05));
assert(mean(pLeft <= 0.05) > 0.08,'left-skewed values should reject too often (%.3f)',mean(pLeft <= 0.05));

fprintf('testSignFlipPerm: all cases passed\n');
end

function [p1,p2] = bruteForce(r)
% every sign pattern in a loop, independent of the function under test
n = numel(r);
obs = sum(r);
tol = 1e-9*sum(abs(r));
c1 = 0;
c2 = 0;
for k = 0:2^n-1
    s = 1 - 2*bitget(k,1:n)';
    v = sum(s.*r);
    c1 = c1 + (v >= obs - tol);
    c2 = c2 + (abs(v) >= abs(obs) - tol);
end
p1 = c1/2^n;
p2 = c2/2^n;
end

function tf = threw(f)
tf = false;
try
    f();
catch
    tf = true;
end
end
