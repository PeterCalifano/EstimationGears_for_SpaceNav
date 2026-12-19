function tests = testEvalMappedProcessNoiseFOGM
% Function-based unit tests of evalMappedProcessNoiseFOGM. The finite-step variance of a first-order
% Gauss-Markov process x' = -x/tau + w over a step dt is q tau/2 (1 - exp(-2 dt/tau)); the literals below are
% this expression evaluated with 30 significant digits outside MATLAB (q tau/2 is only its limit for dt >> tau).
tests = functiontests(localfunctions);
end

function setupOnce(~)
charThisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(charThisDir, "../../../../"));
SetupPaths_EstimationGears;
end

%% Tests
function testTimeConstantInputMatchesLiterals(testCase)
% Time constants as input: tau = [100, 500, 2000] s, dt = 5 s
dSigma2WN = [2e-6; 1e-4; 3e-8];
dTimeConst = [100.0; 500.0; 2000.0];   % [s]

dProcessNoiseCov = evalMappedProcessNoiseFOGM(5.0, dSigma2WN, dTimeConst, 1.0, false);

dExpectedDiag = [9.51625819640404318586e-6; 4.95033167331117454682e-4; 1.49625624219530602530e-7];

testCase.verifyEqual(dProcessNoiseCov, diag(dExpectedDiag), 'RelTol', 1e-13);
end

function testRateInputMatchesLiterals(testCase)
% Beta variant: the input holds the rates 1/tau. Same process as the time-constant test
dSigma2WN = [2e-6; 1e-4; 3e-8];
dRates = 1.0 ./ [100.0; 500.0; 2000.0];   % [1/s]

dProcessNoiseCov = evalMappedProcessNoiseFOGM(5.0, dSigma2WN, dRates, 1.0, true);

dExpectedDiag = [9.51625819640404318586e-6; 4.95033167331117454682e-4; 1.49625624219530602530e-7];

testCase.verifyEqual(dProcessNoiseCov, diag(dExpectedDiag), 'RelTol', 1e-13, ...
    'Beta variant does not convert each rate to its own time constant.');
end

function testEqualTimeConstantsGiveEqualVariances(testCase)
% Three axes with the same q and tau must get the same variance, in both input variants
dSigma2WN = 1e-4 * ones(3, 1);
dExpectedDiag = 4.95033167331117454682e-4 * ones(3, 1);   % q = 1e-4, tau = 500 s, dt = 5 s

dCovFromTimeConst = evalMappedProcessNoiseFOGM(5.0, dSigma2WN, 500.0 * ones(3, 1), 1.0, false);
dCovFromRate = evalMappedProcessNoiseFOGM(5.0, dSigma2WN, ones(3, 1) / 500.0, 1.0, true);

testCase.verifyEqual(diag(dCovFromTimeConst), dExpectedDiag, 'RelTol', 1e-13);
testCase.verifyEqual(diag(dCovFromRate), dExpectedDiag, 'RelTol', 1e-13, ...
    'Beta variant gives different variances to axes with equal rates.');
end

function testZeroRateGivesZeroVariance(testCase)
% A zero rate (or zero time constant) gives a zero variance on that axis, without NaN on the others
dSigma2WN = 1e-4 * ones(3, 1);

dCovFromRate = evalMappedProcessNoiseFOGM(5.0, dSigma2WN, [0.0; 1.0 / 500.0; 1.0 / 500.0], 1.0, true);
dCovFromTimeConst = evalMappedProcessNoiseFOGM(5.0, dSigma2WN, [500.0; 0.0; 500.0], 1.0, false);

testCase.verifyEqual(diag(dCovFromRate), [0.0; 4.95033167331117454682e-4; 4.95033167331117454682e-4], 'RelTol', 1e-13);
testCase.verifyEqual(diag(dCovFromTimeConst), [4.95033167331117454682e-4; 0.0; 4.95033167331117454682e-4], 'RelTol', 1e-13);
end

function testOverrideOnlyAtDefaultStep(testCase)
% The override matrix is returned as it is when the step equals the default step, and ignored otherwise
dSigma2WN = 5e-7 * ones(2, 1);
dTimeConst = [50.0; 50.0];   % [s]
dOverrideCov = [1.0, 0.5; 0.5, 2.0];

dCovAtDefault = evalMappedProcessNoiseFOGM(7.5, dSigma2WN, dTimeConst, 7.5, false, dOverrideCov);
dCovOffDefault = evalMappedProcessNoiseFOGM(7.5, dSigma2WN, dTimeConst, 5.0, false, dOverrideCov);

testCase.verifyEqual(dCovAtDefault, dOverrideCov);
testCase.verifyEqual(dCovOffDefault, diag(3.23977224147852657135e-6 * ones(2, 1)), 'RelTol', 1e-13);
end
