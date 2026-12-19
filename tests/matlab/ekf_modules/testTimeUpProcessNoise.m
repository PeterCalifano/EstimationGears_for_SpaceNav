function tests = testTimeUpProcessNoise
% Function-based tests of the process noise added by EKF_SlideWindow_FullCov_TimeUp, on a 1D free particle with
% white-noise acceleration of PSD q. Exact covariance growth from zero over a time t:
% P_pp = q t^3/3, P_pv = q t^2/2, P_vv = q t (Tapley, Schutz and Born, Statistical Orbit Determination, 2004,
% sec. 4.9). With n trapezoidal steps of h = t/n, the per-step error is q h^3/6 in P_pp only, and the transition
% matrix carries it unchanged, so P_pp = q t^3 (1/3 + 1/(6 n^2)).
tests = functiontests(localfunctions);
end

function setupOnce(~)
charThisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(charThisDir, "../../../"));
SetupPaths_EstimationGears;
addpath(fullfile(charThisDir, "..", "test_helpers"));
end

function setup(testCase)
ApplyFreeParticleDynamicsFixture(testCase);
end

%% Tests
function testSingleStepAddsTrapezoidNoise(testCase)
% One step of 2 s from zero covariance, q = 0.01: P = q [t^3/2, t^2/2; t^2/2, t]
[strDynParams, strFilterMutabConfig, strFilterConstConfig] = BuildFreeParticleTimeUpConfig(0.01, true);

dxStateCovPrior = RunTimeUp_(zeros(2), 2.0, strDynParams, strFilterMutabConfig, strFilterConstConfig);

dExpectedCov = [0.04, 0.02;
                0.02, 0.02];

testCase.verifyEqual(dxStateCovPrior, dExpectedCov, 'AbsTol', 1e-15, ...
    'The time update does not add the trapezoidal process noise of one step.');
end

function testSubdivisionConvergesToExactIntegral(testCase)
% 10 s from zero covariance, q = 0.01, in steps of 1 s (n = 10) and 0.1 s (n = 100):
% P_pp = 10 (1/3 + 1/(6 n^2)) = 3.35 and 3.3335, P_pv = 0.5, P_vv = 0.1
[strDynParams, strFilterMutabConfig, strFilterConstConfig] = BuildFreeParticleTimeUpConfig(0.01, true, 1.0);
dCovSteps10 = RunTimeUp_(zeros(2), 10.0, strDynParams, strFilterMutabConfig, strFilterConstConfig);

[strDynParams, strFilterMutabConfig, strFilterConstConfig] = BuildFreeParticleTimeUpConfig(0.01, true, 0.1);
dCovSteps100 = RunTimeUp_(zeros(2), 10.0, strDynParams, strFilterMutabConfig, strFilterConstConfig);

testCase.verifyEqual(dCovSteps10, [3.35, 0.5; 0.5, 0.1], 'RelTol', 1e-12);
testCase.verifyEqual(dCovSteps100, [3.3335, 0.5; 0.5, 0.1], 'RelTol', 1e-11);

% Second-order convergence of P_pp toward the exact q t^3/3
dExactPosVar = 10.0 / 3.0;
testCase.verifyEqual((dCovSteps10(1,1) - dExactPosVar) / (dCovSteps100(1,1) - dExactPosVar), 100.0, 'RelTol', 1e-6);
end

function testNoiseDisabledAddsNothing(testCase)
% Process noise disabled: P = Phi P0 Phi^T over 10 s, whatever the input noise
[strDynParams, strFilterMutabConfig, strFilterConstConfig] = BuildFreeParticleTimeUpConfig(0.01, false, 1.0);

dCovFromZero = RunTimeUp_(zeros(2), 10.0, strDynParams, strFilterMutabConfig, strFilterConstConfig);
dCovFromPrior = RunTimeUp_(diag([4.0, 0.25]), 10.0, strDynParams, strFilterMutabConfig, strFilterConstConfig);

% Phi = [1 10; 0 1]: P_pp = 4 + 0.25 * 100, P_pv = 0.25 * 10, P_vv = 0.25
testCase.verifyEqual(dCovFromZero, zeros(2), 'Covariance grows with process noise disabled.');
testCase.verifyEqual(dCovFromPrior, [29.0, 2.5; 2.5, 0.25], 'AbsTol', 1e-13);
end

%% Helpers
function dxStateCovPrior = RunTimeUp_(dxStateCov, dTargetTimetag, strDynParams, strFilterMutabConfig, strFilterConstConfig)
[~, dxStateCovPrior] = EKF_SlideWindow_FullCov_TimeUp([0.0; 1.0], ...
                                                      dxStateCov, ...
                                                      0.0, ...
                                                      dTargetTimetag, ...
                                                      strDynParams, ...
                                                      strFilterMutabConfig, ...
                                                      strFilterConstConfig);
end
