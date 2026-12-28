function tests = testApplyManoeuvreDeltaV
%% SIGNATURE
% tests = testApplyManoeuvreDeltaV
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Unit tests of ApplyManoeuvreDeltaV, in MATLAB and in the generated MEX function.
% Geometry: the thruster points along +X of the spacecraft, which is +Y of the world frame.
% Expected covariance: a pure magnitude error only acts along the thrust, with the standard
% deviation dSigmaMagErr * norm(DeltaV).
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    Function-based unit tests.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 24-12-2026  Pietro Califano, Claude (Opus 5.6)  First version.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% ApplyManoeuvreDeltaV, EnumManCovModel, SetupPaths_EstimationGears.
% -------------------------------------------------------------------------------------------------------------
tests = functiontests(localfunctions);
end

function setupOnce(~)
charThisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(charThisDir, '..', '..', '..'));
SetupPaths_EstimationGears;
end

%% Tests
function testBurnWithMagnitudeError(testCase)
% The burn changes the velocity, and its error only the variance of the velocity along the thrust.
VerifyBurnWithError_(testCase, @ApplyManoeuvreDeltaV);
end

function testBurnWithoutExecutionErrors(testCase)
% Without error sigmas the velocity changes and the covariance stays the same.
VerifyBurnWithoutErrors_(testCase, @ApplyManoeuvreDeltaV);
end

function testBurnCloseToState(testCase)
% A burn up to 1 s before or after the state changes it like a burn at the time of the state.
VerifyBurnCloseToState_(testCase, @ApplyManoeuvreDeltaV);
end

function testBurnAtAnotherTime(testCase)
% A burn more than 1 s from the state, also at the time of a window pose, is reported as not applied.
VerifyNoBurn_(testCase, @ApplyManoeuvreDeltaV);
end

function testBurnWithoutAttitude(testCase)
% Without the spacecraft attitude the direction of the errors is unknown: only the state changes.
strCase = BurnCase_();
[dxPost, dxCovPost, dCovDeltaV_W] = ApplyManoeuvreDeltaV(strCase.dxState, strCase.dxStateCov, ...
                                                         strCase.dTimetags, strCase.dDeltaV_W, ...
                                                         strCase.dTimetags(1), zeros(3, 3), ...
                                                         EnumManCovModel.MAG_DIR_THR, 0.02);

testCase.verifyEqual(dxPost(4:6), strCase.dxState(4:6) + strCase.dDeltaV_W);
testCase.verifyEqual(dxCovPost, strCase.dxStateCov);
testCase.verifyEqual(dCovDeltaV_W, zeros(3, 3));
end

function testGeneratedMexFunction(testCase)
% The generated function without heap memory must pass the same checks as the MATLAB function.
testCase.assumeTrue(~isempty(which('codegen')), 'MATLAB Coder is required.');
charBuildRoot = tempname;
mkdir(charBuildRoot);
testCase.addTeardown(@() RemoveBuild_(charBuildRoot));
addpath(charBuildRoot);

objConfig = coder.config('mex');
objConfig.EnableDynamicMemoryAllocation = false;
strCase = BurnCase_();
cellArgs = {strCase.dxState, strCase.dxStateCov, strCase.dTimetags, strCase.dDeltaV_W, 0, ...
            strCase.dDCM_WfromSC, coder.Constant(EnumManCovModel.MAG_DIR_THR), 0, 0};
codegen('-config', objConfig, 'ApplyManoeuvreDeltaV', ...
        '-args', cellArgs, '-nargout', '6', ...
        '-d', fullfile(charBuildRoot, 'build'), ...
        '-o', fullfile(charBuildRoot, 'ApplyManoeuvreDeltaV_test_mex'));

VerifyBurnWithError_(testCase, @ApplyManoeuvreDeltaV_test_mex);
VerifyBurnWithoutErrors_(testCase, @ApplyManoeuvreDeltaV_test_mex);
VerifyBurnCloseToState_(testCase, @ApplyManoeuvreDeltaV_test_mex);
VerifyNoBurn_(testCase, @ApplyManoeuvreDeltaV_test_mex);
end

%% Helpers
function strCase = BurnCase_()
% One state with an extra entry after position and velocity, and a full covariance.
strCase.dxState = [1000; -200; 50; 0.1; -0.2; 0.3; 7];
dCovRoot = tril(ones(7)) + diag(1:7);
strCase.dxStateCov = 1e-6 * (dCovRoot * transpose(dCovRoot));
strCase.dTimetags = [500; 400];

strCase.dDeltaV_W = [0; 2e-3; 0];
strCase.dDCM_WfromSC = [0, -1, 0; 1, 0, 0; 0, 0, 1];
end

function cellOut = RunBurn_(fcnApply, strCase, dManTimestamp, dSigmaMagErr)
cellOut = cell(1, 6);
[cellOut{:}] = fcnApply(strCase.dxState, strCase.dxStateCov, strCase.dTimetags, ...
                        strCase.dDeltaV_W, dManTimestamp, strCase.dDCM_WfromSC, ...
                        EnumManCovModel.MAG_DIR_THR, dSigmaMagErr, 0);
end

function VerifyBurnWithError_(testCase, fcnApply)
strCase = BurnCase_();
cellOut = RunBurn_(fcnApply, strCase, strCase.dTimetags(1), 0.02);

% Two percent of 2 mm/s along the world Y axis, and along the X axis of the thruster
dVariance = (4e-5)^2;
dExpectedCov = strCase.dxStateCov;
dExpectedCov(5, 5) = dExpectedCov(5, 5) + dVariance;

testCase.verifyEqual(cellOut{1}, [1000; -200; 50; 0.1; -0.198; 0.3; 7], 'AbsTol', 1e-15);
testCase.verifyEqual(cellOut{2}, dExpectedCov, 'AbsTol', 1e-20);
testCase.verifyEqual(cellOut{3}, diag([0, dVariance, 0]), 'AbsTol', 1e-20);
testCase.verifyEqual(cellOut{4}, diag([dVariance, 0, 0]), 'AbsTol', 1e-20);
testCase.verifyEqual(cellOut{5}, strCase.dDeltaV_W);
testCase.verifyTrue(cellOut{6});
end

function VerifyBurnWithoutErrors_(testCase, fcnApply)
strCase = BurnCase_();
cellOut = RunBurn_(fcnApply, strCase, strCase.dTimetags(1), 0);

testCase.verifyEqual(cellOut{1}, [1000; -200; 50; 0.1; -0.198; 0.3; 7], 'AbsTol', 1e-15);
testCase.verifyEqual(cellOut{2}, strCase.dxStateCov);
testCase.verifyEqual(cellOut{3}, zeros(3, 3));
testCase.verifyEqual(cellOut{4}, zeros(3, 3));
testCase.verifyEqual(cellOut{5}, strCase.dDeltaV_W);
testCase.verifyTrue(cellOut{6});
end

function VerifyBurnCloseToState_(testCase, fcnApply)
strCase = BurnCase_();
cellExpected = RunBurn_(fcnApply, strCase, strCase.dTimetags(1), 0.02);

for dTimeOffset_s = [-1, -0.01, 1]
    cellOut = RunBurn_(fcnApply, strCase, strCase.dTimetags(1) + dTimeOffset_s, 0.02);

    testCase.verifyTrue(cellOut{6});
    testCase.verifyEqual(cellOut, cellExpected);
end
end

function VerifyNoBurn_(testCase, fcnApply)
strCase = BurnCase_();

for dManTimestamp = [strCase.dTimetags(2), strCase.dTimetags(1) + [-1.01, 1.01]]
    cellOut = RunBurn_(fcnApply, strCase, dManTimestamp, 0.02);

    testCase.verifyEqual(cellOut{1}, strCase.dxState);
    testCase.verifyEqual(cellOut{2}, strCase.dxStateCov);
    testCase.verifyEqual(cellOut{3}, zeros(3, 3));
    testCase.verifyEqual(cellOut{4}, zeros(3, 3));
    testCase.verifyEqual(cellOut{5}, zeros(3, 1));
    testCase.verifyFalse(cellOut{6});
end
end

function RemoveBuild_(charBuildRoot)
clear ApplyManoeuvreDeltaV_test_mex
rmpath(charBuildRoot);
rmdir(charBuildRoot, 's');
end
