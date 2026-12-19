function ApplyFreeParticleDynamicsFixture(testCase)
%% SIGNATURE
% ApplyFreeParticleDynamicsFixture(testCase)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Write PropagateDyn and ComputeDynMatrix for a 1D free particle (state [x; v], constant velocity) into a
% temporary folder and put that folder first on the path for the duration of the test. The time update
% EKF_SlideWindow_FullCov_TimeUp calls these two names; the files are not kept in the repository so that they
% never shadow a user's dynamics on the library path.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% testCase  (1,1) matlab.unittest.TestCase   Test case that owns the fixtures.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% [-]
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 19-12-2026    Pietro Califano, Claude    First version, for the process noise tests of the time update.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% [-]
% -------------------------------------------------------------------------------------------------------------

%% Function code
objTmpFolder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);

% Free-particle propagation: x(t + dt) = x(t) + v dt, v constant
cellPropagateDyn = {
    'function [dxStateOut, dTimetagOut, strDynParams] = PropagateDyn(dxState, dTimetag, dDeltaTime, ~, strDynParams, ~, ~)'
    'dxStateOut = [dxState(1) + dxState(2) * dDeltaTime; dxState(2)];'
    'dTimetagOut = dTimetag + dDeltaTime;'
    'end'};

% Free-particle dynamics matrix: d[x; v]/dt = [0 1; 0 0] [x; v]
cellComputeDynMatrix = {
    'function dDynMatrix = ComputeDynMatrix(~, ~, ~, ~, ~)'
    'dDynMatrix = [0, 1; 0, 0];'
    'end'};

writelines(cellPropagateDyn, fullfile(objTmpFolder.Folder, 'PropagateDyn.m'));
writelines(cellComputeDynMatrix, fullfile(objTmpFolder.Folder, 'ComputeDynMatrix.m'));

testCase.applyFixture(matlab.unittest.fixtures.PathFixture(objTmpFolder.Folder));

end
