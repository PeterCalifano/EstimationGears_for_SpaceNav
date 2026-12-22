function tests = testUpdateFullStateCovariance
% Function-based tests of the covariance update of a sliding-window state. Only the current state moves, so the
% covariance of the whole state follows from the transition matrix blkdiag(Phi, I).
%
% 22-12-2026    Pietro Califano, Claude (Opus 5.6)     First implementation.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
charRepoDir = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
    fullfile(charRepoDir, 'matlab', 'ekf_modules', 'components')));
end

%% Tests
function testAllValidPosesFollowTheCurrentState(testCase)
% The covariance has room for 50 poses. The longer window has more than 255 states.
[dStateCov, dTransition] = BuildWindowProblem_(21, 50);
for ui8NumPoses = uint8([13, 45])
    dUpdatedCov = UpdateWithWindow_(dStateCov, dTransition, ui8NumPoses);

    % Poses after the last valid one keep their covariance.
    ui32ValidEntries = 1:(21 + 6 * double(ui8NumPoses));
    dFullTransition = blkdiag(dTransition, eye(6 * double(ui8NumPoses)));
    dExpectedCov = dStateCov;
    dExpectedCov(ui32ValidEntries, ui32ValidEntries) = ...
        dFullTransition * dStateCov(ui32ValidEntries, ui32ValidEntries) * dFullTransition';

    verifyEqual(testCase, dUpdatedCov, dExpectedCov, 'AbsTol', 1e-10);
end
end

function testEmptyWindowUpdatesOnlyTheCurrentState(testCase)
[dStateCov, dTransition] = BuildWindowProblem_(21, 2);
dUpdatedCov = UpdateWithWindow_(dStateCov, dTransition, uint8(0));

dExpectedCov = dStateCov;
dExpectedCov(1:21, 1:21) = dTransition * dStateCov(1:21, 1:21) * dTransition';
verifyEqual(testCase, dUpdatedCov, dExpectedCov, 'AbsTol', 1e-10);
end

%% Helpers
function [dStateCov, dTransition] = BuildWindowProblem_(dNumStates, dNumPoses)
% Build a full covariance and a transition matrix of the current state.
dSize = dNumStates + 6 * dNumPoses;
dRoot = eye(dSize) + 0.1 * reshape(sin(1:dSize^2), dSize, dSize);
dStateCov = dRoot * dRoot';
dTransition = eye(dNumStates) + 0.2 * reshape(cos(1:dNumStates^2), dNumStates, dNumStates);
end

function dUpdatedCov = UpdateWithWindow_(dStateCov, dTransition, ui8NumPoses)
% Propagate the current block and update the rest of the covariance; each pose has 7 states and 6 errors.
ui8CurrentStates = uint8(1:size(dTransition, 1));
dCurrentCov = dTransition * dStateCov(ui8CurrentStates, ui8CurrentStates) * dTransition';
dUpdatedCov = UpdateFullStateCovariance(dTransition, dStateCov, dCurrentCov, ui8CurrentStates, ui8NumPoses, uint8(7));
end
