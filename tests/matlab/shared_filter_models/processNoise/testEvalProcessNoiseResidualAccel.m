classdef testEvalProcessNoiseResidualAccel < matlab.unittest.TestCase
    %% DESCRIPTION
    % Compare the discrete process noise of position, velocity and an FOGM residual acceleration with a Van
    % Loan matrix exponential of the continuous model, which shares no formula with the closed forms.
    % -------------------------------------------------------------------------------------------------------------
    %% CHANGELOG
    % 15-12-2026  Pietro Califano, Claude (Opus 5.5)  First version, regression test for the Q_vv, Q_rv and
    %                                                 Q_va blocks.
    % 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Cover beta*T from 1e-6 to 1.5 at relative tolerance 1e-12.
    % -------------------------------------------------------------------------------------------------------------
    %% DEPENDENCIES
    % evalProcessNoiseResidualAccel, ComputeVanLoanProcessNoiseCov (test helper), SetupPaths_EstimationGears.
    % -------------------------------------------------------------------------------------------------------------

    methods (TestClassSetup)
        function addProjectPaths(~)
            charThisDir = fileparts(mfilename('fullpath'));
            addpath(fullfile(charThisDir, '..', '..', '..', '..'));
            SetupPaths_EstimationGears;
            addpath(fullfile(charThisDir, '..', '..', 'test_helpers'));
        end
    end

    properties (TestParameter)
        % Steps and time constants with beta*T from 1e-6 to 1.5 per axis: the random-walk limit, the
        % backend regime (60 s steps, tau of 6000 to 43200 s), values around the series threshold beta*T = 1
        % and decorrelated cases.
        strCase = struct( ...
            'RandomWalkLimit', struct('dDeltaTstep_s', 10.0, 'dTimeConst_s', 10.0 ./ [1.0e-6; 1.0e-5; 1.0e-4], ...
                                      'dSigma2WN', [1.0e-12; 2.0e-12; 5.0e-13]), ...
            'BackendRegime', struct('dDeltaTstep_s', 60.0, 'dTimeConst_s', [43200.0; 21600.0; 6000.0], ...
                                    'dSigma2WN', [1.0e-14; 4.0e-14; 1.0e-13]), ...
            'Moderate', struct('dDeltaTstep_s', 10.0, 'dTimeConst_s', 10.0 ./ [0.03; 0.1; 0.5], ...
                               'dSigma2WN', [1.0e-10; 1.0e-10; 1.0e-10]), ...
            'AroundThreshold', struct('dDeltaTstep_s', 10.0, 'dTimeConst_s', 10.0 ./ [0.999; 1.0; 1.001], ...
                                      'dSigma2WN', [1.0e-8; 2.0e-8; 3.0e-8]), ...
            'SlowDecay', struct('dDeltaTstep_s', 60.0, 'dTimeConst_s', [300.0; 450.0; 600.0], ...
                                'dSigma2WN', [1.0e-12; 2.0e-12; 5.0e-13]), ...
            'MediumDecay', struct('dDeltaTstep_s', 10.0, 'dTimeConst_s', [50.0; 75.0; 90.0], ...
                                  'dSigma2WN', [2.0e-10; 1.0e-10; 3.0e-10]), ...
            'FastDecay', struct('dDeltaTstep_s', 3.0, 'dTimeConst_s', [2.0; 4.0; 6.0], ...
                                'dSigma2WN', [1.0; 0.5; 2.0]))
    end

    methods (Test)
        function testBlocksMatchVanLoanPerAxis(testCase, strCase)
            % Each entry of the 3x3 per-axis covariance of [r, v, a] equals the Van Loan integral of
            % rdot = v, vdot = a, adot = -a/tau + w to a relative tolerance of 1e-12.
            [dPosVelProcessQcov, dUnmodelAccProcessQcov, dPosUnmodelAccCrossQcov, dVelUnmodelAccCrossQcov] = ...
                evalProcessNoiseResidualAccel(strCase.dDeltaTstep_s, strCase.dSigma2WN, strCase.dTimeConst_s);

            for ui32Axis = uint32(1):uint32(3)
                dExpectedAxisQcov = ComputeAxisReference_(strCase.dDeltaTstep_s, ...
                                                          strCase.dTimeConst_s(ui32Axis), ...
                                                          strCase.dSigma2WN(ui32Axis));

                dActualAxisQcov = [dPosVelProcessQcov(ui32Axis, ui32Axis), ...
                                   dPosVelProcessQcov(ui32Axis, ui32Axis + 3), ...
                                   dPosUnmodelAccCrossQcov(ui32Axis, ui32Axis); ...
                                   dPosVelProcessQcov(ui32Axis + 3, ui32Axis), ...
                                   dPosVelProcessQcov(ui32Axis + 3, ui32Axis + 3), ...
                                   dVelUnmodelAccCrossQcov(ui32Axis, ui32Axis); ...
                                   dPosUnmodelAccCrossQcov(ui32Axis, ui32Axis), ...
                                   dVelUnmodelAccCrossQcov(ui32Axis, ui32Axis), ...
                                   dUnmodelAccProcessQcov(ui32Axis, ui32Axis)];

                testCase.verifyEqual(dActualAxisQcov, dExpectedAxisQcov, ...
                    'RelTol', 1.0e-12, ...
                    sprintf('Axis %d differs from the Van Loan reference.', ui32Axis));
            end
        end

        function testAxesAreUncorrelated(testCase, strCase)
            % Independent driving noise per axis gives no covariance between different axes in any block.
            [dPosVelProcessQcov, dUnmodelAccProcessQcov, dPosUnmodelAccCrossQcov, dVelUnmodelAccCrossQcov] = ...
                evalProcessNoiseResidualAccel(strCase.dDeltaTstep_s, strCase.dSigma2WN, strCase.dTimeConst_s);

            bOffAxisMask = ~eye(3, 'logical');
            for ui32Row = uint32(1):uint32(2)
                for ui32Col = uint32(1):uint32(2)
                    dPosVelSubBlock = dPosVelProcessQcov(3 * ui32Row - 2:3 * ui32Row, 3 * ui32Col - 2:3 * ui32Col);
                    testCase.verifyEqual(dPosVelSubBlock(bOffAxisMask), zeros(6, 1));
                end
            end

            testCase.verifyEqual(dUnmodelAccProcessQcov(bOffAxisMask), zeros(6, 1));
            testCase.verifyEqual(dPosUnmodelAccCrossQcov(bOffAxisMask), zeros(6, 1));
            testCase.verifyEqual(dVelUnmodelAccCrossQcov(bOffAxisMask), zeros(6, 1));
        end

        function testFullCovarianceIsSymmetricPositiveDefinite(testCase, strCase)
            % The assembled 9x9 covariance of [r; v; a] is symmetric with positive eigenvalues, as every
            % covariance of a driven, controllable state must be.
            [dPosVelProcessQcov, dUnmodelAccProcessQcov, dPosUnmodelAccCrossQcov, dVelUnmodelAccCrossQcov] = ...
                evalProcessNoiseResidualAccel(strCase.dDeltaTstep_s, strCase.dSigma2WN, strCase.dTimeConst_s);

            dFullQcov = [dPosVelProcessQcov, [dPosUnmodelAccCrossQcov; dVelUnmodelAccCrossQcov]; ...
                         transpose(dPosUnmodelAccCrossQcov), transpose(dVelUnmodelAccCrossQcov), ...
                         dUnmodelAccProcessQcov];

            testCase.verifyEqual(dFullQcov, transpose(dFullQcov));

            % Scale each axis to unit diagonal so the eigenvalue check does not depend on the units.
            dScaling = diag(1.0 ./ sqrt(diag(dFullQcov)));
            testCase.verifyGreaterThan(min(eig(dScaling * dFullQcov * dScaling)), 0.0);
        end

        function testDefaultBlocksReturnedAtDefaultStep(testCase)
            % With the default blocks supplied and the same step, the function returns them unchanged;
            % hand-set marker values show they are not recomputed.
            dPosVelMarker = 1.0 * eye(6);
            dAccMarker = 2.0 * eye(3);
            dPosAccMarker = 3.0 * eye(3);
            dVelAccMarker = 4.0 * eye(3);

            [dPosVelProcessQcov, dUnmodelAccProcessQcov, dPosUnmodelAccCrossQcov, dVelUnmodelAccCrossQcov] = ...
                evalProcessNoiseResidualAccel(10.0, ...
                                              [1.0; 1.0; 1.0], ...
                                              [50.0; 50.0; 50.0], ...
                                              10.0, ...
                                              dPosVelMarker, ...
                                              dAccMarker, ...
                                              dPosAccMarker, ...
                                              dVelAccMarker);

            testCase.verifyEqual(dPosVelProcessQcov, dPosVelMarker);
            testCase.verifyEqual(dUnmodelAccProcessQcov, dAccMarker);
            testCase.verifyEqual(dPosUnmodelAccCrossQcov, dPosAccMarker);
            testCase.verifyEqual(dVelUnmodelAccCrossQcov, dVelAccMarker);
        end
    end
end

function dExpectedAxisQcov = ComputeAxisReference_(dDeltaTstep_s, dTimeConst_s, dSigma2WN)
% Van Loan reference of one axis: state [r; v; a], white noise enters the acceleration rate only.
dDynMatrix = [0.0, 1.0, 0.0; ...
              0.0, 0.0, 1.0; ...
              0.0, 0.0, -1.0 / dTimeConst_s];
dContinuousNoiseCov = diag([0.0, 0.0, dSigma2WN]);

dExpectedAxisQcov = ComputeVanLoanProcessNoiseCov(dDeltaTstep_s, dDynMatrix, dContinuousNoiseCov);
end
