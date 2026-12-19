classdef testTimeUpIntegratedProcessNoise < matlab.unittest.TestCase
    % Tests of the integrated process noise output of EKF_SlideWindow_FullCov_TimeUp over a piecewise
    % propagation. Contract: with the chained STM F of the whole interval, the propagated covariance is
    % P = F P0 F^T + Q_int, so Q_int is the covariance grown from zero. 1D free particle, PSD q = 0.01 on the
    % velocity, 10 s in 10 steps of 1 s: Q_int = [3.35, 0.5; 0.5, 0.1] (see testTimeUpProcessNoise), F = [1 10; 0 1].
    %
    % Known limitation: the time update sums the per-step process noise matrices without transporting the
    % previous sum with the step STM (Q_int <- Q_int + Q_k instead of Q_int <- Phi_k Q_int Phi_k^T + Q_k).
    % The proposed fix is in the EstimationGears issue on the integrated process noise of the time update.

    properties (Constant)
        charLimitation = ['Known limitation: EKF_SlideWindow_FullCov_TimeUp sums the per-step process noise ' ...
                          'without STM transport, so P ~= F P0 F^T + Q_int over more than one step. See the ' ...
                          'EstimationGears issue on the integrated process noise of the time update.'];
    end

    methods (TestClassSetup)
        function setupPaths(~)
            charThisDir = fileparts(mfilename('fullpath'));
            addpath(fullfile(charThisDir, "../../../"));
            SetupPaths_EstimationGears;
        end
    end

    methods (TestMethodSetup)
        function setupDynamics(self)
            ApplyFreeParticleDynamicsFixture(self);
        end
    end

    methods (Test, TestTags = {'KnownLimitation'})
        function testIntegratedNoiseFromZeroCovariance(self)
            % From zero covariance the integrated noise equals the propagated covariance
            [dxStateCovPrior, ~, dIntegrQcov] = self.runTimeUp(zeros(2));

            self.verifyEqual(dxStateCovPrior, [3.35, 0.5; 0.5, 0.1], 'RelTol', 1e-12);
            self.verifyEqual(dIntegrQcov, [3.35, 0.5; 0.5, 0.1], 'RelTol', 1e-12, self.charLimitation);
        end

        function testOutputsComposePropagatedCovariance(self)
            % From P0 = diag([4, 0.25]): P = F P0 F^T + Q_int = [29 + 3.35, 2.5 + 0.5; 3.0, 0.25 + 0.1]
            [dxStateCovPrior, dFlowSTM, dIntegrQcov] = self.runTimeUp(diag([4.0, 0.25]));

            self.verifyEqual(dFlowSTM, [1.0, 10.0; 0.0, 1.0], 'AbsTol', 1e-13);
            self.verifyEqual(dxStateCovPrior, [32.35, 3.0; 3.0, 0.35], 'RelTol', 1e-12);
            self.verifyEqual(dFlowSTM * diag([4.0, 0.25]) * dFlowSTM' + dIntegrQcov, dxStateCovPrior, ...
                'RelTol', 1e-12, self.charLimitation);
        end
    end

    methods (Access = private)
        function [dxStateCovPrior, dFlowSTM, dIntegrQcov] = runTimeUp(~, dxStateCov)
            [strDynParams, strFilterMutabConfig, strFilterConstConfig] = BuildFreeParticleTimeUpConfig(0.01, true, 1.0);

            [~, dxStateCovPrior, ~, ~, dFlowSTM, ~, ~, ~, dIntegrQcov] = EKF_SlideWindow_FullCov_TimeUp([0.0; 1.0], ...
                                                                                                    dxStateCov, ...
                                                                                                    0.0, ...
                                                                                                    10.0, ...
                                                                                                    strDynParams, ...
                                                                                                    strFilterMutabConfig, ...
                                                                                                    strFilterConstConfig);
        end
    end
end
