function [strDynParams, strFilterMutabConfig, strFilterConstConfig] = BuildFreeParticleTimeUpConfig(dVelocityPSD, ...
                                                                                                   bEnableProcessNoise, ...
                                                                                                   dMaxPiecewiseTimestep)
arguments (Input)
    dVelocityPSD            (1,1) double {mustBeNonnegative}
    bEnableProcessNoise     (1,1) logical
    dMaxPiecewiseTimestep   (1,1) double {mustBeNonnegative} = 0.0
end
arguments (Output)
    strDynParams            (1,1) struct
    strFilterMutabConfig    (1,1) struct
    strFilterConstConfig    (1,1) struct
end
%% SIGNATURE
% [strDynParams, strFilterMutabConfig, strFilterConstConfig] = BuildFreeParticleTimeUpConfig(dVelocityPSD, ...
%                                                                                            bEnableProcessNoise, ...
%                                                                                            dMaxPiecewiseTimestep)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Build the configuration structs of EKF_SlideWindow_FullCov_TimeUp for a 1D free particle, state [x; v], with
% white-noise acceleration of power spectral density dVelocityPSD on the velocity. No sliding window, no
% consider states. Use with ApplyFreeParticleDynamicsFixture.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dVelocityPSD            (1,1) Power spectral density of the white-noise acceleration [unit^2/s^3]
% bEnableProcessNoise     (1,1) Process noise switch of the time update
% dMaxPiecewiseTimestep   (1,1) Maximum step of the piecewise propagation [s]; 0 disables it
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strDynParams            (1,1) Empty dynamics parameters
% strFilterMutabConfig    (1,1) Mutable filter configuration
% strFilterConstConfig    (1,1) Constant filter configuration
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 19-12-2026    Pietro Califano, Claude    First version, for the process noise tests of the time update.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% [-]
% -------------------------------------------------------------------------------------------------------------

%% Function code
strDynParams = struct();

strFilterConstConfig = struct();
strFilterConstConfig.ui16StateSize      = uint16(2);
strFilterConstConfig.ui16WindowPoseSize = uint16(0);

strFilterMutabConfig = struct();
strFilterMutabConfig.ui16WindowStateCounter      = uint16(0);
strFilterMutabConfig.bEnablePieceWisePropagation = dMaxPiecewiseTimestep > 0;
strFilterMutabConfig.dMaxPiecewiseTimestep       = dMaxPiecewiseTimestep;
strFilterMutabConfig.dIntegrTimestep             = 1.0;
strFilterMutabConfig.bEnableProcessNoise         = bEnableProcessNoise;
strFilterMutabConfig.bConsiderStatesMode         = false(1, 2);

% Noise enters the velocity only: L = [0; 1], Q_in = q
strFilterMutabConfig.dProcessNoiseMapMatrix   = [0.0; 1.0];
strFilterMutabConfig.dInputProcessNoiseMatrix = dVelocityPSD;

end
