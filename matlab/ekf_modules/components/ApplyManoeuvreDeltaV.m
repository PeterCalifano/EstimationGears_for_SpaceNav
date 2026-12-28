function [dxStatePostMan_W, dxStateCovPostMan_W, ...
            dCovDeltaV_W, dCovDeltaV_TH, dCommandDeltaV_W, ...
            bManoeuvreApplied] = ApplyManoeuvreDeltaV(dxState_W, ...
                                                      dxStateCov_W, ...
                                                      dStateTimetags, ...
                                                      dManDeltaV_W, ...
                                                      dManTimestamp, ...
                                                      dDCM_WfromSC, ...
                                                      enumModelType, ...
                                                      dSigmaMagErr, ...
                                                      dSigmaDirErrInRad, ...
                                                      dAttitudeErrCov, ...
                                                      dDCM_SCfromTH, ...
                                                      ui16PosVelIdx)%#codegen
arguments (Input)
    dxState_W               (:,1) {mustBeNumeric}
    dxStateCov_W            (:,:) {mustBeNumeric}
    dStateTimetags          (:,1) double % DEVNOTE each entry of the window has one timestamp
    dManDeltaV_W            (3,1) double {mustBeNumeric}
    dManTimestamp           (1,1) double {mustBeNumeric, mustBePositive}
    dDCM_WfromSC            (3,3) double                                                = zeros(3,3)
    enumModelType           (1,1) EnumManCovModel {coder.mustBeConst} = EnumManCovModel.MAG_DIR_THR
    dSigmaMagErr            (1,1) double {mustBeGreaterThanOrEqual(dSigmaMagErr, 0.0)}      = 0.0
    dSigmaDirErrInRad       (1,1) double {mustBeGreaterThanOrEqual(dSigmaDirErrInRad, 0.0)} = 0.0
    dAttitudeErrCov         (3,3) double                                                = zeros(3,3)
    dDCM_SCfromTH           (3,3) double                                                = eye(3)
    ui16PosVelIdx           (6,1) uint16 {coder.mustBeConst}                            = uint16(1:6)
end
arguments (Output)
    dxStatePostMan_W
    dxStateCovPostMan_W
    dCovDeltaV_W
    dCovDeltaV_TH
    dCommandDeltaV_W
    bManoeuvreApplied       (1,1) logical
end
%% SIGNATURE
% [dxStatePostMan_W, dxStateCovPostMan_W, ...
%    dCovDeltaV_W, dCovDeltaV_TH, dCommandDeltaV_W, ...
%    bManoeuvreApplied] = ApplyManoeuvreDeltaV(dxState_W, ...
%                                              dxStateCov_W, ...
%                                              dStateTimetags, ...
%                                              dManDeltaV_W, ...
%                                              dManTimestamp, ...
%                                              dDCM_WfromSC, ...
%                                              enumModelType, ...
%                                              dSigmaMagErr, ...
%                                              dSigmaDirErr, ...
%                                              dAttitudeErrCov, ...
%                                              dDCM_SCfromTH, ...
%                                              ui16PosVelIdx)%#codegen
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Add an impulsive burn to the velocity of a filter state, and its execution errors to the
% velocity covariance. The burn is applied at the time of the current state, if the two times differ
% by at most 1 s. The position is not corrected for this difference. Otherwise the state and
% covariance are returned unchanged and bManoeuvreApplied is false.
% The covariance changes only if the spacecraft attitude is given and at least one of the two
% error sigmas is positive.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dxState_W           (:, 1)  Filter state, with position and velocity in the world frame W.
% dxStateCov_W        (:, :)  Covariance of the filter state.
% dStateTimetags      (:, 1)  Times of the current state and of the window poses [s].
% dManDeltaV_W        (3, 1)  Commanded velocity change in W, in the velocity unit of the state.
% dManTimestamp       (1, 1)  Time of the burn [s].
% dDCM_WfromSC        (3, 3)  Rotation from spacecraft to W. Zeros: no covariance update.
% enumModelType       (1, 1)  Model of the execution errors, see ComputeManoeuvreInputNoise.
% dSigmaMagErr        (1, 1)  Standard deviation of the magnitude, as a fraction of the burn.
% dSigmaDirErrInRad   (1, 1)  Standard deviation of the direction [rad].
% dAttitudeErrCov     (3, 3)  Covariance of the spacecraft attitude in SC [rad^2].
% dDCM_SCfromTH       (3, 3)  Rotation from the thruster frame TH to the spacecraft.
% ui16PosVelIdx       (6, 1)  Indices of position and velocity in the state.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dxStatePostMan_W    (:, 1)  State after the burn.
% dxStateCovPostMan_W (:, :)  Covariance after the burn.
% dCovDeltaV_W        (3, 3)  Covariance added to the velocity in W, zeros if none was added.
% dCovDeltaV_TH       (3, 3)  Covariance of the execution errors in TH, zeros if none was added.
% dCommandDeltaV_W    (3, 1)  Velocity change that was applied, zeros if the burn was not applied.
% bManoeuvreApplied   (1, 1)  True if the burn was applied. Callers must check it.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 04-12-2025    Pietro Califano     First implementation using ComputeManoeuvreInputNoise function
% 24-12-2026    Pietro Califano, Claude (Opus 5.6)  Allow code generation, set all outputs and report a skipped burn.
% 24-12-2026    Pietro Califano, Claude (Opus 5.6)  Accept a burn within 1 s of the state.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% ComputeManoeuvreInputNoise()
% -------------------------------------------------------------------------------------------------------------

%% Function code
%%% Initialization
dxStatePostMan_W = dxState_W;
dxStateCovPostMan_W = dxStateCov_W;

% Without a burn or without execution errors, the burn outputs stay zero
dCovDeltaV_W = zeros(3, 3);
dCovDeltaV_TH = zeros(3, 3);
dCommandDeltaV_W = zeros(3, 1);
bManoeuvreApplied = false;

% Determine flags
bApplyCovarianceUpdate = any(abs(dDCM_WfromSC) > 0.0, 'all') && (dSigmaMagErr > 0.0 || dSigmaDirErrInRad > 0.0);
bUseAveragePerturbDeltaV = false;

% Largest accepted difference between the times of the burn and of the state
dMaxTimeOffset_s = 1.0;

% Apply manoeuvre if timestamp is near current state
if abs(dManTimestamp - dStateTimetags(1)) <= dMaxTimeOffset_s

    ui16VelIdx = coder.const(ui16PosVelIdx(4:6));

    %%% Mean state update
    dxStatePostMan_W(ui16VelIdx) = dxStatePostMan_W(ui16VelIdx) + dManDeltaV_W;
    dCommandDeltaV_W(:) = dManDeltaV_W;
    bManoeuvreApplied = true;

    if bApplyCovarianceUpdate
        %%% Compute covariance input noise
        [dCovDeltaV_W(:, :), ...
         dCovDeltaV_TH(:, :), ...
         dCommandDeltaV_W(:)] = ComputeManoeuvreInputNoise(dManDeltaV_W, ...
                                                           dSigmaMagErr, ...
                                                           dSigmaDirErrInRad, ...
                                                           dDCM_WfromSC, ...
                                                           dDCM_SCfromTH, ...
                                                           dAttitudeErrCov, ...
                                                           enumModelType, ...
                                                           bUseAveragePerturbDeltaV);

        %%% Covariance update
        dxStateCovPostMan_W(ui16VelIdx, ui16VelIdx) = dxStateCovPostMan_W(ui16VelIdx, ui16VelIdx) + dCovDeltaV_W;
    end
end

end

