function [strFilterOutputData, dxState, dxStateCov, dStateTimetag, ...
          strDynParams, strFilterMutabConfig, strMeasModelParams] = EKF_SlideWindow_step(dxState, ...
                                                                                        dxStateCov, ...
                                                                                        dStateTimetag, ...
                                                                                        dTargetTimetag, ...
                                                                                        strMeasBus, ...
                                                                                        strMeasModelParams, ...
                                                                                        strDynParams, ...
                                                                                        strFilterMutabConfig, ...
                                                                                        strFilterConstConfig)%#codegen
arguments
    dxState                 (:,1) double {mustBeNumeric}
    dxStateCov              (:,:) double {mustBeNumeric}
    dStateTimetag           (:,1) double {mustBeNumeric}
    dTargetTimetag          (1,1) double {mustBeNumeric}
    strMeasBus              (1,1) struct
    strMeasModelParams      (1,1) struct
    strDynParams            (1,1) struct
    strFilterMutabConfig    (1,1) struct
    strFilterConstConfig    (1,1) struct {coder.mustBeConst}
end
%% SIGNATURE
% [strOutBus, dxState, dxStateCov, dStateTimetag, ...
%  strDynParams, strFilterMutabConfig, strMeasModelParams] = EKF_SlideWindow_step(dxState, ...
%                                                                               dxStateCov, ...
%                                                                               dStateTimetag, ...
%                                                                               dTargetTimetag, ...
%                                                                               strMeasBus, ...
%                                                                               strMeasModelParams, ...
%                                                                               strDynParams, ...
%                                                                               strFilterMutabConfig, ...
%                                                                               strFilterConstConfig)%#codegen
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Burn magnitude uncertainty is a dimensionless fraction; the impulse-noise
% kernel applies the commanded delta-V magnitude exactly once.
% Function performing one EKF SlideWindow Time-Measurement update step from current timestamp to timestamp 
% determined by variable "dTargetTimetag". Measurement are processed only if available as determined by 
% strMeasBus data. Sliding window is automatically managed according to feature tracking mode.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dxState                 (:,1) double {mustBeNumeric}
% dxStateCov              (:,:) double {mustBeNumeric}
% dStateTimetag           (:,1) double {mustBeNumeric}
% dTargetTimetag          (1,1) double {mustBeNumeric}
% strMeasBus              (1,1) struct
% strMeasModelParams      (1,1) struct
% strDynParams            (1,1) struct
% strFilterMutabConfig    (1,1) struct
% strFilterConstConfig    (1,1) struct {coder.mustBeConst}
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% strOutBus
% dxState
% dxStateCov
% dStateTimetag
% strDynParams
% strFilterMutabConfig
% strMeasModelParams
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 21-05-2025    Pietro Califano     Implementation deriving from MSCKF_step
% 30-05-2025    Pietro Califano     Upgrade with adaptive logic for consider and underweighting mode
% 21-07-2025    Pietro Califano     Remove adaptivity module code and add new function call
% 29-09-2025    Pietro Califano     Update implementation to better support code generation and integration
%                                   in C/C++ programs; improve validation of inputs
% 19-01-2026    Pietro Califano     [MAJOR] Upgrade to handle delay of measurements using backward
%                                   integration of state and covariance (double staged time update)
% 09-10-2026    Pietro Califano, Codex (GPT-6)     Preserve fractional burn uncertainty at the filter boundary.
% 24-12-2026    Pietro Califano, Claude (Opus 5.6)  Stop if a burn is not at the time of the state.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% [-]
% -------------------------------------------------------------------------------------------------------------

% Coder directives
coder.inline("default");

% Determine manoeuvre flag
bFiringManoeuvre = false;
if coder.const(isfield(strDynParams, "bFiringManoeuvre"))
    bFiringManoeuvre = strDynParams.bFiringManoeuvre; % Skips observation update if true
end

% Enforce constraint on constness of struct;
strFilterConstConfig = coder.const(strFilterConstConfig);

% Assert checks and runtime definitions (for backward compatibility!)
if coder.target('MATLAB')
    if not(isfield(strFilterConstConfig, "bIncludeAdaptivityStep"))
        strFilterConstConfig.bIncludeAdaptivityStep = true;
    end
    
    if not(isfield(strFilterMutabConfig, "bEnableAdaptivity"))
        strFilterMutabConfig.bEnableAdaptivity = false;
    end
end

% Output initialization
% Initialize optional outputs to zero
ui32FullCovSize             = coder.const(strFilterConstConfig.ui32FullCovSize);
ui16MaxResidualsVecSize     = coder.const(strFilterConstConfig.ui16MaxResidualsVecSize);

strFilterOutputData.dKalmanGain           = zeros(ui32FullCovSize, ui16MaxResidualsVecSize);
strFilterOutputData.dxErrState            = zeros(ui32FullCovSize, 1);
strFilterOutputData.dPyyResCov            = zeros(ui16MaxResidualsVecSize, ui16MaxResidualsVecSize);
strFilterOutputData.dAllPriorResVector    = zeros(ui16MaxResidualsVecSize, 1);
strFilterOutputData.dAllObservJac         = zeros(ui16MaxResidualsVecSize, ui32FullCovSize);
strFilterOutputData.dMeasUpdateTimetag    = 0.0;

%% ADAPTIVITY MANAGEMENT
bConsiderModePreCall    = strFilterMutabConfig.bConsiderStatesMode;
dUnderweightPreCall     = strFilterMutabConfig.dMeasUnderweightCoeff;

%%%% EXPERIMENTAL
if coder.const(strFilterConstConfig.bIncludeAdaptivityStep) && strFilterMutabConfig.bEnableAdaptivity
   [dxState, strFilterMutabConfig] = EKF_SlideWindow_AdaptivityManagementStep(dxState, ...
                                                                            strMeasBus, ...
                                                                            strFilterMutabConfig, ...
                                                                            strFilterConstConfig);
end




%% STATE MANAGEMENT
if coder.const(strFilterConstConfig.ui16NumWindowPoses > 0)

    % Sliding window management
    [dxState, dxStateCov, dStateTimetag, strDynParams, strFilterMutabConfig] = EKF_SlideWindow_StateManagementStep(dxState, ...
                                                                                                                dxStateCov, ...
                                                                                                                dStateTimetag, ...
                                                                                                                dTargetTimetag, ...
                                                                                                                strMeasModelParams, ...
                                                                                                                strDynParams, ...
                                                                                                                strFilterMutabConfig, ...
                                                                                                                strFilterConstConfig);
    
end

%% TIME UPDATE (stage 1 to target or measurement time)
dTargetTimetag1stStage = dTargetTimetag;
dTargetTimetag2ndStage = dTargetTimetag;

if coder.const(strFilterConstConfig.enumMeasDelayManagementMode == ...
            EnumMeasDelayManagementMode.BACKWARD_PROP) 
    % ACHTUNG DEVNOTE: current limitation of backward propagation: can handle 1 delay only!
    % Target timestamp is assumed if no measurement timetag is given. Now it considers the oldest.

    % Set 1st state time target based on measurement timetags
    bValidMeasTimetags = strMeasBus.dMeasTimetags > 0.0;
    if any( bValidMeasTimetags )
        dTargetTimetag1stStage = min( strMeasBus.dMeasTimetags( bValidMeasTimetags ));
    end
    
end

[dxStatePrior, ...
 dxStateCovPrior, ...
 dStateTimetag,...
 strDynParams, ...
 dFlowSTM,...
 dDynMatrix,...
 dDynMatrixNext, ...
 strFilterMutabConfig, ...
 dIntegrProcessNoiseCovQ] = EKF_SlideWindow_FullCov_TimeUp(dxState, ...
                                                        dxStateCov, ...
                                                        dStateTimetag, ...
                                                        dTargetTimetag1stStage, ...
                                                        strDynParams, ...
                                                        strFilterMutabConfig, ...
                                                        strFilterConstConfig);

% Temporary assignment
dxState(:)       = dxStatePrior;
dxStateCov(:,:)  = dxStateCovPrior;

%% OBSERVATION UPDATE
if strFilterMutabConfig.bNewMeasAvailable && not(bFiringManoeuvre) % TODO, this may go inside the function rather than here

    % Update STM and process noise in measurement model parameters (from last step
    strMeasModelParams.dFlowSTM                = dFlowSTM;
    strMeasModelParams.dIntegrProcessNoiseCovQ = dIntegrProcessNoiseCovQ;

    [dxStatePost, ...
     dxStateCovPost, ...
     dStateTimetag, ...
     strFilterMutabConfig, ...
     strDynParams, ...
     dAllPriorResVector, ...
     dAllObservJac, ...
     dKalmanGain, ...
     dxErrState, ...
     dPyyResCov]  = EKF_SlideWindow_FullCov_ObsUp(dxState, ...
                                                dxStateCov, ...
                                                dStateTimetag, ...
                                                strMeasBus, ...
                                                strDynParams, ...
                                                strMeasModelParams, ...
                                                strFilterMutabConfig, ...
                                                strFilterConstConfig);



    strFilterOutputData.dKalmanGain(:,:)        = dKalmanGain;
    strFilterOutputData.dxErrState(:)           = dxErrState;
    strFilterOutputData.dPyyResCov(:,:)         = dPyyResCov;
    strFilterOutputData.dAllPriorResVector(:,:) = dAllPriorResVector;
    strFilterOutputData.dAllObservJac(:,:)      = dAllObservJac;
    strFilterOutputData.dMeasUpdateTimetag      = dStateTimetag(1);

    % Temporary assignment
    dxState(:)       = dxStatePost;
    dxStateCov(:,:)  = dxStateCovPost;
end


%% TIME UPDATE (state 2 to target time)
if coder.const(strFilterConstConfig.enumMeasDelayManagementMode == EnumMeasDelayManagementMode.BACKWARD_PROP) && ...
                            dStateTimetag(1) < dTargetTimetag2ndStage

    %%% Run only if current state time tag is < dTargetTimetag2ndStage
    [dxStatePrior, ...
        dxStateCovPrior, ...
        dStateTimetag,...
        strDynParams, ...
        dFlowSTM,...
        dDynMatrix,...
        dDynMatrixNext, ...
        strFilterMutabConfig, ...
        dIntegrProcessNoiseCovQ] = EKF_SlideWindow_FullCov_TimeUp(dxState, ...
                                                                    dxStateCov, ...
                                                                    dStateTimetag, ...
                                                                    dTargetTimetag2ndStage, ...
                                                                    strDynParams, ...
                                                                    strFilterMutabConfig, ...
                                                                    strFilterConstConfig);

    % DEVNOTE: as of now flow STM and dynamics matrices are from dStateTimetag to dTargetTimetag2ndStage!

    % Temporary assignment
    dxState(:)       = dxStatePrior;
    dxStateCov(:,:)  = dxStateCovPrior;
end



%% MANOEUVRE HANDLING
if coder.const( isfield(strDynParams, "bFiringManoeuvre") && ...
            isfield(strFilterConstConfig, "enumManCovModelType") )

    if strDynParams.bFiringManoeuvre
        % TODO must properly consider the timestamp! For backward propagation, the filter must consider that
        % a manoeuvre happened in the past? --> better not to process any measurements if manoeuvred recently
        %% Impulsive manoeuvres handling
        [dxState(:), dxStateCov(:,:), ...
            dCovDeltaV_W, dCovDeltaV_TH, dCommandDeltaV_W, ...
            bManoeuvreApplied] = ApplyManoeuvreDeltaV(dxStatePrior, ...
                                                      dxStateCovPrior, ...
                                                      dStateTimetag, ...
                                                      strDynParams.dManDeltaV_IN, ...
                                                      strDynParams.dManTimestamp, ...
                                                      transpose(strMeasModelParams.dDCM_SCBiFromIN(:,:,1)), ...
                                                      strFilterConstConfig.enumManCovModelType, ...
                                                      strFilterMutabConfig.dManSigmaMagErrFrac, ...
                                                      strFilterMutabConfig.dManSigmaDirErrInRad, ...
                                                      strFilterMutabConfig.dAttitudeManErrCov); %#ok<ASGLU>

        % A burn at another time than the filter state would be lost
        if not(bManoeuvreApplied)
            error('EKF_SlideWindow_step:ManoeuvreTimeMismatch', ...
                'The time of the manoeuvre is not the time of the filter state.');
        end
    end

end

%% EXPERIMENTAL
% Restore parameters as pre-call state
strFilterMutabConfig.bConsiderStatesMode   = bConsiderModePreCall;
strFilterMutabConfig.dMeasUnderweightCoeff = dUnderweightPreCall;
%%%%

%% Conveniency output interface
% Write all data to output
strFilterOutputData.dxStatePrior              = dxStatePrior;
strFilterOutputData.dxStateCovPrior           = dxStateCovPrior;
strFilterOutputData.dFlowSTM                  = dFlowSTM;
strFilterOutputData.dDynMatrix                = dDynMatrix;
strFilterOutputData.dDynMatrixNext            = dDynMatrixNext;
strFilterOutputData.dIntegrProcessNoiseCovQ   = dIntegrProcessNoiseCovQ;

end
