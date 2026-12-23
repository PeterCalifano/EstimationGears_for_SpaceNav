function [dPosVeldt, strAccelInfo] = EvalRHS_DynLEO(dxState_IN, ...
                                                    dBodyEphemerides, ...
                                                    dDCMmainAtt_INfromTF, ...
                                                    dAtmCoeffsData, ...
                                                    dMainGM, ...
                                                    dCoeffJ2, ...
                                                    dRearth, ...
                                                    dDragCoeff, ...
                                                    dDragCrossArea, ...
                                                    dEarthSpinRate, ...
                                                    dMassSC, ...
                                                    d3rdBodiesGM, ...
                                                    dCoeffSRP, ...
                                                    dResidualAccel, ...
                                                    ui16StatesIdx) %#codegen
arguments
    dxState_IN              (:,1) double {mustBeNumeric}
    dBodyEphemerides        (:,1) double {mustBeNumeric}
    dDCMmainAtt_INfromTF    (3,3) double {mustBeNumeric}
    dAtmCoeffsData          (:,3) double {mustBeNumeric}
    dMainGM                 (1,1) double
    dCoeffJ2                (1,1) double
    dRearth                 (1,1) double
    dDragCoeff              (1,1) double
    dDragCrossArea          (1,1) double
    dEarthSpinRate          (1,1) double
    dMassSC                 (1,1) double
    d3rdBodiesGM            (:,1) double
    dCoeffSRP               (1,1) double
    dResidualAccel          (3,1) double {mustBeNumeric}
    ui16StatesIdx           (:,2) uint16 {mustBeInteger, coder.mustBeConst}
end
%% PROTOTYPE
% [dPosVeldt, strAccelInfo] = EvalRHS_DynLEO(dxState, ...
%                                            dBodyEphemerides, ...
%                                            dDCMmainAtt_INfromTF, ...
%                                            dAtmCoeffsData, ...
%                                            dMainGM, ...
%                                            dCoeffJ2, ...
%                                            dRearth, ...
%                                            dDragCoeff, ...
%                                            dDragCrossArea, ...
%                                            dEarthSpinRate, ...
%                                            dMassSC, ...
%                                            d3rdBodiesGM, ...
%                                            dCoeffSRP, ...
%                                            dResidualAccel, ...
%                                            ui16StatesIdx) %#codegen
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Evaluate inertial position/velocity dynamics about the main body. Third-body
% gravity is the physical differential acceleration between the spacecraft and
% the main body; ephemeris vectors are measured from the main body to each
% perturbing body in the same inertial frame as the spacecraft state.
% Skip a body without a valid position. A position is valid if it is finite and not zero.
% Without a valid Sun position, solar gravity and solar pressure are zero.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dxState_IN              (:,1) double {mustBeNumeric}
% dBodyEphemerides        (:,1) double {mustBeNumeric}   Stacked body positions, Sun first.
% dDCMmainAtt_INfromTF    (3,3) double {mustBeNumeric}
% dAtmCoeffsData          (:,3) double {mustBeNumeric}
% dMainGM                 (1,1) double
% dCoeffJ2                (1,1) double
% dRearth                 (1,1) double
% dDragCoeff              (1,1) double
% dDragCrossArea          (1,1) double
% dEarthSpinRate          (1,1) double
% dMassSC                 (1,1) double
% d3rdBodiesGM            (:,1) double
% dCoeffSRP               (1,1) double
% dResidualAccel          (3,1) double {mustBeNumeric}
% ui16StatesIdx           (:,2) uint16 {mustBeInteger, coder.mustBeConst}
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dPosVeldt       Inertial orbital derivatives in the input length/time units.
% strAccelInfo    Force components; report SRP as dAccSRP in the same acceleration units.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 01-10-2026  Pietro Califano, Codex GPT-6  Align the selected-SRP diagnostic field.
% 19-02-2024        Pietro Califano     Preliminary prototype coded for evaluation and develop. iterations.
% 22-02-2024        Pietro Califano     Added code to evaluate atmospheric density based on estimated
%                                       state (exponential model)
% 02-05-2024        Pietro Califano     Incorrect J2 acceleration fixed.
% 22-07-2025        Pietro Califano     Update for integration in new filter architecture (future-nav)
% 07-12-2025        Pietro Califano     Fix minor bugs related to SRP
% 13-07-2026        Pietro Califano      Correct the third-body differential-gravity sign.
% 23-12-2026  Pietro Califano, Claude (Opus 5.6)  Check each body position instead of the sign of its
%                                                 coordinates.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% evalAtmExpDensity()
% -------------------------------------------------------------------------------------------------------------


%% INPUT MANAGEMENT
if coder.target('MATLAB') || coder.target('MEX')
    if isempty(ui16StatesIdx)
        % If empty, assume that state is (position, velocity)
        ui16posVelIdx = uint16(1:6);

    else
        % Each row contains the ID of a subset of states: [FirstID, LastID]
        ui16posVelIdx = ui16StatesIdx(1, 1):ui16StatesIdx(1, 2 ); % [1 to 6]
    end
else
    % Each row contains the ID of a subset of states: [FirstID, LastID]
    ui16posVelIdx = ui16StatesIdx(1, 1):ui16StatesIdx(1, 2 ); % [1 to 6]
end

% Construct local indices
dSunPos_IN = zeros(3,1);
ui8N3rdBodies = uint8(size(dBodyEphemerides, 1) / 3.0) - 1;
d3rdBodiesPos_IN = zeros(3, ui8N3rdBodies);
dMainBodyPos_IN = zeros(3,1);
bSunPosValid = false;

if ~isempty(dBodyEphemerides)

    dSunPos_IN(:) = dBodyEphemerides(1:3, 1);
    bSunPosValid  = all(isfinite(dSunPos_IN)) && any(abs(dSunPos_IN) > eps('single'));

    % Get number of 3rd bodies other than Sun
    if coder.target("MATLAB") || coder.target("MEX")
        assert(length(d3rdBodiesGM) == ui8N3rdBodies + 1)
    end

    if ui8N3rdBodies > 0
        d3rdBodiesPos_IN(:,:) = reshape(dBodyEphemerides(4:end), 3, ui8N3rdBodies); % TODO may require modification, if so, just add a extraction index that moved along column
    end

end

%% Function code: Acceleration models computation
% Allocate variables
dAccTot     = coder.nullcopy(zeros(3, 1));
dPosVeldt   = coder.nullcopy(zeros(6, 1));

% Compute auxiliary variables
dPosNorm = sqrt( dxState_IN(ui16posVelIdx(1))^2 + ...
                 dxState_IN(ui16posVelIdx(2))^2 + ...
                 dxState_IN(ui16posVelIdx(3))^2 );

dPosNorm2 = dPosNorm  * dPosNorm;
dPosNorm3 = dPosNorm2 * dPosNorm;
dPosNorm4 = dPosNorm3 * dPosNorm;

% Assign auxiliary variables
% drx_TF = dDCMmainAtt_INfromTF(:, 1)' * dxState_IN(ui16posVelIdx(1:3));
% dry_TF = dDCMmainAtt_INfromTF(:, 2)' * dxState_IN(ui16posVelIdx(1:3));
% drz_TF = dDCMmainAtt_INfromTF(:, 3)' * dxState_IN(ui16posVelIdx(1:3));

%% Gravity Main acceleration
dAccTot(1:3) = - (dMainGM/dPosNorm3) * dxState_IN(ui16posVelIdx(1:3));

%% Spherical Harmonics acceleration
% dAccNonSphr_IN = zeros(3,1);
% 
% if not(isempty(dMainCSlmCoeffCols)) && all(dDCMmainAtt_INfromTF ~= 0, 'all')
% 
%     % Rotate inertial position to target frame
%     dxPos_TB = dDCMmainAtt_INfromTF' * dxState_IN(ui16posVelIdx(1:3));
%     % Compute Non-spherical acceleration in target frame
% 
%     dAccNonSphr_TB = ExtSHE_AccTB(dxPos_TB, ui32MaxSHdegree, ...
%         dMainCSlmCoeffCols, dMainGM, dRefRmain); 
% 
%     % Rotate Non-spherical acceleration to inertial frame
%     dAccNonSphr_IN(:) = dDCMmainAtt_INfromTF * dAccNonSphr_TB;
% end


% J2 Zonal Harmonic acceleration
dAccJ2 = zeros(3,1);
% dAccJ2(1:3) = dDCMmainAtt_INfromTF * (3*abs(dCoeffJ2)*dMainGM*dRearth^2) / (2*dPosNorm4)*...
%                                         [drx_TF/dPosNorm *(5* drz_TF^2/(dPosNorm2) - 1);
%                                          dry_TF/dPosNorm *(5* drz_TF^2/(dPosNorm2) - 1);
%                                          drz_TF/dPosNorm *(5* drz_TF^2/(dPosNorm2) - 3)];
dAccJ2(1:3) = EvalRHS_ZonalHarmonics20(dxState_IN(ui16posVelIdx), ...
                                        dDCMmainAtt_INfromTF, ...
                                        abs(dCoeffJ2), ...
                                        dMainGM, ...
                                        dRearth, ...
                                        dPosNorm, ...
                                        dPosNorm2, ...
                                        dPosNorm4);

% J3 Zonal Harmonic acceleration
% z3 = z*z*z;
% z3divPosNorm3 = z3/dPosNorm3;
% 
% dAccJ3 = 0.5 * dCoeffJ3 * dEarthGM * dRearth^3 / (dPosNorm4*dPosNorm)*...
%     [5* x/dPosNorm * (7 * z3divPosNorm3 - 3*z/dPosNorm);
%      5* y/dPosNorm * (7 * z3divPosNorm3 - 3*z/dPosNorm);
%      3* (35/3)*(z3divPosNorm3*(z/dPosNorm) - 10*(z/dPosNorm)^2 + 1)];

% Compute drag acceleration (Cannonball-like)
dAccDrag = zeros(3,1);
[dAccDrag(:)] = EvalRHS_ExponentialAtmDrag(dxState_IN(ui16posVelIdx), ...
                                            dAtmCoeffsData, ...
                                            dEarthSpinRate, ...
                                            dDragCoeff, ...
                                            dDragCrossArea, ...
                                            dMassSC, ...
                                            dRearth, ...
                                            dPosNorm);

%% 3rd Body accelerations
dTotAcc3rdBody = zeros(3,1);
dAcc3rdSun     = zeros(3,1);
dPosSunToSC    = zeros(3,1);
dSCdistToSun    = 0.0;

if ~isempty(dBodyEphemerides)

    % Add up accelerations of all bodies other than the Sun
    if ui8N3rdBodies > 0

        for idB = 1:ui8N3rdBodies

            % Skip a body without a valid position, such as a zero placeholder
            dBodyPos_IN = d3rdBodiesPos_IN(:, idB);
            if ~all(isfinite(dBodyPos_IN)) || all(abs(dBodyPos_IN) <= eps('single'))
                if coder.target('MATLAB') && d3rdBodiesGM(idB+1) > 0.0
                    warning('EvalRHS_DynLEO:MissingBodyPosition', ...
                            'Gravity of body %d skipped: its position is zero or not finite.', idB+1)
                end
                continue;
            end

            % Compute position wrt idBth body
            dPos3rdBodiesToSC = zeros(3, 1); % TODO modify this for static sizing
            dPos3rdBodiesToSC(:) = dxState_IN(ui16posVelIdx(1:3)) - d3rdBodiesPos_IN(1:3, idB);

            % Compute 3rd body acceleration
            d3rdBodyPosFromMain_IN = d3rdBodiesPos_IN(:, idB) - dMainBodyPos_IN;

            % dPos3rdBodiesToSC stores r_sc-r_body. The physical
            % main-body-relative perturbation is
            % mu*((r_body-r_sc)/rho^3-r_body/|r_body|^3), hence the
            % leading minus sign on the stored-vector expression.
            dTotAcc3rdBody(:) = dTotAcc3rdBody(1:3) - d3rdBodiesGM(idB+1) * ...
                                             ( dPos3rdBodiesToSC./( norm(dPos3rdBodiesToSC) )^3 + ...
                                             d3rdBodyPosFromMain_IN./(norm(d3rdBodyPosFromMain_IN)^3) );
        end

    end

    if bSunPosValid

        % Compute SC position relative to bodies
        dPosSunToSC(:) = dxState_IN(ui16posVelIdx(1:3)) - dSunPos_IN;
        dPosSunFromMain_IN = dSunPos_IN - dMainBodyPos_IN;

        dSCdistToSun(:) = norm(dPosSunToSC);

        if coder.target('MATLAB') || coder.target('MEX')
            assert(abs(dSCdistToSun) > eps && not(isnan(dSCdistToSun)), 'ERROR: distance to the Sun cannot be zero or nan!')
        end

        % DEVNOTE: replace with more accurate formula to handle it in double precision
        % Current solution only bypasses the issue caused by the difference.
        dAuxTerm1 = dPosSunToSC./(dSCdistToSun)^3;
        dAuxTerm2 = dPosSunFromMain_IN./( norm(dPosSunFromMain_IN)^3);

        if all(dAuxTerm1 < 1E-23, 'all') && all(dAuxTerm2 < 1e-23, 'all')
            dAuxTerm3 = zeros(3,1);
        else
            dAuxTerm3 = dAuxTerm1 + dAuxTerm2;
        end

        % Sun 3rd Body acceleration
        dAcc3rdSun(1:3) = -d3rdBodiesGM(1) * dAuxTerm3;

    else
        if coder.target('MATLAB')
            if exist('dCoeffSRP', 'var')
                fprintf('\nWARNING! SRP acceleration computation skipped due to missing Sun ephemerides despite SRP data have been provided!\n')
            end
        end
    end

end

%% Cannonball SRP acceleration
if bSunPosValid
    dAccSRP = dCoeffSRP * dPosSunToSC./dSCdistToSun;
else
    dAccSRP = zeros(3,1);
end

dAccJ3 = zeros(3, 1);

%% Acceleration sum
strAccelInfo = struct();

if nargout > 1
    strAccelInfo.dAccMain           = dAccTot;
    strAccelInfo.dTotAcc3rdBody     = dTotAcc3rdBody;
    strAccelInfo.dAcc3rdSun         = dAcc3rdSun;
    strAccelInfo.dAccSRP            = dAccSRP;
    strAccelInfo.dAccDrag           = dAccDrag;
    strAccelInfo.dResidualAccel     = dResidualAccel;
    strAccelInfo.dAccJ2             = dAccJ2;
end

dAccTot = dAccTot + dAccJ2 + dAccJ3 + dTotAcc3rdBody +...
          dAcc3rdSun + dAccDrag + dAccSRP + dResidualAccel;

%% Compute output state time derivative
% Replace to be more general, using indices

dPosVeldt(1:6) = [dxState_IN(ui16posVelIdx(4:6));
                dAccTot];

end
