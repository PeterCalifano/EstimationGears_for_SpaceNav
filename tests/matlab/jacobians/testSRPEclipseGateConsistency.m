function tests = testSRPEclipseGateConsistency
% Function-based tests of the eclipse flag as read by the orbit dynamics (filterDynLEO) and by the dynamics
% Jacobian (EvalJac_InertialPosVelDyn). The flag is true in shadow. Expected values: the cannonball SRP model
% a = P0 (AU/d)^2 Cr A/m along the Sun-to-spacecraft direction in sunlight, zero in shadow, and a central
% finite difference of the SRP term alone (area A minus area zero) for the Jacobian. Units: km, s, kg.
tests = functiontests(localfunctions);
end

function setupOnce(~)
charThisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(charThisDir, "../../../"));
SetupPaths_EstimationGears;
end

%% Tests
function testSRPAccelerationSunlitAndShadow(testCase)
% Flag from CheckForEclipseMainSphereBody: SRP magnitude P0 (AU/d)^2 Cr A/m when sunlit, zero in umbra
strCase = BuildOrbitCase_(30.0);
dSRPaccel = EvalSRPAccel_(strCase, strCase.dxState);

dSunToSC = strCase.dxState(1:3) - strCase.dSunPosition;
dDistance = norm(dSunToSC);

% Solar pressure at 1 AU, 1367 W/m^2 / c, in N/km^2 (km scale of the library)
dPressure1AU = 1e3 * 4.55982118135873851770e-6;
dExpectedMagnitude = dPressure1AU * (1.495978707e8 / dDistance)^2 * strCase.dReflCoeff * strCase.dAreaSRP / strCase.dMass;

% Tolerance relative to the SRP magnitude: the term is read as a difference of two total accelerations
testCase.verifyEqual(dSRPaccel, dExpectedMagnitude * dSunToSC / dDistance, 'AbsTol', 1e-8 * dExpectedMagnitude, ...
    'SRP acceleration in sunlight does not match the cannonball model.');

strCase = BuildOrbitCase_(170.0);
dSRPaccel = EvalSRPAccel_(strCase, strCase.dxState);

testCase.verifyEqual(dSRPaccel, zeros(3, 1), 'SRP acceleration is not zero in umbra.');
end

function testJacobianMatchesDynamicsSunlit(testCase)
% Sunlit (30 deg from the Sun direction): the SRP position partials of the Jacobian match a central finite
% difference of the SRP acceleration of the dynamics. The partials are about 5e-17 1/s^2 here; the finite
% difference carries a round-off of about 2e-20 1/s^2 from the total acceleration
strCase = BuildOrbitCase_(30.0);

[dJacSRP, dFiniteDiffSRP] = EvalSRPJacobians_(strCase);

testCase.verifyGreaterThan(max(abs(dFiniteDiffSRP), [], 'all'), 1e-18);
testCase.verifyEqual(dJacSRP, dFiniteDiffSRP, 'AbsTol', 1e-19, ...
    'SRP partials of the Jacobian do not match the dynamics in sunlight.');
end

function testJacobianMatchesDynamicsShadow(testCase)
% Umbra (170 deg from the Sun direction): no SRP in the dynamics, so no SRP partials in the Jacobian
strCase = BuildOrbitCase_(170.0);

[dJacSRP, dFiniteDiffSRP] = EvalSRPJacobians_(strCase);

testCase.verifyEqual(dFiniteDiffSRP, zeros(3), 'SRP acceleration of the dynamics is not zero in umbra.');
testCase.verifyEqual(dJacSRP, zeros(3), 'Jacobian has SRP partials in umbra.');
end

function testLiteralFlagsInDynamics(testCase)
% Direct callers that set the flag by hand: false (sunlit) enables SRP, true (in eclipse) disables it,
% whatever the geometry
strCase = BuildOrbitCase_(30.0);

strCase.strDynParams.bIsInEclipse = false;
testCase.verifyGreaterThan(norm(EvalSRPAccel_(strCase, strCase.dxState)), 0.0, ...
    'Flag false (sunlit) does not enable SRP in the dynamics.');

strCase.strDynParams.bIsInEclipse = true;
testCase.verifyEqual(EvalSRPAccel_(strCase, strCase.dxState), zeros(3, 1), ...
    'Flag true (in eclipse) does not disable SRP in the dynamics.');
end

function testLiteralFlagsInJacobian(testCase)
% Same reading in the Jacobian: false gives SRP partials, true gives none
strCase = BuildOrbitCase_(30.0);

strCase.strDynParams.bIsInEclipse = false;
testCase.verifyGreaterThan(max(abs(EvalSRPJacobian_(strCase)), [], 'all'), 1e-18, ...
    'Flag false (sunlit) does not enable the SRP partials.');

strCase.strDynParams.bIsInEclipse = true;
testCase.verifyEqual(EvalSRPJacobian_(strCase), zeros(3), ...
    'Flag true (in eclipse) does not disable the SRP partials.');
end

%% Helpers
function strCase = BuildOrbitCase_(dAngleFromSunDeg)
% Spacecraft at 7000 km in the x-y plane, dAngleFromSunDeg from the Sun direction (+x, 1 AU). Earth-like main
% body, Sun as the only third body, no drag, no J2. State [pos; vel; residual acc; bias A; bias B] (15).
dAngle = deg2rad(dAngleFromSunDeg);

strCase.dSunPosition = [1.495978707e8; 0.0; 0.0];   % [km]
strCase.dReflCoeff = 1.5;
strCase.dAreaSRP = 10.0 / 1e6;                       % [km^2] (10 m^2)
strCase.dMass = 10.0;                                % [kg]

strCase.dxState = zeros(15, 1);
strCase.dxState(1:3) = 7000.0 * [cos(dAngle); sin(dAngle); 0.0];   % [km]
strCase.dxState(4:6) = 7.546 * [-sin(dAngle); cos(dAngle); 0.0];   % [km/s]
strCase.dTimetag = 50.0;                                           % [s]

strStatesIdx = struct();
strStatesIdx.ui8posVelIdx        = uint8(1:6);
strStatesIdx.ui8ResidualAccelIdx = uint8(7:9);
strStatesIdx.ui8AImeasBiasIdx    = uint8(10:12);
strStatesIdx.ui8CRAmeasBiasIdx   = uint8(13:15);

strCase.strFilterConstConfig = struct();
strCase.strFilterConstConfig.ui16StateSize       = uint16(15);
strCase.strFilterConstConfig.strStatesIdx        = strStatesIdx;
strCase.strFilterConstConfig.bUseKilometersScale = true;
strCase.strFilterConstConfig.bOrbitStateOnly     = false;
strCase.strFilterConstConfig.bEstimateGravParam  = false;

strCase.strFilterMutabConfig = struct();
strCase.strFilterMutabConfig.bConsiderStatesMode = false(1, 15);

% Constant ephemerides: degree-2 Chebyshev interpolants over [0, 100] s with only the T0 coefficient non-zero.
% Coefficients are stored per output component: [c0, c1, c2] of x, then of y, then of z
strOrbitData = struct();
strOrbitData.ui32PolyDeg     = uint32(2);
strOrbitData.dChbvPolycoeffs = kron(strCase.dSunPosition, [1.0; 0.0; 0.0]);
strOrbitData.dTimeLowBound   = 0.0;
strOrbitData.dTimeUpBound    = 100.0;

strAttData = struct();
strAttData.ui32PolyDeg          = uint32(2);
strAttData.dChbvPolycoeffs      = kron([1.0; 0.0; 0.0; 0.0], [1.0; 0.0; 0.0]);
strAttData.dsignSwitchIntervals = zeros(0, 2);
strAttData.dTimeLowBound        = 0.0;
strAttData.dTimeUpBound         = 100.0;

strDynParams = struct();
strDynParams.strBody3rdData = struct('strOrbitData', strOrbitData, 'dGM', 1.32712440018e11);
strDynParams.dBodyEphemerides = strCase.dSunPosition;

strDynParams.strMainData = struct();
strDynParams.strMainData.strAttData     = strAttData;
strDynParams.strMainData.dGM            = 398600.4418;   % [km^3/s^2]
strDynParams.strMainData.dCoeffJ2       = 0.0;
strDynParams.strMainData.dRefRadius     = 6378.137;      % [km]
strDynParams.strMainData.dEarthSpinRate = 7.292115e-5;   % [rad/s]

% Exponential atmosphere, USSA76 table (Vallado, Fundamentals of Astrodynamics and Applications, Table 8-4).
% Drag is off (zero drag coefficient), but the density lookup needs the full table
strDynParams.strAtmExpModel = struct();
strDynParams.strAtmExpModel.dh0 = [0 25 30 40 50 60 70 80 90 100 110 120 130 140 ...
                                   150 180 200 250 300 350 400 450 500 600 700 800 900 1000];       % [km]
strDynParams.strAtmExpModel.ddensity0 = [1.225 4.008e-2 1.841e-2 3.996e-3 1.027e-3 3.097e-4 8.283e-5 ...
                                         1.846e-5 3.416e-6 5.606e-7 9.708e-8 2.222e-8 8.152e-9 3.831e-9 ...
                                         2.076e-9 5.194e-10 2.541e-10 6.073e-11 1.916e-11 7.014e-12 2.803e-12 ...
                                         1.184e-12 5.215e-13 1.137e-13 3.070e-14 1.136e-14 5.759e-15 3.561e-15];   % [kg/m^3]
strDynParams.strAtmExpModel.dH = [7.310 7.310 6.427 6.546 7.360 8.342 7.583 6.661 5.927 5.533 5.703 6.782 ...
                                  9.973 13.243 16.322 21.652 27.974 34.934 43.342 49.755 54.513 58.019 ...
                                  60.980 65.654 76.377 100.587 147.203 208.020];                    % [km]

strDynParams.strSCdata = struct();
strDynParams.strSCdata.dSCmass        = strCase.dMass;
strDynParams.strSCdata.dReflCoeff     = strCase.dReflCoeff;
strDynParams.strSCdata.dA_SRP         = strCase.dAreaSRP;
strDynParams.strSCdata.dDragCoeff     = 0.0;
strDynParams.strSCdata.dDragCrossArea = 0.0;
% Reference pressure at 1 AU in km units: 1367 W/m^2 over the speed of light, scaled by 1e3
strDynParams.strSRPdata = struct('dP_SRP0', 1e3 * 1367 / 299792458, ...
                                 'dP_SRP', 0.0);

% Caller pattern: set the flag from the geometry before evaluating the dynamics and the Jacobian
strDynParams.bIsInEclipse = CheckForEclipseMainSphereBody(strCase.dSunPosition, ...
                                                          strCase.dxState(1:3), ...
                                                          strDynParams.strMainData.dRefRadius);

strCase.strDynParams = strDynParams;
end

function dSRPaccel = EvalSRPAccel_(strCase, dxState)
% SRP term of the dynamics alone: acceleration with area A minus acceleration with area zero
strDynParamsNoSRP = strCase.strDynParams;
strDynParamsNoSRP.strSCdata.dA_SRP = 0.0;

dRHSwithSRP = filterDynLEO(strCase.dTimetag, dxState, strCase.strDynParams, ...
                           strCase.strFilterMutabConfig, strCase.strFilterConstConfig);
dRHSnoSRP = filterDynLEO(strCase.dTimetag, dxState, strDynParamsNoSRP, ...
                         strCase.strFilterMutabConfig, strCase.strFilterConstConfig);

dSRPaccel = dRHSwithSRP(4:6) - dRHSnoSRP(4:6);
end

function dJacSRP = EvalSRPJacobian_(strCase)
% SRP block of the Jacobian alone: d(acceleration)/d(position) with area A minus with area zero
strDynParamsNoSRP = strCase.strDynParams;
strDynParamsNoSRP.strSCdata.dA_SRP = 0.0;

dJacWithSRP = EvalJac_InertialPosVelDyn(strCase.dxState, strCase.dTimetag, strCase.strDynParams, ...
                                        strCase.strFilterMutabConfig, strCase.strFilterConstConfig);
dJacNoSRP = EvalJac_InertialPosVelDyn(strCase.dxState, strCase.dTimetag, strDynParamsNoSRP, ...
                                      strCase.strFilterMutabConfig, strCase.strFilterConstConfig);

dJacSRP = dJacWithSRP(4:6, 1:3) - dJacNoSRP(4:6, 1:3);
end

function [dJacSRP, dFiniteDiffSRP] = EvalSRPJacobians_(strCase)
% Analytic SRP block and its central finite difference over the position (step 100 km, flag held fixed)
dJacSRP = EvalSRPJacobian_(strCase);

dStep = 100.0;   % [km]
dFiniteDiffSRP = zeros(3);

for idP = 1:3
    dPert = zeros(15, 1);
    dPert(idP) = dStep;
    dFiniteDiffSRP(:, idP) = (EvalSRPAccel_(strCase, strCase.dxState + dPert) ...
                              - EvalSRPAccel_(strCase, strCase.dxState - dPert)) / (2.0 * dStep);
end
end
