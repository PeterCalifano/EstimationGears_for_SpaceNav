function tests = testComputeLinearizedMappedQcov
% Function-based unit tests of ComputeLinearizedMappedQcov (trapezoidal discrete process noise).
% Expected values come from the continuous white-noise acceleration model and the FOGM model (Tapley, Schutz
% and Born, Statistical Orbit Determination, 2004, sec. 4.9), and from properties of a covariance matrix.
tests = functiontests(localfunctions);
end

function setupOnce(~)
charThisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(charThisDir, "../../../../"));
SetupPaths_EstimationGears;
end

%% Tests
function testFreeParticleSingleStep(testCase)
% 1D free particle, PSD q on the velocity, one step t. Trapezoidal rule, exact in Q_pv and Q_vv:
% Q_pp = q t^3/2, Q_pv = q t^2/2, Q_vv = q t (the exact Q_pp is q t^3/3)
dPSD = 0.01;        % [unit^2/s^3]
dDeltaTime = 2.0;   % [s]

strFilterConstConfig = struct('ui16StateSize', uint16(2));
strFilterMutabConfig = BuildMutabConfig_([0.0; 1.0], dPSD, false(1, 2));
dSTM = [1.0, dDeltaTime; 0.0, 1.0];

dQcov = ComputeLinearizedMappedQcov(dDeltaTime, ...
                                    struct(), ...
                                    strFilterMutabConfig, ...
                                    strFilterConstConfig, ...
                                    dSTM, ...
                                    zeros(2));

dExpectedQcov = [0.04, 0.02;
                 0.02, 0.02];

testCase.verifyEqual(dQcov, dExpectedQcov, 'AbsTol', 1e-15, ...
    'Free-particle trapezoidal process noise does not match q*[t^3/2, t^2/2; t^2/2, t].');
end

function testScalarFOGMSingleStep(testCase)
% Scalar FOGM state x' = -x/tau + w, Phi = exp(-t/tau): Q_d = (t/2) q (1 + exp(-2 t/tau))
dPSD = 1.0e-4;
dTimeConst = 500.0;     % [s]
dDeltaTime = 5.0;       % [s]

strFilterConstConfig = struct('ui16StateSize', uint16(1));
strFilterMutabConfig = BuildMutabConfig_(1.0, dPSD, false);

dQcov = ComputeLinearizedMappedQcov(dDeltaTime, ...
                                    struct(), ...
                                    strFilterMutabConfig, ...
                                    strFilterConstConfig, ...
                                    exp(-dDeltaTime / dTimeConst), ...
                                    -1.0 / dTimeConst);

% Literal from 2.5e-4 * (1 + exp(-0.02)), 30 significant digits
testCase.verifyEqual(dQcov, 4.95049668326688825555e-4, 'RelTol', 1e-14);
end

function testSymmetricAndPositiveSemiDefinite(testCase)
% Orbit-like state with a generic, non-symmetric transition matrix: Q must be exactly symmetric, positive
% semi-definite, and not smaller than (t/2) L Q_in L^T, the first term of the trapezoid
strCase = BuildOrbitWithBiasesCase_();
strFilterMutabConfig = BuildMutabConfig_(strCase.dMapMatrix, strCase.dInputNoise, false(1, 15));

dQcov = ComputeLinearizedMappedQcov(strCase.dDeltaTime, ...
                                    struct(), ...
                                    strFilterMutabConfig, ...
                                    strCase.strFilterConstConfig, ...
                                    strCase.dSTM, ...
                                    strCase.dDynMatrix);

dFirstTerm = 0.5 * strCase.dDeltaTime * (strCase.dMapMatrix * strCase.dInputNoise * strCase.dMapMatrix');
dTol = 1e-12 * norm(dFirstTerm);

testCase.verifyTrue(issymmetric(dQcov), 'Process noise covariance is not exactly symmetric.');
testCase.verifyGreaterThanOrEqual(min(eig(dQcov)), -dTol, 'Process noise covariance is not positive semi-definite.');
testCase.verifyGreaterThanOrEqual(min(eig(dQcov - dFirstTerm)), -dTol, ...
    'Process noise covariance is smaller than (t/2) L Q_in L^T.');
end

function testConsiderStatesHaveNoNoise(testCase)
% The bias states (10:15) are consider states and the transition matrix does not couple them to the other
% states: their rows and columns of Q are zero, and the estimated block equals the result obtained by removing
% their input noise instead of masking them
strCase = BuildOrbitWithBiasesCase_();

bConsiderMask = [false(1, 9), true(1, 6)];
strMaskedConfig = BuildMutabConfig_(strCase.dMapMatrix, strCase.dInputNoise, bConsiderMask);

dInputNoiseNoBias = strCase.dInputNoise;
dInputNoiseNoBias(7:12, 7:12) = 0.0;
strNoBiasNoiseConfig = BuildMutabConfig_(strCase.dMapMatrix, dInputNoiseNoBias, false(1, 15));

dQcovMasked = ComputeLinearizedMappedQcov(strCase.dDeltaTime, ...
                                          struct(), ...
                                          strMaskedConfig, ...
                                          strCase.strFilterConstConfig, ...
                                          strCase.dSTM, ...
                                          strCase.dDynMatrix);

dQcovNoBiasNoise = ComputeLinearizedMappedQcov(strCase.dDeltaTime, ...
                                               struct(), ...
                                               strNoBiasNoiseConfig, ...
                                               strCase.strFilterConstConfig, ...
                                               strCase.dSTM, ...
                                               strCase.dDynMatrix);

testCase.verifyEqual(dQcovMasked(10:15, :), zeros(6, 15), 'Consider-state rows of Q are not zero.');
testCase.verifyEqual(dQcovMasked(:, 10:15), zeros(15, 6), 'Consider-state columns of Q are not zero.');
testCase.verifyEqual(dQcovMasked(1:9, 1:9), dQcovNoBiasNoise(1:9, 1:9), 'RelTol', 1e-14);

% The estimated states keep their noise: Q_vv >= (t/2) q_v, Q_aa >= (t/2) q_a
testCase.verifyGreaterThanOrEqual(diag(dQcovMasked(4:6, 4:6)), 0.5 * strCase.dDeltaTime * diag(strCase.dInputNoise(1:3, 1:3)));
testCase.verifyGreaterThanOrEqual(diag(dQcovMasked(7:9, 7:9)), 0.5 * strCase.dDeltaTime * diag(strCase.dInputNoise(4:6, 4:6)));
end

%% Helpers
function strFilterMutabConfig = BuildMutabConfig_(dMapMatrix, dInputNoise, bConsiderMask)
strFilterMutabConfig = struct();
strFilterMutabConfig.dProcessNoiseMapMatrix   = dMapMatrix;
strFilterMutabConfig.dInputProcessNoiseMatrix = dInputNoise;
strFilterMutabConfig.bConsiderStatesMode      = bConsiderMask;
end

function strCase = BuildOrbitWithBiasesCase_()
% State [pos(3); vel(3); residual acceleration FOGM(3); bias A FOGM(3); bias B FOGM(3)], units km and s.
% Noise channels: velocity (1:3), residual acceleration (4:6), bias A (7:9), bias B (10:12).
strCase.dDeltaTime = 5.0; % [s]
strCase.strFilterConstConfig = struct('ui16StateSize', uint16(15));

% Point-mass gravity gradient at 7000 km along a generic direction
dGM = 398600.4418;                      % [km^3/s^2]
dPosition = 7000.0 * [0.6; -0.48; 0.64]; % [km]
dRadius = norm(dPosition);
dGravityGradient = dGM / dRadius^3 * (3.0 * (dPosition * dPosition') / dRadius^2 - eye(3));

strCase.dDynMatrix = zeros(15);
strCase.dDynMatrix(1:3, 4:6) = eye(3);
strCase.dDynMatrix(4:6, 1:3) = dGravityGradient;
strCase.dDynMatrix(4:6, 7:9) = eye(3);
strCase.dDynMatrix(7:9, 7:9) = - eye(3) / 2500.0;
strCase.dDynMatrix(10:12, 10:12) = - eye(3) / 500.0;
strCase.dDynMatrix(13:15, 13:15) = - eye(3) / 200.0;

% Exact transition matrix of the linear system over the step
strCase.dSTM = expm(strCase.dDynMatrix * strCase.dDeltaTime);

strCase.dMapMatrix = zeros(15, 12);
strCase.dMapMatrix(4:6, 1:3)     = eye(3);
strCase.dMapMatrix(7:9, 4:6)     = eye(3);
strCase.dMapMatrix(10:12, 7:9)   = eye(3);
strCase.dMapMatrix(13:15, 10:12) = eye(3);

strCase.dInputNoise = diag([8e-18 * ones(1, 3), 1e-16 * ones(1, 3), 1e-4 * ones(1, 3), 2.5e-5 * ones(1, 3)]);
end
