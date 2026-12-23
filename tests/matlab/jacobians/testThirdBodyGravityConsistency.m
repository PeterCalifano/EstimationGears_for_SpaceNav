function tests = testThirdBodyGravityConsistency
%% SIGNATURE
% tests = testThirdBodyGravityConsistency
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Verify EstimationGears third-body RHS and Jacobian paths against independent
% physical differential-gravity oracles. Coverage includes axial and arbitrary
% three-dimensional geometry, the separate Sun path, multi-body accumulation,
% direct analytic Jacobians, and finite-difference consistency. The Sun is placed in
% every octant, bodies without a valid position are skipped, and the MEX function of
% the force model is compared with MATLAB.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% None.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% tests    MATLAB function-test suite for third-body gravity consistency.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 13-07-2026  Pietro Califano            Add axial RHS and finite-difference Jacobian regressions.
% 22-07-2026  Pietro Califano, Codex     Extend independent physical-oracle coverage.
% 09-09-2026  Pietro Califano, Codex gpt-6    Retain small physical derivatives and reuse MathCore differences.
% 23-12-2026  Pietro Califano, Claude (Opus 5.6)  Cover all Sun octants, missing bodies, three bodies and
%                                                 the MEX function.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% EvalRHS_DynLEO()
% EvalJac_3rdBodyGrav()
% ComputeFiniteDiffJacobian()
% -------------------------------------------------------------------------------------------------------------
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.TestData.charOriginalPath = path;
charTestDirectory = fileparts(mfilename('fullpath'));
charRepositoryRoot = fileparts(fileparts(fileparts(charTestDirectory)));
addpath(charRepositoryRoot);
SetupPaths_EstimationGears;
end

function teardownOnce(testCase)
path(testCase.TestData.charOriginalPath);
end

function testThirdBodyAccelerationMatchesAxialOracle(testCase)
dxState = [7000.0; 0.0; 0.0; 0.0; 0.0; 0.0];
dBodyEphemerides = [140000.0; 0.0; 0.0; 70000.0; 0.0; 0.0];
dThirdBodyGMs = [0.0; 100.0];

dRhs = EvalLeoRhs_(dxState, dBodyEphemerides, dThirdBodyGMs);
dExpectedAcceleration = ComputePhysicalThirdBodyAcceleration_( ...
    dxState(1:3), dBodyEphemerides(4:6), dThirdBodyGMs(2));

testCase.verifyGreaterThan(dExpectedAcceleration(1), 0.0);
testCase.verifyEqual(dRhs(4:6), dExpectedAcceleration, 'AbsTol', 1.0e-13);
end

function testThirdBodyAccelerationMatchesThreeDimensionalOracle(testCase)
dxState = [7000.0; 1400.0; -700.0; 0.0; 0.0; 0.0];
dBodyPosition_IN = [70000.0; -14000.0; 7000.0];
dBodyEphemerides = [140000.0; 28000.0; -21000.0; dBodyPosition_IN];
dThirdBodyGMs = [0.0; 100.0];

dRhs = EvalLeoRhs_(dxState, dBodyEphemerides, dThirdBodyGMs);
dExpectedAcceleration = ComputePhysicalThirdBodyAcceleration_( ...
    dxState(1:3), dBodyPosition_IN, dThirdBodyGMs(2));

testCase.verifyEqual(dRhs(4:6), dExpectedAcceleration, 'AbsTol', 1.0e-13);
end

function testSunAccelerationMatchesThreeDimensionalOracle(testCase)
dxState = [7000.0; 1400.0; -700.0; 0.0; 0.0; 0.0];
dSunPosition_IN = [70000.0; -14000.0; 7000.0];
dBodyEphemerides = [dSunPosition_IN; 140000.0; 28000.0; -21000.0];
dThirdBodyGMs = [100.0; 0.0];

dRhs = EvalLeoRhs_(dxState, dBodyEphemerides, dThirdBodyGMs);
dExpectedAcceleration = ComputePhysicalThirdBodyAcceleration_( ...
    dxState(1:3), dSunPosition_IN, dThirdBodyGMs(1));

testCase.verifyEqual(dRhs(4:6), dExpectedAcceleration, 'AbsTol', 1.0e-13);
end

function testMultipleBodiesAccumulatePhysicalAcceleration(testCase)
dxState = [7000.0; 1400.0; -700.0; 0.0; 0.0; 0.0];
dBodyPositions_IN = [70000.0, 140000.0,  -90000.0; ...
                    -14000.0,  28000.0,   60000.0; ...
                      7000.0, -21000.0, -110000.0];
dThirdBodyGMs = [50.0; 100.0; 200.0];

dRhs = EvalLeoRhs_(dxState, dBodyPositions_IN(:), dThirdBodyGMs);
dExpectedAcceleration = zeros(3, 1);
for idBody = 1:size(dBodyPositions_IN, 2)
    dExpectedAcceleration = dExpectedAcceleration + ...
        ComputePhysicalThirdBodyAcceleration_( ...
            dxState(1:3), dBodyPositions_IN(:, idBody), dThirdBodyGMs(idBody));
end

testCase.verifyEqual(dRhs(4:6), dExpectedAcceleration, 'AbsTol', 1.0e-13);
end

function testSolarAccelerationMatchesOracleInEveryOctant(testCase)
% The result must not depend on the signs of the Sun coordinates.
dxState = [7000.0; 1400.0; -700.0; 0.0; 0.0; 0.0];
dSunGM = 1.327e11;
dCoeffSRP = 1.0e-10;

for ui8Octant = uint8(0):uint8(7)
    dSigns = 1.0 - 2.0 * double(bitget(ui8Octant, uint8([1; 2; 3])));
    dSunPosition_IN = dSigns .* [1.4e8; 4.0e7; 1.0e7];
    dRhs = EvalLeoRhs_(dxState, dSunPosition_IN, dSunGM, dCoeffSRP);

    % Solar pressure pushes the spacecraft away from the Sun
    dDirectionToSun_IN = (dSunPosition_IN - dxState(1:3)) / norm(dSunPosition_IN - dxState(1:3));
    dSolarGravity = ComputePhysicalThirdBodyAcceleration_(dxState(1:3), dSunPosition_IN, dSunGM);
    dExpectedAcceleration = dSolarGravity - dCoeffSRP * dDirectionToSun_IN;

    testCase.verifyEqual(dRhs(4:6), dExpectedAcceleration, 'AbsTol', 1.0e-20);
end
end

function testBodyWithoutValidPositionIsSkipped(testCase)
% The other body must keep its full effect, and force and Jacobian must accept the same positions.
dxState = [7000.0; 1400.0; -700.0; 0.0; 0.0; 0.0];
dSunPosition_IN = [-1.4e8; -4.0e7; -1.0e7];
dMoonPosition_IN = [3.0e5; -2.0e5; 1.0e5];
dSunGM = 1.327e11;
dMoonGM = 4902.8;
dCoeffSRP = 1.0e-10;
dRhsSunOnly = EvalLeoRhs_(dxState, dSunPosition_IN, dSunGM, dCoeffSRP);
dMoonGravity = ComputePhysicalThirdBodyAcceleration_(dxState(1:3), dMoonPosition_IN, dMoonGM);

for dInvalidPosition_IN = [[0.0; 0.0; 0.0], [1.4e8; NaN; 1.0e7]]
    % Without the Sun there is neither solar gravity nor solar pressure
    dRhs = EvalLeoRhs_(dxState, dInvalidPosition_IN, dSunGM, dCoeffSRP);
    testCase.verifyEqual(dRhs(4:6), zeros(3, 1));

    % The Moon keeps its effect without the Sun
    dRhs = EvalLeoRhs_(dxState, ...
                       [dInvalidPosition_IN; dMoonPosition_IN], ...
                       [dSunGM; dMoonGM], ...
                       dCoeffSRP);
    testCase.verifyEqual(dRhs(4:6), dMoonGravity, 'AbsTol', 1.0e-20);

    % A placeholder has no gravity; a body with gravity but no position gives a warning
    dBodyPositions_IN = [dSunPosition_IN; dInvalidPosition_IN];
    fcnEvalPlaceholder = @() EvalLeoRhs_(dxState, dBodyPositions_IN, [dSunGM; 0.0], dCoeffSRP);
    fcnEvalMissingBody = @() EvalLeoRhs_(dxState, dBodyPositions_IN, [dSunGM; dMoonGM], dCoeffSRP);

    dRhs = testCase.verifyWarningFree(fcnEvalPlaceholder);
    testCase.verifyEqual(dRhs, dRhsSunOnly);

    dRhs = testCase.verifyWarning(fcnEvalMissingBody, 'EvalRHS_DynLEO:MissingBodyPosition');
    testCase.verifyEqual(dRhs, dRhsSunOnly);

    % The Jacobian skips the same positions as the force
    testCase.verifyEqual(EvalThirdBodyJacobian_(dxState, dInvalidPosition_IN, dSunGM), zeros(6));
end
end

function testGeneratedForceModelMatchesMatlab(testCase)
assumeTrue(testCase, ~isempty(which('codegen')), 'MATLAB Coder is required.');
charBuildRoot = tempname;
mkdir(charBuildRoot);
testCase.addTeardown(@() RemoveBuild_(charBuildRoot));
addpath(charBuildRoot);
objConfig = coder.config('mex');
objConfig.EnableDynamicMemoryAllocation = false;
objConfig.EnableVariableSizing = false;

dxState = [7000.0; 1400.0; -700.0; 0.1; 7.5; 0.2];
dBodyPositions_IN = [-1.4e8,  3.0e5, -2.0e8; ...
                     -4.0e7, -2.0e5,  5.0e7; ...
                     -1.0e7,  1.0e5,  3.0e7];
dThirdBodyGMs = [1.327e11; 4902.8; 3.2e5];

for ui32NumBodies = uint32([1, 3])
    cellInputs = BuildLeoInputs_(dxState, ...
                                 reshape(dBodyPositions_IN(:, 1:ui32NumBodies), [], 1), ...
                                 dThirdBodyGMs(1:ui32NumBodies), ...
                                 1.0e-10);
    cellCodegenArgs = cellInputs;
    cellCodegenArgs{end} = coder.Constant(cellInputs{end});

    clear DynLeoFixed_test_mex
    codegen('-config', objConfig, 'EvalRHS_DynLEO', '-args', cellCodegenArgs, ...
            '-d', fullfile(charBuildRoot, 'build'), ...
            '-o', fullfile(charBuildRoot, 'DynLeoFixed_test_mex'));

    dRhsMatlab = EvalRHS_DynLEO(cellInputs{:});
    testCase.verifyEqual(DynLeoFixed_test_mex(cellInputs{:}), dRhsMatlab, 'AbsTol', 1.0e-20);

    % The same binary must accept a missing Sun
    cellInputs{2}(1:3) = 0.0;
    dRhsMatlab = EvalRHS_DynLEO(cellInputs{:});
    testCase.verifyEqual(DynLeoFixed_test_mex(cellInputs{:}), dRhsMatlab, 'AbsTol', 1.0e-20);
end
end

function testThirdBodyJacobianMatchesAxialAnalyticOracle(testCase)
dxState = [1.0; 0.0; 0.0; 0.0; 0.0; 0.0];
dBodyPosition_IN = [10.0; 0.0; 0.0];
dBodyGM = 100.0;

dActualJacobian = EvalThirdBodyJacobian_( ...
    dxState, dBodyPosition_IN, dBodyGM);
dExpectedJacobian = ComputePhysicalThirdBodyJacobian_( ...
    dxState(1:3), dBodyPosition_IN, dBodyGM);

testCase.verifyGreaterThan(dExpectedJacobian(1, 1), 0.0);
testCase.verifyEqual(dActualJacobian(4:6, 1:3), dExpectedJacobian, ...
    'AbsTol', 1.0e-13);
end

function testThirdBodyJacobianMatchesThreeDimensionalAnalyticOracle(testCase)
dxState = [1.0; 0.2; -0.1; 0.0; 0.0; 0.0];
dBodyPosition_IN = [10.0; -2.0; 1.0];
dBodyGM = 100.0;

dActualJacobian = EvalThirdBodyJacobian_( ...
    dxState, dBodyPosition_IN, dBodyGM);
dExpectedJacobian = ComputePhysicalThirdBodyJacobian_( ...
    dxState(1:3), dBodyPosition_IN, dBodyGM);

testCase.verifyEqual(dActualJacobian(4:6, 1:3), dExpectedJacobian, ...
    'AbsTol', 1.0e-13);
end

function testSmallPhysicalJacobianEntriesAreRetained(testCase)
dxState = [1; 0.2; -0.1; 0; 0; 0];
dBodyPosition_IN = [10; -2; 1];
dBodyGM = 1e-14;
dActual = EvalThirdBodyJacobian_(dxState, dBodyPosition_IN, dBodyGM);
dExpected = ComputePhysicalThirdBodyJacobian_(dxState(1:3), dBodyPosition_IN, dBodyGM);
dNumeric = ComputeFiniteDiffJacobian(@(dPosition) ComputePhysicalThirdBodyAcceleration_( ...
    dPosition, dBodyPosition_IN, dBodyGM), dxState(1:3), 1e-5);

% Small values are valid derivatives; their scale does not make them numerical noise.
verifyLessThan(testCase, max(abs(dExpected), [], 'all'), eps);
verifyGreaterThan(testCase, norm(dActual(4:6, 1:3), 'fro'), 0);
verifyEqual(testCase, dActual(4:6, 1:3), dExpected, 'RelTol', 1e-13, 'AbsTol', 1e-32);
verifyEqual(testCase, dActual(4:6, 1:3), dNumeric, 'RelTol', 1e-8, 'AbsTol', 1e-28);
end

function testThirdBodyJacobianMatchesPhysicalFiniteDifference(testCase)
dxState = zeros(6, 1);
dxState(1:3) = [1.0; 0.2; -0.1];
dBodyPosition_IN = [10.0; -2.0; 1.0];
dBodyGM = 100.0;

dActualJacobian = EvalThirdBodyJacobian_( ...
    dxState, dBodyPosition_IN, dBodyGM);
dExpectedJacobian = ComputeFiniteDiffJacobian(@(dPosition) ...
    ComputePhysicalThirdBodyAcceleration_(dPosition, dBodyPosition_IN, dBodyGM), ...
    dxState(1:3), 1e-5);

testCase.verifyEqual(dActualJacobian(4:6, 1:3), dExpectedJacobian, ...
    'AbsTol', 1.0e-10);
end

function dRhs = EvalLeoRhs_(dxState, dBodyEphemerides, dThirdBodyGMs, dCoeffSRP)
if nargin < 4
    dCoeffSRP = 0.0;
end
cellInputs = BuildLeoInputs_(dxState, dBodyEphemerides, dThirdBodyGMs, dCoeffSRP);
dRhs = EvalRHS_DynLEO(cellInputs{:});
end

function cellInputs = BuildLeoInputs_(dxState, dBodyEphemerides, dThirdBodyGMs, dCoeffSRP)
% Switch off main-body gravity, J2 and drag to isolate the other bodies and solar pressure.
dAtmosphereTable = [linspace(0.0, 1000.0, 25).', ones(25, 2)];
cellInputs = {dxState, dBodyEphemerides, eye(3), dAtmosphereTable, ...
              0.0, 0.0, 6378.0, 0.0, 0.0, 0.0, 1.0, ...
              dThirdBodyGMs, dCoeffSRP, zeros(3, 1), uint16([1, 6])};
end

function RemoveBuild_(charBuildRoot)
clear DynLeoFixed_test_mex
rmpath(charBuildRoot);
rmdir(charBuildRoot, 's');
end

function dJacobian = EvalThirdBodyJacobian_(dxState, dBodyPosition_IN, dBodyGM)
strDynParams = struct();
strDynParams.strBody3rdData = struct('dGM', dBodyGM);
strDynParams.dBodyEphemerides = dBodyPosition_IN;
strFilterConstConfig.strStatesIdx.ui8posVelIdx = uint8((1:6).');
dJacobian = EvalJac_3rdBodyGrav(dxState, strDynParams, strFilterConstConfig);
end

function dAcceleration_IN = ComputePhysicalThirdBodyAcceleration_( ...
        dSpacecraftPosition_IN, dBodyPosition_IN, dBodyGM)
%COMPUTEPHYSICALTHIRDBODYACCELERATION Evaluate target-relative differential gravity.
%
% The 3x1 positions are inertial vectors [m] measured from the main body and
% dBodyGM is [m^3/s^2]. The output is [m/s^2]. This test oracle is independent
% of production gravity helpers, owns no state, and is not generated flight code.
dBodyFromSpacecraft_IN = dBodyPosition_IN - dSpacecraftPosition_IN;
dAcceleration_IN = dBodyGM .* ( ...
    dBodyFromSpacecraft_IN ./ norm(dBodyFromSpacecraft_IN).^3 - ...
    dBodyPosition_IN ./ norm(dBodyPosition_IN).^3);
end

function dJacobian = ComputePhysicalThirdBodyJacobian_( ...
        dSpacecraftPosition_IN, dBodyPosition_IN, dBodyGM)
% Evaluate the physical acceleration derivative independently of production.
dBodyFromSpacecraft_IN = dBodyPosition_IN - dSpacecraftPosition_IN;
dDistance = norm(dBodyFromSpacecraft_IN);
dJacobian = dBodyGM .* ( ...
    3.0 .* (dBodyFromSpacecraft_IN * transpose(dBodyFromSpacecraft_IN)) ./ dDistance.^5 - ...
    eye(3) ./ dDistance.^3);
end
