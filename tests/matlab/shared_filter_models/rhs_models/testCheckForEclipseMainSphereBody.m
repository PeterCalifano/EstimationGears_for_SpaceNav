function tests = testCheckForEclipseMainSphereBody
% Function-based unit tests of CheckForEclipseMainSphereBody: the output is true when the spacecraft is in the
% shadow of a spherical main body (point Sun). Geometry: Sun on +x at 1 AU, main body radius 6378.137 km.
% Oracle: the spacecraft is in shadow when the segment from the spacecraft to the Sun crosses the sphere.
tests = functiontests(localfunctions);
end

function setupOnce(~)
charThisDir = fileparts(mfilename('fullpath'));
addpath(fullfile(charThisDir, "../../../../"));
SetupPaths_EstimationGears;
end

%% Tests
function testSunlitAndUmbraPositions(testCase)
% 7000 km radius in the x-y plane, angle from the Sun direction: 0 and 30 deg sunlit, 170 and 180 deg in umbra
% (170 deg is 1216 km from the shadow axis)
dSunPosition = SunPosition_();

testCase.verifyFalse(CheckForEclipseMainSphereBody(dSunPosition, PositionAtAngle_(7000.0, 0.0), BodyRadius_()), ...
    'Sub-solar position flagged as in eclipse.');
testCase.verifyFalse(CheckForEclipseMainSphereBody(dSunPosition, PositionAtAngle_(7000.0, deg2rad(30.0)), BodyRadius_()), ...
    'Sunlit position flagged as in eclipse.');
testCase.verifyTrue(CheckForEclipseMainSphereBody(dSunPosition, PositionAtAngle_(7000.0, deg2rad(170.0)), BodyRadius_()), ...
    'Umbra position not flagged as in eclipse.');
testCase.verifyTrue(CheckForEclipseMainSphereBody(dSunPosition, PositionAtAngle_(7000.0, pi), BodyRadius_()), ...
    'Anti-solar position not flagged as in eclipse.');
end

function testTangentBoundary(testCase)
% The line of sight to the Sun is tangent to the body at theta_t = acos(R/r) + acos(R/d_Sun); for r = 7000 km,
% theta_t = 1.99545359358042940501 rad (114.331069126 deg), evaluated with 30 digits outside MATLAB
dTangentAngle = 1.99545359358042940501;   % [rad]
dSunPosition = SunPosition_();

bJustLit = CheckForEclipseMainSphereBody(dSunPosition, PositionAtAngle_(7000.0, dTangentAngle - 1e-7), BodyRadius_());
bJustShadow = CheckForEclipseMainSphereBody(dSunPosition, PositionAtAngle_(7000.0, dTangentAngle + 1e-7), BodyRadius_());

testCase.verifyFalse(bJustLit, 'Position 0.7 m before the shadow boundary flagged as in eclipse.');
testCase.verifyTrue(bJustShadow, 'Position 0.7 m past the shadow boundary not flagged as in eclipse.');
end

function testTransitionAlongCircularOrbit(testCase)
% Sweep the angle from the Sun direction from 0 to 180 deg: the flag switches once, from false to true, at
% theta_t = 114.331069126 deg
dAnglesDeg = 0.0:0.5:180.0;
bFlags = false(size(dAnglesDeg));

for idA = 1:numel(dAnglesDeg)
    bFlags(idA) = CheckForEclipseMainSphereBody(SunPosition_(), ...
                                                PositionAtAngle_(7000.0, deg2rad(dAnglesDeg(idA))), ...
                                                BodyRadius_());
end

testCase.verifyEqual(bFlags, dAnglesDeg > 114.331069126, 'Eclipse flag does not switch at the tangent angle.');
end

function testAgreesWithSegmentSphereIntersection(testCase)
% Random positions (seeded) between 6600 and 60000 km: the flag must equal the segment-sphere test, with and
% without the Sun distance input. Positions within 1 km of the shadow boundary are skipped.
objRng = RandStream('mt19937ar', 'Seed', 3);
ui32NumSamples = uint32(2000);
dSunPosition = SunPosition_();
dRadius = BodyRadius_();

bExpectedShadow = false(ui32NumSamples, 1);
bFlagDefaultDist = false(ui32NumSamples, 1);
bFlagGivenDist = false(ui32NumSamples, 1);
bChecked = false(ui32NumSamples, 1);

for idS = 1:ui32NumSamples
    dDirection = randn(objRng, 3, 1);
    dDirection = dDirection / norm(dDirection);
    dPosition = (6600.0 + 53400.0 * rand(objRng)) * dDirection;

    % Closest point to the body centre on the segment from the spacecraft to the Sun
    dSegment = dSunPosition - dPosition;
    dParam = min(max(- dot(dPosition, dSegment) / dot(dSegment, dSegment), 0.0), 1.0);
    dMinDistance = norm(dPosition + dParam * dSegment);

    bChecked(idS) = abs(dMinDistance - dRadius) >= 1.0;
    bExpectedShadow(idS) = dMinDistance < dRadius;

    bFlagDefaultDist(idS) = CheckForEclipseMainSphereBody(dSunPosition, dPosition, dRadius);
    bFlagGivenDist(idS) = CheckForEclipseMainSphereBody(dSunPosition, dPosition, dRadius, norm(dSunPosition));
end

testCase.verifyEqual(bFlagDefaultDist(bChecked), bExpectedShadow(bChecked), ...
    'Eclipse flag disagrees with the segment-sphere test (Sun distance computed inside).');
testCase.verifyEqual(bFlagGivenDist(bChecked), bExpectedShadow(bChecked), ...
    'Eclipse flag disagrees with the segment-sphere test (Sun distance given).');

% Both outcomes must be well represented in the sample
testCase.verifyGreaterThan(nnz(bChecked), 1900);
testCase.verifyGreaterThan(nnz(bExpectedShadow & bChecked), 50);
end

function testGeneratedCodeOutsideTheRangeOfAcos(testCase)
% Compiled code must give the flag, and not a domain error, for two inputs outside the range of acos: an
% estimated position inside the body, and a direction to the Sun whose cosine rounds to a value above one.
assumeTrue(testCase, ~isempty(which('codegen')), 'MATLAB Coder is required.');
charBuildRoot = tempname;
mkdir(charBuildRoot);
testCase.addTeardown(@() RemoveBuild_(charBuildRoot));
addpath(charBuildRoot);

objConfig = coder.config('mex');
objConfig.EnableDynamicMemoryAllocation = false;
codegen('-config', objConfig, 'CheckForEclipseMainSphereBody', ...
        '-args', {zeros(3, 1), zeros(3, 1), 0, 0}, ...
        '-d', fullfile(charBuildRoot, 'build'), ...
        '-o', fullfile(charBuildRoot, 'CheckForEclipse_test_mex'));

% The Sun is visible from every point of the day side up to the surface, and hidden on the night side.
% A position inside the body continues the value of the surface.
dSunPosition = SunPosition_();
dSunDistance = norm(dSunPosition);
testCase.verifyFalse(CheckForEclipse_test_mex(dSunPosition, PositionAtAngle_(6000.0, deg2rad(30.0)), ...
                                              BodyRadius_(), dSunDistance));
testCase.verifyTrue(CheckForEclipse_test_mex(dSunPosition, PositionAtAngle_(6000.0, deg2rad(150.0)), ...
                                             BodyRadius_(), dSunDistance));

% Positions on the line to the Sun. The cosine between these parallel vectors rounds to 1 + eps.
dSunPosition = 2.0e7 * [1.0; 3.0; 4.0];
dPosition = 1400.0 * [1.0; 3.0; 4.0];
testCase.verifyFalse(CheckForEclipse_test_mex(dSunPosition, dPosition, BodyRadius_(), 0.0));
testCase.verifyTrue(CheckForEclipse_test_mex(dSunPosition, -dPosition, BodyRadius_(), 0.0));
end

%% Helpers
function dSunPosition = SunPosition_()
dSunPosition = [1.495978707e8; 0.0; 0.0];   % [km]
end

function dRadius = BodyRadius_()
dRadius = 6378.137;   % [km]
end

function dPosition = PositionAtAngle_(dRadius, dAngle)
% Position in the x-y plane at dAngle [rad] from the +x (Sun) direction
dPosition = dRadius * [cos(dAngle); sin(dAngle); 0.0];
end

function RemoveBuild_(charBuildRoot)
clear CheckForEclipse_test_mex
rmpath(charBuildRoot);
rmdir(charBuildRoot, 's');
end
