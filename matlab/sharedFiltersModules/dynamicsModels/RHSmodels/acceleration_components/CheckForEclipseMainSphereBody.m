function [bIsInEclipse] = CheckForEclipseMainSphereBody(dSunPositionFromMain_W, ...
                                                        dPositionFromMain_W, ...
                                                        dMainBodyRadius, ...
                                                        dDistSunFromMain) %#codegen
arguments
    dSunPositionFromMain_W  (3,1) double {mustBeNumeric}
    dPositionFromMain_W     (3,1) double {mustBeNumeric}
    dMainBodyRadius         (1,1) double {mustBeNumeric} 
    dDistSunFromMain        (1,1) double {mustBeNumeric} = 0.0
end
%% SIGNATURE
% [bIsInEclipse] = CheckForEclipseMainSphereBody(dSunPositionFromMain_W, ...
%                                                         dPositionFromMain_W, ...
%                                                         dMainBodyRadius, ...
%                                                         dDistToSun) %#codegen
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Function checking for eclipse occurrence using spherical body model and a point Sun. The output is true
% when the main body blocks the line of sight from the spacecraft to the Sun (spacecraft in shadow).
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dSunPositionFromMain_W  (3,1) double {mustBeNumeric}
% dPositionFromMain_W     (3,1) double {mustBeNumeric}
% dMainBodyRadius         (1,1) double {mustBeNumeric}
% dDistSunFromMain        (1,1) double {mustBeNumeric} = 0.0
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% bIsInEclipse (1,1) logical   True in shadow, false in sunlight
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 07-07-2025    Omar Regantini, Pietro Califano     Function implemented.
% 19-12-2026    Pietro Califano, Claude    Return true in shadow; the flag was true in sunlight.
% 23-12-2026    Pietro Califano, Claude (Opus 5.6)  Limit the cosines to the range of acos.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% [-]
% -------------------------------------------------------------------------------------------------------------

% Compute Sun distance
if (dDistSunFromMain - 10 * eps) < 0
    dDistSunFromMain = norm(dSunPositionFromMain_W);
end

% Compute direction to Sun from Main
dDirSunFromMain_W = dSunPositionFromMain_W / dDistSunFromMain;

% Compute direction to SC
dDistanceFromMain_W = norm(dPositionFromMain_W);
dDirFromMain_W = dPositionFromMain_W / dDistanceFromMain_W;

% Sun-Main-Spacecraft angle. Roundoff can move the cosine of two parallel directions out of [-1, 1],
% where acos stops compiled code or returns NaN.
dCosTheta = dot(dDirSunFromMain_W, dDirFromMain_W);
dThetaAngle = acos(min(max(dCosTheta, -1.0), 1.0));

% Compute angular radius of body as seen from SC. An estimated position can lie inside the body, where
% no tangent line exists: the angle is then zero, as on the surface.
dAngSizeMainFromSC = acos(min(dMainBodyRadius / dDistanceFromMain_W, 1.0));

% Compute angular radius of body as seen from Sun
dAngSizeMainFromSun = acos(min(dMainBodyRadius / dDistSunFromMain, 1.0));

% Determine if in eclipse. Tangent-line test: the Sun is visible when theta < theta1 + theta2, with
% theta_i = acos(R/r_i) (Curtis, Orbital Mechanics for Engineering Students, 3rd ed., Algorithm 12.3).
% An undefined direction (NaN) gives the angle pi and the flag is true, so the dynamics apply no SRP
bIsInEclipse = not(dThetaAngle < (dAngSizeMainFromSC + dAngSizeMainFromSun));
end
