function [dPosVelProcessQcov, dUnmodelAccProcessQcov, dPosUnmodelAccCrossQcov, dVelUnmodelAccCrossQcov] = ...
                        evalProcessNoiseResidualAccel(...
                                                      dDeltaTstep, ...
                                                      dSigma2WN, ...
                                                      dTimeConst, ...
                                                      dDefaultDeltaTstep,...
                                                      dDefaultPosVelProcessQcov, ...
                                                      dDefaultUnmodelAccProcessQcov, ...
                                                      dDefaultPosUnmodelAccCrossQcov, ...
                                                      dDefaultVelUnmodelAccCrossQcov)%#codegen
%% SIGNATURE
% [dPosVelProcessQcov, dUnmodelAccProcessQcov, dPosUnmodelAccCrossQcov, dVelUnmodelAccCrossQcov] = ...
%     evalProcessNoiseResidualAccel(dDeltaTstep, ...
%                                   dSigma2WN, ...
%                                   dTimeConst, ...
%                                   dDefaultDeltaTstep, ...
%                                   dDefaultPosVelProcessQcov, ...
%                                   dDefaultUnmodelAccProcessQcov, ...
%                                   dDefaultPosUnmodelAccCrossQcov, ...
%                                   dDefaultVelUnmodelAccCrossQcov) %#codegen
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Evaluate the discrete process noise covariance of position, velocity and a residual (unmodelled)
% acceleration modelled per axis as a first-order Gauss-Markov (FOGM) process (dynamic model compensation):
%   rdot = v,  vdot = a,  adot = -beta*a + w,  E[w(t) w(s)] = q*delta(t - s),  beta = 1/dTimeConst.
% With e1 = exp(-beta*T) and e2 = exp(-2*beta*T), the blocks per axis over a step T are [1, 2]:
%   Q_rr = q*(T^3/(3*beta^2) - T^2/beta^3 + T/beta^4*(1 - 2*e1) + (1 - e2)/(2*beta^5))
%   Q_rv = q*(T^2/(2*beta^2) - T/beta^3*(1 - e1) + (1 - e1)/beta^4 - (1 - e2)/(2*beta^4))
%   Q_ra = q*((1 - e2)/(2*beta^3) - T*e1/beta^2)
%   Q_vv = q*(T/beta^2 - 2*(1 - e1)/beta^3 + (1 - e2)/(2*beta^3))
%   Q_va = q*(1 - e1)^2/(2*beta^2)
%   Q_aa = q*(1 - e2)/(2*beta)
% These equal the Van Loan integral of the continuous model [3]. For small beta*T their terms cancel: the
% relative error of Q_rr is about 3e-11 at beta*T = 0.1, 1e-7 at 0.02 and 1e-1 at 1e-3.
% For beta*T < 1 each block is therefore evaluated with its Taylor series in x = beta*T, derived here.
% The responses of r, v and a to a unit impulse of w at time 0 are g_k(s) = sum_n (-beta)^n s^(n+k)/(n+k)!,
% with k = 2, 1, 0 for r, v, a. Since Q_jk = q * int_0^T g_j(s) g_k(s) ds [3], term-by-term integration gives
%   Q_jk = q * T^(j+k+1) * sum_N (-x)^N * c_N,  c_N = sum_{m=0..N} 1/((m+j)! (N-m+k)!) / (N+j+k+1).
% With 24 terms, the maximum relative error of the six blocks against an 80-digit evaluation of the closed
% forms is below 7e-16 for beta*T from 1e-6 to 1. The closed forms stay below 6e-15 from 1 to 20.
% When the four default blocks are given and dDeltaTstep equals dDefaultDeltaTstep within 2*eps, the
% defaults are returned as given.
% REFERENCES:
% [1] B. D. Tapley, B. E. Schutz, and G. H. Born, Statistical Orbit Determination, Elsevier Academic Press,
%     2004, Section 4.9 and Appendix F.
% [2] K. A. Myers and B. D. Tapley, 'Dynamical Model Compensation for Near-Earth Satellite Orbit
%     Determination', AIAA Journal, vol. 13, no. 3, pp. 343-349, Mar. 1975, doi: 10.2514/3.49702.
% [3] C. F. Van Loan, 'Computing integrals involving the matrix exponential', IEEE Transactions on Automatic
%     Control, vol. 23, no. 3, pp. 395-404, Jun. 1978, doi: 10.1109/TAC.1978.1101743.
% [4] N. Stacey and S. D'Amico, 'Adaptive and Dynamically Constrained Process Noise Estimation for Orbit
%     Determination', IEEE Trans. Aerosp. Electron. Syst., vol. 57, no. 5, pp. 2920-2937, Oct. 2021.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDeltaTstep                       (1,1) Propagation step T [s].
% dSigma2WN                         (3,1) Driving white-noise PSD q per axis [length^2/s^5].
% dTimeConst                        (3,1) FOGM time constant per axis, 1/beta [s].
% dDefaultDeltaTstep                (1,1) Step of the precomputed default blocks [s].
% dDefaultPosVelProcessQcov         (6,6) Precomputed position-velocity block.
% dDefaultUnmodelAccProcessQcov     (3,3) Precomputed residual-acceleration block.
% dDefaultPosUnmodelAccCrossQcov    (3,3) Precomputed position-acceleration cross block.
% dDefaultVelUnmodelAccCrossQcov    (3,3) Precomputed velocity-acceleration cross block.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dPosVelProcessQcov                (6,6) Position-velocity block [Q_rr, Q_rv; Q_rv, Q_vv], diagonal per axis.
% dUnmodelAccProcessQcov            (3,3) Residual-acceleration block Q_aa.
% dPosUnmodelAccCrossQcov           (3,3) Position-acceleration cross block Q_ra.
% dVelUnmodelAccCrossQcov           (3,3) Velocity-acceleration cross block Q_va.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 14-04-2024  Pietro Califano  First version coded.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Correct Q_vv and Q_va, set Q_rv and add argument blocks.
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  Evaluate the blocks with Taylor series for beta*T < 1.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------
arguments (Input)
    dDeltaTstep                     (1,1) double
    dSigma2WN                       (3,1) double
    dTimeConst                      (3,1) double
    dDefaultDeltaTstep              (1,1) double = 0.0
    dDefaultPosVelProcessQcov       (6,6) double = zeros(6)
    dDefaultUnmodelAccProcessQcov   (3,3) double = zeros(3)
    dDefaultPosUnmodelAccCrossQcov  (3,3) double = zeros(3)
    dDefaultVelUnmodelAccCrossQcov  (3,3) double = zeros(3)
end
arguments (Output)
    dPosVelProcessQcov              (6,6) double
    dUnmodelAccProcessQcov          (3,3) double
    dPosUnmodelAccCrossQcov         (3,3) double
    dVelUnmodelAccCrossQcov         (3,3) double
end

%% Function code
% Return the precomputed blocks when the caller supplied them for this step
if (nargin > 4) && (abs(dDeltaTstep - dDefaultDeltaTstep) <= 2*eps)
    dPosVelProcessQcov      = dDefaultPosVelProcessQcov;
    dUnmodelAccProcessQcov  = dDefaultUnmodelAccProcessQcov;
    dPosUnmodelAccCrossQcov = dDefaultPosUnmodelAccCrossQcov;
    dVelUnmodelAccCrossQcov = dDefaultVelUnmodelAccCrossQcov;
    return
end

% Allocate the output blocks
dPosVelProcessQcov      = zeros(6); % Position and velocity
dUnmodelAccProcessQcov  = zeros(3); % Residual acceleration (FOGM)
dPosUnmodelAccCrossQcov = zeros(3); % Position-residual acceleration cross covariance
dVelUnmodelAccCrossQcov = zeros(3); % Velocity-residual acceleration cross covariance

% Compute the powers of beta and the decay factors over the step
dBeta = 1./dTimeConst;
dBeta2 = dBeta.*dBeta;
dBeta3 = dBeta2.*dBeta;

dExpMinBetaDT  = exp(-dBeta.*dDeltaTstep);
dExpMin2BetaDT = exp(-2.0.*dBeta.*dDeltaTstep);

% Residual acceleration autocovariance Q_aa
dUnmodelAccProcessQcov(1:3, 1:3) = diag( dSigma2WN./(2.0 .* dBeta) .* (1.0 - dExpMin2BetaDT) );

% Position autocovariance Q_rr
dPosVelProcessQcov(1:3, 1:3) = diag( dSigma2WN .*( dDeltaTstep^3./(3*dBeta2) ...
    - dDeltaTstep^2./dBeta3 ...
    + dDeltaTstep./(dBeta3.*dBeta) .* (1.0 - 2*dExpMinBetaDT) ...
    + 0.5./(dBeta3.*dBeta.*dBeta) .* (1.0  -dExpMin2BetaDT)) );

% Position-velocity cross covariance Q_rv, in both off-diagonal blocks
dPosVelCrossQcov = diag( dSigma2WN.* (0.5./dBeta2 * dDeltaTstep^2 ...
    - dDeltaTstep./dBeta3 .* (1.0-dExpMinBetaDT) ...
    + 1.0./(dBeta3.*dBeta) .* (1.0-dExpMinBetaDT) ...
    - 0.5./(dBeta3.*dBeta) .* (1.0-dExpMin2BetaDT) ) );

dPosVelProcessQcov(1:3, 4:6) = dPosVelCrossQcov;
dPosVelProcessQcov(4:6, 1:3) = dPosVelCrossQcov;

% Velocity autocovariance Q_vv
dPosVelProcessQcov(4:6, 4:6) = diag( dSigma2WN .* ( dDeltaTstep./dBeta2 ...
    - 2.0./dBeta3 .* (1.0 - dExpMinBetaDT) ...
    + 0.5./dBeta3 .* (1.0 - dExpMin2BetaDT) ) );

% Position-residual acceleration cross covariance Q_ra
dPosUnmodelAccCrossQcov(1:3, 1:3) = diag( dSigma2WN.* (0.5./dBeta3 .*(1.0 - dExpMin2BetaDT) ...
    - 1./dBeta2 .* dDeltaTstep .* dExpMinBetaDT) );

% Velocity-residual acceleration cross covariance Q_va
dVelUnmodelAccCrossQcov(1:3, 1:3) = diag( dSigma2WN .* 0.5./dBeta2 .* (1.0 - dExpMinBetaDT).^2 );

% Replace the closed forms with the Taylor series on axes where they lose accuracy
dBetaDT = dBeta .* dDeltaTstep;
for ui8Axis = uint8(1):uint8(3)
    if dBetaDT(ui8Axis) < 1.0
        dSeriesBlocks = EvalFogmBlocksSeries_(dBetaDT(ui8Axis), dDeltaTstep, dSigma2WN(ui8Axis));

        dPosVelProcessQcov(ui8Axis, ui8Axis)         = dSeriesBlocks(1);
        dPosVelProcessQcov(ui8Axis, ui8Axis + 3)     = dSeriesBlocks(2);
        dPosVelProcessQcov(ui8Axis + 3, ui8Axis)     = dSeriesBlocks(2);
        dPosUnmodelAccCrossQcov(ui8Axis, ui8Axis)    = dSeriesBlocks(3);
        dPosVelProcessQcov(ui8Axis + 3, ui8Axis + 3) = dSeriesBlocks(4);
        dVelUnmodelAccCrossQcov(ui8Axis, ui8Axis)    = dSeriesBlocks(5);
        dUnmodelAccProcessQcov(ui8Axis, ui8Axis)     = dSeriesBlocks(6);
    end
end

end

%% LOCAL FUNCTIONS
function dSeriesBlocks = EvalFogmBlocksSeries_(dBetaDT, dDeltaTstep, dSigma2WN)
%% SIGNATURE
% dSeriesBlocks = EvalFogmBlocksSeries_(dBetaDT, dDeltaTstep, dSigma2WN)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Evaluate the six FOGM process noise blocks of one axis with 24 terms of their Taylor series in
% x = beta*T: Q_jk = q * T^(j+k+1) * sum_N (-x)^N * c_N, c_N = sum_m 1/((m+j)! (N-m+k)!) / (N+j+k+1).
% j and k are 2, 1, 0 for position, velocity and acceleration. See the header of the caller.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dBetaDT       (1,1) beta*T of the axis, below 1.
% dDeltaTstep   (1,1) Propagation step T [s].
% dSigma2WN     (1,1) Driving white-noise PSD q of the axis.
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dSeriesBlocks (1,6) [Q_rr, Q_rv, Q_ra, Q_vv, Q_va, Q_aa] of the axis.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  First version, small beta*T branch.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% None.
% -------------------------------------------------------------------------------------------------------------
arguments (Input)
    dBetaDT     (1,1) double
    dDeltaTstep (1,1) double
    dSigma2WN   (1,1) double
end
arguments (Output)
    dSeriesBlocks (1,6) double
end

%% Function code
% Number of series terms and state orders (j, k) of each block
ui8NumTerms = uint8(24);
ui8RowOrder = uint8([2, 2, 2, 1, 1, 0]);
ui8ColOrder = uint8([2, 1, 0, 1, 0, 0]);

% Tabulate 1/n! for n = 0 to the largest index the coefficients need
dInvFactorials = ones(1, double(ui8NumTerms) + 4);
for ui8Idx = uint8(2):uint8(numel(dInvFactorials))
    dInvFactorials(ui8Idx) = dInvFactorials(ui8Idx - 1) / double(ui8Idx - 1);
end

% Sum the series of each block
dSeriesBlocks = zeros(1, 6);
for ui8Block = uint8(1):uint8(6)
    dRowOrder = double(ui8RowOrder(ui8Block));
    dColOrder = double(ui8ColOrder(ui8Block));

    dSeriesSum = 0.0;
    dPowerOfMinusX = 1.0;
    for dTermIdx = 0:double(ui8NumTerms) - 1
        % Coefficient c_N of this term
        dCoeffSum = 0.0;
        for dSplitIdx = 0:dTermIdx
            dCoeffSum = dCoeffSum + dInvFactorials(dSplitIdx + dRowOrder + 1) ...
                * dInvFactorials(dTermIdx - dSplitIdx + dColOrder + 1);
        end

        dSeriesSum = dSeriesSum + dPowerOfMinusX * dCoeffSum / (dTermIdx + dRowOrder + dColOrder + 1);
        dPowerOfMinusX = -dPowerOfMinusX * dBetaDT;
    end

    dSeriesBlocks(ui8Block) = dSigma2WN * dDeltaTstep^(dRowOrder + dColOrder + 1) * dSeriesSum;
end
end
