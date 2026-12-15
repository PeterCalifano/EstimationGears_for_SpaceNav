function dDiscreteProcessNoiseCov = ComputeVanLoanProcessNoiseCov(dDeltaTstep, dDynMatrix, dContinuousNoiseCov)
%% SIGNATURE
% dDiscreteProcessNoiseCov = ComputeVanLoanProcessNoiseCov(dDeltaTstep, dDynMatrix, dContinuousNoiseCov)
% -------------------------------------------------------------------------------------------------------------
%% DESCRIPTION
% Test reference for discrete process noise. Compute Qd = int_0^T Phi(s) Qc Phi(s)' ds of the linear
% model xdot = A x + w, E[w(t) w(s)'] = Qc delta(t - s), with Van Loan's matrix exponential method:
%   E = expm([-A, Qc; 0, A'] * T),  Phi = E(n+1:2n, n+1:2n)',  Qd = Phi * E(1:n, n+1:2n).
% It uses only the continuous model, so it is independent of any closed form under test. Host only.
% REFERENCES:
% [1] C. F. Van Loan, 'Computing integrals involving the matrix exponential', IEEE Transactions on Automatic
%     Control, vol. 23, no. 3, pp. 395-404, Jun. 1978, doi: 10.1109/TAC.1978.1101743.
% -------------------------------------------------------------------------------------------------------------
%% INPUT
% dDeltaTstep           (1,1) Step T [s].
% dDynMatrix            (n,n) Continuous dynamics matrix A.
% dContinuousNoiseCov   (n,n) Continuous white-noise PSD matrix Qc (already mapped to the state).
% -------------------------------------------------------------------------------------------------------------
%% OUTPUT
% dDiscreteProcessNoiseCov  (n,n) Discrete process noise covariance Qd over T, symmetrized.
% -------------------------------------------------------------------------------------------------------------
%% CHANGELOG
% 15-12-2026  Pietro Califano, Claude (Opus 5.5)  First version, reference for the FOGM process noise tests.
% -------------------------------------------------------------------------------------------------------------
%% DEPENDENCIES
% expm.
% -------------------------------------------------------------------------------------------------------------
arguments (Input)
    dDeltaTstep             (1,1) double {mustBeNonnegative}
    dDynMatrix              (:,:) double
    dContinuousNoiseCov     (:,:) double
end
arguments (Output)
    dDiscreteProcessNoiseCov (:,:) double
end

%% Function code
% Build the Van Loan block matrix of the continuous model
ui32StateSize = uint32(size(dDynMatrix, 1));
dVanLoanMatrix = [-dDynMatrix, dContinuousNoiseCov; ...
                  zeros(ui32StateSize), transpose(dDynMatrix)] * dDeltaTstep;

% Take the transition matrix and the noise integral from its exponential
dVanLoanExp = expm(dVanLoanMatrix);
ui32LowerIdx = ui32StateSize + 1:2 * ui32StateSize;
dStateTransitionMat = transpose(dVanLoanExp(ui32LowerIdx, ui32LowerIdx));
dDiscreteProcessNoiseCov = dStateTransitionMat * dVanLoanExp(1:ui32StateSize, ui32LowerIdx);

% Remove the roundoff asymmetry of the product
dDiscreteProcessNoiseCov = 0.5 * (dDiscreteProcessNoiseCov + transpose(dDiscreteProcessNoiseCov));
end
