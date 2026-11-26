
function [egv_sim,egh_sim] = function_MA_Qp_inPaper(fGHz,sig,cl,theta,egv_fresnel,egh_fresnel)
%==========================================================================
% Input Parameters:
%   fGHz        - Frequency (GHz)
%   sig         - RMS surface height (cm)
%   cl          - Surface correlation length (cm)
%   theta       - Incidence angle (degrees)
%   egv_fresnel - Fresnel emissivity for V-polarization
%   egh_fresnel - Fresnel emissivity for H-polarization
%
% Output Parameters:
%   egv_sim     - MA-Qp simulated emissivity for V-polarization
%   egh_sim     - MA-Qp simulated emissivity for H-polarization
%
% Description:
%   Calculates the emissivity of a rough soil surface using the
%   multi-angular Qp (MA-Qp) model, assuming a Gaussian-correlated
%   surface.
%
% Author: Guangjin Liu
% Date  : November 26, 2026
%
% Parameters are rounded according to Tables 2-4 in the manuscript.
%==========================================================================

    sl = sig ./ cl;  % RMS slope
    %======================================================================
    % 1. Base Qp parameters at 10.65 GHz (Table 2)
    %======================================================================
    % V-polarization
    p_1065v = [-3.5385E-3, 0.2816, -0.2900, ...
               -8.5266E-4, 8.8563E-2, 0.5886, ...
                9.8792E-3, -0.6708, -9.0263E-2];
    Qp_1065V_base = calc_base_qp(p_1065v, theta, sl);
    % H-polarization
    p_1065h = [6.5035E-4, 7.505E-2, -0.1401, ...
               -3.3498E-6, 5.2146E-2, 0.3315, ...
               -2.4311E-3, -4.8042E-4, -1.4263E-2];
    Qp_1065H_base = calc_base_qp(p_1065h, theta, sl);
    %======================================================================
    % 2. Frequency-dependent Qp parameters (Table 3)
    %======================================================================
    if fGHz == 6.925
        Qp_v = 0.9810 .* Qp_1065V_base + 2.7971E-3;
        Qp_h = 0.9713 .* Qp_1065H_base + 6.6818E-4;
    elseif fGHz == 10.65
        Qp_v = Qp_1065V_base;
        Qp_h = Qp_1065H_base;
    elseif fGHz == 18.7
        Qp_v = 0.9889 .* Qp_1065V_base + 2.8562E-4;
        Qp_h = 1.0129 .* Qp_1065H_base + 4.4517E-5;
    elseif fGHz == 36.5
        Qp_v = 0.9775 .* Qp_1065V_base - 9.1652E-4;
        Qp_h = 1.0232 .* Qp_1065H_base + 1.1330E-3;
    %======================================================================
    % 3. Base Qp parameters at 1.4 GHz (Table 4)
    %======================================================================
    elseif fGHz == 1.4
        % V-polarization
        p_1_4v = [-6.080E-2, 5.699E-3, 9.720E-3, ...
                   1.188E-1, 1.664E-2, 1.044E-2, ...
                  -8.903E-3, 8.862E-3, 9.927E-3];
        % H-polarization
        p_1_4h = [-9.032E-4, 1.874E-1, -3.484E-1, ...
                  -5.711E-4, 7.993E-2, 8.574E-1, ...
                  -8.018E-3, 1.353E-1, -2.639E-2];
        Qp_v = calc_base_qp(p_1_4v, theta, sl);
        Qp_h = calc_base_qp(p_1_4h, theta, sl);
    else
        error('Unsupported frequency: %.4f GHz.', fGHz);
    end
    %======================================================================
    % 4. Calculate surface emissivity
    %======================================================================
    egv_sim = (1 - Qp_v) .* egv_fresnel + Qp_v .* egh_fresnel;
    egh_sim = (1 - Qp_h) .* egh_fresnel + Qp_h .* egv_fresnel;
end
%==========================================================================
% Local function: Calculate base Qp
%==========================================================================
function Qp = calc_base_qp(p, theta, sl)
    a = p(1).*theta.^2 + p(2).*theta + p(3);
    b = p(4).*theta.^2 + p(5).*theta + p(6);
    c = p(7).*theta.^2 + p(8).*theta + p(9);
    Qp = exp(a + b .* log(sl ./ (1 + sl)) + c .* sl);
end
