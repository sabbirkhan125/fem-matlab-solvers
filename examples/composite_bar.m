%COMPOSITE_BAR  Statically indeterminate aluminum-steel bar (MMAE 532, Project 1).
%
%   A ---- B ------- C ------- D      fixed at A and D
%   |  8in |  10 in  |  10 in  |
%   aluminum (A to C), dia 1-1/8 in   steel (C to D), dia 1-5/8 in
%   loads: 18 kip at B and 14 kip at C, both in +x
%
% Solved two ways and compared:
%   1) exact compatibility method (release D, then restore u_D = 0)
%   2) 1-D bar finite elements (bar1d)

clear; clc;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));

Ea = 10.4e6;  Es = 29e6;                     % psi
Aa = pi*1.125^2/4;  As = pi*1.625^2/4;       % in^2
x  = [0 8 18 28];                            % A, B, C, D (in)
EA = [Ea*Aa; Ea*Aa; Es*As];                  % AB, BC, CD
F  = [0; 18e3; 14e3; 0];                     % lbf

% --- 1) compatibility method
L = diff(x).';
deltaD = 8/EA(1)*(18e3+14e3) + 10/EA(2)*14e3;   % u_D with support D removed
flex   = sum(L./EA);                             % u_D per unit force at D
RD_exact = deltaD/flex;
RA_exact = 18e3 + 14e3 - RD_exact;

% --- 2) finite elements
[u, R, N] = bar1d(x, EA, F, [1 4]);

fprintf('                 exact        FE\n');
fprintf('R_A  (kip)   %9.3f  %9.3f\n', RA_exact/1e3, -R(1)/1e3);
fprintf('R_D  (kip)   %9.3f  %9.3f\n', RD_exact/1e3, -R(4)/1e3);
fprintf('u_B  (in)                %9.6f\n', u(2));
fprintf('u_C  (in)                %9.6f\n', u(3));
fprintf('N_AB, N_BC, N_CD (kip): %7.3f %7.3f %7.3f   (+ = tension)\n', N/1e3);
