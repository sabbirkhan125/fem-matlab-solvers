%PRATT_TRUSS  Timber Pratt truss bridge (MMAE 532, Project 1).
%
%   5 bays of 0.5 m, height 0.5 m, 4 x 4 mm timber members (E = 13.1 GPa).
%   1.5 kN down at each interior bottom node. Pin at node 1, roller at node 6.
%   Nodes 1-6 along the bottom chord, 7-10 along the top chord;
%   verticals at nodes 2-5, diagonals running down toward mid-span.

clear; clc;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));

E = 13.1e9;              % Pa
A = 16e-6;               % m^2 (4 mm x 4 mm)

XY = [0.0 0.0; 0.5 0.0; 1.0 0.0; 1.5 0.0; 2.0 0.0; 2.5 0.0;   % 1..6 bottom
      0.5 0.5; 1.0 0.5; 1.5 0.5; 2.0 0.5];                    % 7..10 top

EL = [1 2; 2 3; 3 4; 4 5; 5 6;      % bottom chord
      7 8; 8 9; 9 10;               % top chord
      1 7; 10 6;                    % end posts
      2 7; 3 8; 4 9; 5 10;          % verticals
      7 3; 8 4; 9 5; 10 4];         % diagonals

F = zeros(2*size(XY,1),1);
F(2*[2 3 4 5]) = -1500;             % N

fixed = [1 2 2*6];                  % pin (u1, v1), roller (v6)

[u, R, N, info] = truss2d(XY, EL, E, A, F, fixed);

fprintf('rank(Kff) = %d of %d\n', info.rank, info.nFree);
fprintf('Reactions: A_y = %.3f kN, F_y = %.3f kN, A_x = %.3f kN\n', R(2)/1e3, R(12)/1e3, R(1)/1e3);
[vmax, iMax] = max(abs(u(2:2:end)));
fprintf('Max |v| = %.1f mm at node %d\n', vmax*1e3, iMax);
fprintf('Member force range: %.2f kN to %.2f kN\n', min(N)/1e3, max(N)/1e3);
fprintf('Peak stress: %.0f MPa\n', max(abs(N))/A/1e6);
for e = 1:size(EL,1)
    if N(e) >= 0, tc = 'T'; else, tc = 'C'; end
    fprintf('  e%2d (%2d-%2d): %8.3f kN  %s\n', e, EL(e,1), EL(e,2), N(e)/1e3, tc);
end
