% Original course script, as submitted in the MMAE 532 Project 1 report.
% Kept unchanged for reference. Note: despite the header, this is the FULL
% 5-bay bridge with 4 loads, not the half-symmetry model. The cleaned,
% reusable version is src/truss2d.m + examples/pratt_truss.m.
%
% -------- 2D TRUSS: full bridge, consistent units (N, m, Pa) --------
clear; clc
E = 13.1e9;                     % Pa
A = 16e-6;                      % m^2  (4 mm x 4 mm)
% Node coordinates (5 bays, 0.5 m; top at 0.5 m)
XY = [ 0.0 0.0; 0.5 0.0; 1.0 0.0; 1.5 0.0; 2.0 0.0; 2.5 0.0;   % 1..6 bottom
       0.5 0.5; 1.0 0.5; 1.5 0.5; 2.0 0.5 ];                  % 7..10 top

% Pratt truss connectivity (no mechanisms)
EL = [ 1 2; 2 3; 3 4; 4 5; 5 6;      % bottom chord
       7 8; 8 9; 9 10;               % top chord
       1 7; 10 6;                    % end posts
       2 7; 3 8; 4 9; 5 10;          % verticals
       7 3; 8 4; 9 5; 10 4 ];        % diagonals (down toward mid-span)

nd = size(XY,1); ndof = 2*nd;
K = zeros(ndof); F = zeros(ndof,1);

% Loads: 1.5 kN down at bottom nodes 2..5 (N)
F(2*2) = -1500; F(2*3) = -1500; F(2*4) = -1500; F(2*5) = -1500;

% Assemble global K
for e=1:size(EL,1)
    i = EL(e,1); j = EL(e,2);
    xi=XY(i,1); yi=XY(i,2); xj=XY(j,1); yj=XY(j,2);
    L = hypot(xj-xi,yj-yi);  c=(xj-xi)/L;  s=(yj-yi)/L;
    ke = (E*A/L) * [ c*c  c*s -c*c -c*s;
                 c*s  s*s -c*s -s*s;
                -c*c -c*s  c*c  c*s;
                -c*s -s*s  c*s  s*s ];
    dof = [2*i-1 2*i 2*j-1 2*j];
    K(dof,dof) = K(dof,dof) + ke;
end

% Supports: left pin (node1: Ux=Uy=0), right roller (node6: Uy=0)
fix = [1 2 2*6]; free = setdiff(1:ndof,fix);

% Check conditioning (helps catch mechanisms)
r = rank(K(free,free));  fprintf('rank(Kff) = %d of %d\n', r, length(free));

% Solve
u = zeros(ndof,1); u(free) = K(free,free)\F(free);
R = K*u - F;

% Post-process
UY = u(2:2:end); [maxDef, iMax] = max(abs(UY));
fprintf('Reactions: Ay=%.3f kN, By=%.3f kN, Ax=%.3f kN\n', R(2)/1e3, R(2*6)/1e3, R(1)/1e3);
fprintf('Max |v| = %.6f m at node %d\n', maxDef, iMax);

% Member axial forces
for e=1:size(EL,1)
    i=EL(e,1); j=EL(e,2);
    xi=XY(i,1); yi=XY(i,2); xj=XY(j,1); yj=XY(j,2);
    L=hypot(xj-xi,yj-yi); c=(xj-xi)/L; s=(yj-yi)/L;
    dof=[2*i-1 2*i 2*j-1 2*j];
    N = (E*A/L)*[-c -s c s]*u(dof);   % +tension
    fprintf('e%2d (%d-%d): %8.3f kN  %s\n',e,i,j,N/1e3, tern(N>=0,'T','C'));
end
function z=tern(c,a,b), z=a; if ~c, z=b; end, end
