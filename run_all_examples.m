%RUN_ALL_EXAMPLES  Run every example and check results against reference values.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'src'));

% composite bar
Ea=10.4e6; Es=29e6; Aa=pi*1.125^2/4; As=pi*1.625^2/4;
[u,R] = bar1d([0 8 18 28], [Ea*Aa; Ea*Aa; Es*As], [0;18e3;14e3;0], [1 4]);
assert(abs(-R(1) - 11917.7) < 1, 'bar: R_A');
assert(abs(-R(4) - 20082.3) < 1, 'bar: R_D');
assert(abs(u(3) - 3.3390e-3) < 1e-6, 'bar: u_C');

% Pratt truss
XY=[0 0;.5 0;1 0;1.5 0;2 0;2.5 0;.5 .5;1 .5;1.5 .5;2 .5];
EL=[1 2;2 3;3 4;4 5;5 6;7 8;8 9;9 10;1 7;10 6;2 7;3 8;4 9;5 10;7 3;8 4;9 5;10 4];
F=zeros(20,1); F(2*[2 3 4 5])=-1500;
[u,R,N] = truss2d(XY,EL,13.1e9,16e-6,F,[1 2 12]);
assert(abs(R(2)-3000)<1e-6 && abs(R(12)-3000)<1e-6, 'truss: reactions');
assert(abs(max(abs(u(2:2:end))) - 0.0860) < 5e-4, 'truss: max deflection');
assert(abs(min(N)+4500)<1e-6 && abs(max(N)-4500)<1e-6, 'truss: member forces');

disp('All checks passed.');
