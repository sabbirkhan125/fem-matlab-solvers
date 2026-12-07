function [u, R, N] = bar1d(x, EA, F, fixedNodes)
%BAR1D  Axial bar solver using 2-node bar elements (direct stiffness method).
%
%   [u, R, N] = bar1d(x, EA, F, fixedNodes)
%
%   x          node coordinates along the bar (n x 1), sorted
%   EA         axial rigidity of each element, E*A (n-1 x 1)
%   F          external nodal forces (n x 1), + in the +x direction
%   fixedNodes indices of nodes with u = 0
%
%   u  nodal displacements (n x 1)
%   R  support reactions (n x 1), nonzero only at fixed nodes
%   N  element axial forces (n-1 x 1), + = tension
%
%   Element stiffness:  k_e = (EA/L) * [1 -1; -1 1]
%   Global system:      K u = F, solved on the free DOFs only.

x  = x(:);  EA = EA(:);  F = F(:);
n  = numel(x);
if numel(EA) ~= n-1, error('bar1d:size', 'EA must have one value per element (n-1).'); end

K = zeros(n);
for e = 1:n-1
    L  = x(e+1) - x(e);
    ke = EA(e)/L * [1 -1; -1 1];
    K(e:e+1, e:e+1) = K(e:e+1, e:e+1) + ke;
end

free = setdiff(1:n, fixedNodes);
u = zeros(n,1);
u(free) = K(free,free) \ F(free);

R = K*u - F;                       % reactions (zero at free nodes)
N = EA .* diff(u) ./ diff(x);      % axial force in each element
end
