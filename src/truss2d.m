function [u, R, N, info] = truss2d(XY, EL, E, A, F, fixedDofs)
%TRUSS2D  Plane truss solver using 2-node bar elements (direct stiffness method).
%
%   [u, R, N, info] = truss2d(XY, EL, E, A, F, fixedDofs)
%
%   XY         node coordinates [x y] (nNode x 2)
%   EL         element connectivity [i j] (nElem x 2)
%   E, A       Young's modulus and area: scalars, or one value per element
%   F          global load vector (2*nNode x 1), DOF order [u1 v1 u2 v2 ...]
%   fixedDofs  list of restrained DOFs (e.g. [1 2 12] = u1, v1, v6)
%
%   u     nodal displacements (2*nNode x 1)
%   R     reactions (2*nNode x 1)
%   N     member axial forces (nElem x 1), + = tension
%   info  struct: rank and size of the reduced stiffness matrix
%
%   Element stiffness in global coordinates, c = cos(theta), s = sin(theta):
%       k_e = (EA/L) * [ c^2  cs  -c^2 -cs;
%                        cs   s^2 -cs  -s^2;
%                       -c^2 -cs   c^2  cs;
%                       -cs  -s^2  cs   s^2 ]

nNode = size(XY,1);  nElem = size(EL,1);  nDof = 2*nNode;
if isscalar(E), E = E*ones(nElem,1); end
if isscalar(A), A = A*ones(nElem,1); end

K = zeros(nDof);
for e = 1:nElem
    [L, c, s, dof] = geom(e);
    t  = [-c -s c s];
    ke = E(e)*A(e)/L * (t.' * t);  % same as the 4x4 matrix above
    K(dof,dof) = K(dof,dof) + ke;
end

free = setdiff(1:nDof, fixedDofs);
Kff  = K(free,free);
info.rank = rank(Kff);
info.nFree = numel(free);
if info.rank < info.nFree
    error('truss2d:mechanism', ...
        'Reduced stiffness matrix is singular (rank %d of %d): the truss is a mechanism or under-supported.', ...
        info.rank, info.nFree);
end

u = zeros(nDof,1);
u(free) = Kff \ F(free);
R = K*u - F;

N = zeros(nElem,1);
for e = 1:nElem
    [L, c, s, dof] = geom(e);
    N(e) = E(e)*A(e)/L * [-c -s c s] * u(dof);
end

    function [L, c, s, dof] = geom(e)
        i = EL(e,1);  j = EL(e,2);
        d = XY(j,:) - XY(i,:);
        L = hypot(d(1), d(2));
        c = d(1)/L;  s = d(2)/L;
        dof = [2*i-1 2*i 2*j-1 2*j];
    end
end
