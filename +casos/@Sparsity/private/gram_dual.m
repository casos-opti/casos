% SPDX-FileCopyrightText: 2026 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/ifr-ofc/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

function Md = gram_dual(Mp)
% Return the dual mapping Md for a given primal mapping Mp.
%
% The dual mapping is the right inverse of the adjoint of Mp. It maps from
% the space of symmetric matrices into the polynomial dual space.

[m,n] = size(Mp);

% enumerate elements
[ii,jj] = find(Mp);

% compute adjoint inverse
row_sums = sum(Mp,2);
% create mapping from nonzero elements of L to nonzero elements Luni
% scaled by the number of times each element is mapped in Mp
Md = sparse(ii,jj,row_sums(ii).\1,m,n);

end
