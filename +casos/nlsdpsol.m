% SPDX-FileCopyrightText: 2025 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis and Jan Olucak <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/ifr-ofc/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

function f = nlsdpsol(varargin)
% Interface for nonconvex semidefinite (SDP) solvers.

% try
    sol = casos.package.solvers.nlsdpsolInternal(varargin{:});
    
    f = casos.Function(sol);

% catch e
%     throwAsCaller(e)
% end

end
