% SPDX-FileCopyrightText: 2025 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis and Jan Olucak <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/ifr-ofc/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

function node = nlsdpsolInternal(name,solver,varargin)
% Internal interface for noncovex semidefinite problems.

switch (solver)
    case 'penlab'
        node = casos.package.solvers.PenlabInterface(name,varargin{:});
    otherwise
        error('No such nonlinear solver "%s".',solver)
end

end
