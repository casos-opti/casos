% SPDX-FileCopyrightText: 2026 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/casos-opti/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

classdef PenlabInterface < casos.package.solvers.NonlinearSDPSolver
% Interface for PENLAB nonlinear SDP solver.

properties (Access=protected)
    fhan;
    ghan;
    data;
    penm;

    solver_info  = struct;
    solver_stats = struct;
end

properties (Constant, Access=protected)
    penlab_options = [casos.package.solvers.NonlinearSDPSolver.nlsdpsol_options
        {'penlab', 'Options structure passed to PENLAB.'
         'penlab_prob', 'PENLAB problem structure fields for debug.'}
    ];
end

methods (Static)
    function options = get_options
        % Return static options.
        options = casos.package.solvers.PenlabInterface.penlab_options;
    end
end

methods (Access=protected)
    buildproblem(obj,sdp);
end

methods
    argout = eval(obj,argin);

    function obj = PenlabInterface(name,sdp,varargin)
        % Construct PENLAB interface.
        obj@casos.package.solvers.NonlinearSDPSolver(name,sdp,varargin{:});

        % default options
        if ~isfield(obj.opts,'penlab'), obj.opts.penlab = struct; end
        if ~isfield(obj.opts,'penlab_prob'), obj.opts.penlab_prob = struct; end
    end

    function s = stats(obj)
        % Return stats.
        s = obj.solver_stats;
        s = addfield(obj.status,s);
    end

    function s = info(obj)
        % Overwriting NonlinearSDPSolver.info
        s = info@casos.package.solvers.NonlinearSDPSolver(obj);
        s.penlab = obj.solver_info;
    end
end

end
