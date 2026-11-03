% SPDX-FileCopyrightText: 2026 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/casos-opti/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

classdef (Abstract) NonlinearSDPSolver < casos.package.solvers.SolverCallback
% Base class for nonlinear SDP solvers.
%
% The nonlinear semidefinite problem has the form
%
%   min f(x)
%   st. g(x) in Kc, x in Kx,
%
% with Lagrange multipliers satisfying
%
%   f'(x) + g'(x)*lam_g + lam_x = 0
%   lam_g in -Kc*, lam_x in -Kx*
%
% where Kc and Kx are cones composed of
%   - box constraints [lb ub] (lin)
%   - cone of PSD matrices (sdp)
%
% and Kc* and Kx* are dual cones of Kc and Kx, respectively.

properties (GetAccess=protected, SetAccess=private)
    args_in = struct;
    names_out = {'x' 'f' 'g' 'lam_x' 'lam_g' 'lam_p'};
end

properties (Access=protected)
    status = casos.package.UnifiedReturnStatus.SOLVER_RET_UNKNOWN;
    nlsdpsol_info = struct;
end

properties (Constant, Access=protected)
    nlsdpsol_options = [casos.package.solvers.SolverCommon.solver_options
    ];

    nlsdpsol_cones = casos.package.Cones([
        casos.package.Cones.LIN
        casos.package.Cones.PSD
    ]);
end

properties (Abstract, Access=protected)
    fhan;
    ghan;
end

methods (Abstract, Access=protected)
    buildproblem(obj,sdp);
end

methods (Static)
    function options = get_options
        % Return static options.
        options = casos.package.solvers.NonlinearSDPSolver.nlsdpsol_options;
    end

    function cones = get_cones
        % Return supported cones.
        cones = casos.package.solvers.NonlinearSDPSolver.nlsdpsol_cones;
    end
end

methods
    function obj = NonlinearSDPSolver(name,sdp,varargin)
        % Construct nonlinear SDP solver.
        obj@casos.package.solvers.SolverCallback(varargin{:});

        % number of decision variables
        n = length(sdp.x);
        % number of constraints
        m = length(sdp.g);

        % default options
        if ~isfield(obj.opts,'Kx'), obj.opts.Kx = struct('lin',n); end
        if ~isfield(obj.opts,'Kc'), obj.opts.Kc = struct('lin',m); end

        % check cone dimensions
        assert(get_length(obj.get_cones,obj.opts.Kx) == n, 'Dimension of Kx must equal to number of variables (%d).', n)
        assert(get_length(obj.get_cones,obj.opts.Kc) == m, 'Dimension of Kc must equal to number of constraints (%d).', m)

        % dimensions of linear variables and constraints
        Nl = get_dimension(obj.get_cones,obj.opts.Kx,'lin');
        Ml = get_dimension(obj.get_cones,obj.opts.Kc,'lin');

        % parameter
        if ~isfield(sdp,'p')
            sdp.p = [];
        end
        
        % symbolic inputs
        obj.args_in.x0 = casadi.MX.sym('x0',n);
        obj.args_in.p  = casadi.MX.sym('p',length(sdp.p));
        obj.args_in.lbx = casadi.MX.sym('lbx',Nl);
        obj.args_in.ubx = casadi.MX.sym('ubx',Nl);
        obj.args_in.cbx = casadi.MX.sym('cbx',n - Nl);
        obj.args_in.lbg = casadi.MX.sym('lbg',Ml);
        obj.args_in.ubg = casadi.MX.sym('ubg',Ml);
        obj.args_in.cbg = casadi.MX.sym('cbg',m - Ml);
        obj.args_in.lam_x0 = casadi.MX.sym('lam_x0',n);
        obj.args_in.lam_g0 = casadi.MX.sym('lam_g0',m);

        % nonlinear SDP interface info
        obj.nlsdpsol_info.numel_x = n;
        obj.nlsdpsol_info.numel_g = m;
        obj.nlsdpsol_info.Kx = obj.opts.Kx;
        obj.nlsdpsol_info.Kc = obj.opts.Kc;

        % build nonlinear semidefinite problem
        buildproblem(obj,sdp);

        % construct CasADi callback
        construct(obj,name);
    end

    function s = info(obj)
        % Return nonlinear SDP interface information.
        s = obj.nlsdpsol_info;
    end
end

end
