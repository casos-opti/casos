% SPDX-FileCopyrightText: 2026 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/casos-opti/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

function argout = eval(obj,argin)
% Call PENLAB interface.

penm = obj.penm;

% copy user-defined parameters (debug)
fn = fieldnames(obj.opts.penlab_prob);
for i = 1:length(fn)
    penm.(fn{i}) = obj.opts.penlab_prob.(fn{i});
end

% initialize matrix variables
Y0k = cell(penm.NY,1);

% get problem data
prob = call(obj.fhan,argin);
[x0,Y0k{:},p,lbx,ubx,lbg,ubg] = prob{:};

% set PENLAB problem structure
penm.xinit = full(x0);
penm.Yinit = cellfun(@full, Y0k, 'UniformOutput', false);
penm.lbx = full(lbx);
penm.ubx = full(ubx);
penm.lbg = full(lbg);
penm.ubg = full(ubg);

% set user data
penm.userdata = obj.data;
penm.userdata.p = p;

% set callback functions
penm.objfun = @objfun;           % objective function handle
penm.confun = @confun;           % constraints function handle
penm.mconfun = @mconfun;         % matrix constraints function handle
penm.objgrad = @objgrad;         % objective gradient function handle
penm.congrad = @congrad;         % constraints gradient function handle
penm.mcongrad = @mcongrad;       % matrix constraints derivative function handle
penm.lagrhess = @lagrhess;       % Lagrangian hessian function handle
penm.mconlagrhess = @mconlagrhess;  % matrix constraint Lagrangian hessian function handle


% options to PENLAB
opts = obj.opts.penlab;

% c% disable verbosity by default
if ~isfield(opts, 'outlev'), opts.outlev = 0; end

% initialize PENLAB problem
problem = penlab(penm);
problem.opts = opts;   % Internally, PENLAB uses 'allopts' where it merges the default and user setting
flag = problem.solve;

% set solver message
obj.solver_stats.penlab_msg = problem.solvermsg{flag};
obj.solver_stats.penlab_outer_iterations = problem.outiter;
obj.solver_stats.penlab_inner_iterations = problem.initer;


statFields = fieldnames(problem);
for i = 1:numel(statFields)
    name = statFields{i};
    if startsWith(name, 'stats_')
        obj.solver_stats.(['penlab_' name]) = problem.(name);
    end
end

% check solver flag
switch (flag)
    case {1 2}
        % converged
        obj.status = casos.package.UnifiedReturnStatus.SOLVER_RET_SUCCESS;

    case {3 4}
        % primal/dual infeasible
        obj.status = casos.package.UnifiedReturnStatus.SOLVER_RET_INFEASIBLE;
        assert(~obj.opts.error_on_fail,'Problem is primal and/or dual infeasible or unbounded.')

    otherwise
        % not converged
        obj.status = casos.package.UnifiedReturnStatus.SOLVER_RET_LIMITED;
        assert(~obj.opts.error_on_fail,'Solver %s.',obj.solver_stats.penlab_msg)
end

% retrieve solution
sol.objx = problem.objx;
sol.x = problem.x;
if (problem.NY > 0), sol.Y = problem.Y; else, sol.Y = {}; end
sol.con = zeros(problem.Neq+problem.Nineq,1);
sol.A = arrayfun(@(k) mconfun(sol.x,sol.Y,k,problem.userdata), 1:problem.NA, 'UniformOutput', false);
sol.ux = zeros(problem.Nx,1);
sol.UY = cell(1,problem.NY); %TODO
sol.ucon = zeros(problem.Neq+problem.Nineq,1);
sol.UA = arrayfun(@(k) problem.Amlt(k).*problem.UA{k}, 1:problem.NA, 'UniformOutput', false);

% map solution
sol.con(problem.eqmap) = problem.eqx - problem.eqshift;
sol.con(problem.ineqmap) = problem.ineqmlt.*problem.ineqx - problem.ineqshift;
sol.ux(problem.xboxmap) = problem.uxbox;
sol.ucon(problem.eqmap) = problem.ueq;
sol.ucon(problem.ineqmap) = problem.uineq;

% parse solution
argout = call(obj.ghan,[{sol.objx sol.x} sol.Y {sol.con} sol.A {sol.ux} sol.UY {sol.ucon} sol.UA]);

end

function [f, userdata] = objfun(x,Y,userdata)
% Evaluate objective.

    if (userdata.NY == 0)
        Y = {}; 
    end %TODO

    f = full(userdata.objfun(x,Y{:},userdata.p));
end

function [df, userdata] = objgrad(x,Y,userdata)
% Evaluate gradient of objective.

    if (userdata.NY == 0)
        Y = {}; 
    end %TODO

    df = sparse(userdata.objgrad(x,Y{:},userdata.p));
end

function [g, userdata] = confun(x,Y,userdata)
% Evaluate constraints.

    if (userdata.NY == 0)
        Y = {}; 
    end %TODO

    g = full(userdata.confun(x,Y{:},userdata.p));
end

function [dg, userdata] = congrad(x,Y,userdata)
% Evaluate gradients of constraints.

    if (userdata.NY == 0)
        Y = {};
    end %TODO

    dg = sparse(userdata.congrad(x,Y{:},userdata.p));
end

function [ddL, userdata] = lagrhess(x,Y,v,userdata)
% Evaluate Hessian of the Lagrangian.

    if (userdata.NY == 0)
        Y = {};
    end %TODO

    ddL = full(userdata.lagrhess(x,Y{:},v,userdata.p));
end

function [Ak, userdata] = mconfun(x,Y,k,userdata)
% Evaluate k-th matrix constraint.

    if (userdata.NY == 0)
        Y = {};
    end %TODO

    Ak = sparse(userdata.mconfun{k}(x,Y{:},userdata.p));
end

function [dAki, userdata] = mcongrad(x,Y,k,i,userdata)
% Evaluate k-th constraint gradient w.r.t. i-th variable.

    if (userdata.NY == 0)
        Y = {};
    end %TODO

    dAki = sparse(userdata.mcongrad{i,k}(x,Y{:},userdata.p));
end

function [ddMCLk, userdata] = mconlagrhess(x,Y,k,Umlt,userdata)
% Evaluate Hessian of the k-th matrix constraint Lagrangian.

    if (userdata.NY == 0)
        Y = {};
    end %TODO

    ddMCLk = full(userdata.mconlagrhess{k}(x,Y{:},Umlt,userdata.p));
end
