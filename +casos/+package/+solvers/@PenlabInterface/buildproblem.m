% SPDX-FileCopyrightText: 2026 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/casos-opti/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

function buildproblem(obj,sdp)
% Construct PENLAB problem description.
%
% PENLAB solves nonlinear semidefinite problems in the form
%
%   min f(x,Y)
%   st. lbg <= g(x,Y) <= ubg
%       lbA <= A(x,Y) <= ubA
%       lbA <= eig(A(x,Y)) <= ubA
%       lbx <= x <= ubx
%       lbY <= eig(Y) <= ubY
%       lbYx <= Y ubYx
%

import casos.package.solvers.ConicSolver

opts = obj.opts;

% dimensions of variable cones
Nx.lin = get_dimension(obj.get_cones,opts.Kx,'lin');
Nx.psd = get_dimension(obj.get_cones,opts.Kx,'psd');

% dimensions of constraint cones
Ng.lin = get_dimension(obj.get_cones,opts.Kc,'lin');
Ng.psd = get_dimension(obj.get_cones,opts.Kc,'psd');

% number of conic constraints
Ng_c = sum(Ng.psd.^2);

% matrix decision variables
Yk = cell(1,length(Nx.psd));
% separate decision variables
[x,Yk{:}] = separate(sdp.x,[Nx.lin; Nx.psd.^2]);

% matrix constraints
Ak = cell(size(Ng.psd));
% dual variables for matrix constraints
lam_Ak = cell(size(Ng.psd));

% separate constraints
[g,Ak{:}] = separate(sdp.g,[Ng.lin; Ng.psd.^2]);
% separate dual variables
% [lam_Ak{:}] = separate(casadi.MX.sym('lam_A',Ng_c),Ng.psd.^2);

% dual variables for element-wise constraints
lam_g = sdp.x.sym('lam_g',Ng.lin);

% Lagrangian w/o matrix constraints
lag_fg = sdp.f + sum(lam_g.*g);
% Lagrangian of matrix constraints
lag_Ak = cell(1,length(Ng.psd));

% label matrix constraints
Astr = cell(1,length(Ng.psd));
UAstr = cell(1,length(Ng.psd));

scale = 2;
% gradients of objective and constraints w.r.t. (x,Y)
df = ConicSolver.sdp_vec(gradient(sdp.f,sdp.x),[ones(1,Nx.lin) Nx.psd],scale,1);
dg = ConicSolver.sdp_vec(jacobian(g,sdp.x),[ones(1,Nx.lin) Nx.psd],scale,2)'; % note: transpose of Jacobian
dAk = cell(1,length(Ng.psd));
dAki = cell(Nx.lin+sum(Nx.psd.^2),length(Ng.psd));

% Hessian of Lagrangians w.r.t. (x,Y)
Hlag_fg = sdp_vec2(hessian(lag_fg,sdp.x),[ones(1,Nx.lin) Nx.psd],scale);
Hlag_Ak = cell(1,length(Ng.psd));

spYk = cell(1,length(Nx.psd));
%TODO: sparsity patterns of Y and projection of derivatives onto nonzeros
spAk = cell(1,length(Ng.psd));

% provide sparsity patterns to PENLAB
Yones = cell(1,length(Nx.psd));

% initial guesses for Y
Y0k = cell(1,length(Nx.psd));
% separate initial guess
[x0,Y0k{:}] = separate(obj.args_in.x0, [Nx.lin Nx.psd.^2]);

% labels matrix variables
Ystr = cell(1,length(Nx.psd));
UYstr = cell(1,length(Nx.psd));
% labels initial guesses
Y0str = cell(1,length(Nx.psd));

% parse PENLAB solution into (x,f,g,lam_x,lam_g,lam_p)
sol.objx = casadi.MX.sym('objx');
sol.x = casadi.MX.sym('x',Nx.lin);
sol.Yk = cell(1,length(Nx.psd)); %casadi.MX.sym('Y',sum(Nx.psd.^2));
sol.con = casadi.MX.sym('g',Ng.lin);
sol.Ak = cell(1,length(Ng.psd)); %casadi.MX.sym('A',sum(Ng.psd.^2));
sol.ux = casadi.MX.sym('ux',Nx.lin);
sol.UYk = cell(1,length(Nx.psd)); %casadi.MX.sym('UY',sum(Nx.psd.^2));
sol.ucon = casadi.MX.sym('ucon',Ng.lin);
sol.UAk = cell(1,length(Ng.psd)); %casadi.MX.sym('UA',sum(Ng.psd.^2));

% prepare solution data
sol_Yk = cell(1,length(Nx.psd));
sol_Ak = cell(1,length(Ng.psd));
sol_UYk = cell(1,length(Nx.psd));
sol_UAk = cell(1,length(Ng.psd));

% loop over matrix variables
for kk = 1:length(Nx.psd)
    % reshape variables
    Yk{kk} = reshape(Yk{kk},[Nx.psd(kk) Nx.psd(kk)]);

    % sparsity pattern
    spYk{kk} = sparsity(Yk{kk});
    % provide pattern to PENLAB
    Yones{kk} = sparse(casadi.DM(spYk{kk}));

    % reshape initial guess
    Y0k{kk} = reshape(Y0k{kk},spYk{kk});
    
    % label matrix variables
    Ystr{kk} = sprintf('Y_%g',kk);
    UYstr{kk} = sprintf('UY_%g',kk);
    % label initial guess
    Y0str{kk} = sprintf('Y0_%g',kk);

    % parse primal + dual solution
    sol.Yk{kk} = casadi.MX.sym(Ystr{kk},size(Yk{kk}));
    sol.UYk{kk} = casadi.MX.sym(UYstr{kk},size(Yk{kk}));
    % vectorize solution data
    sol_Yk{kk} = vec(sol.Yk{kk});
    sol_UYk{kk} = vec(sol.UYk{kk});
end

% data for callback functions
data.objfun = casadi.Function('objfun',[{x} Yk {sdp.p}],{sdp.f},[{'x'} Ystr {'p'}],{'f'});
data.confun = casadi.Function('confun',[{x} Yk {sdp.p}],{g},[{'x'} Ystr {'p'}],{'g'});
data.mconfun = cell(1,length(Ng.psd));
data.objgrad = casadi.Function('objgrad',[{x} Yk {sdp.p}],{df},[{'x'} Ystr {'p'}],{'df'});
data.congrad = casadi.Function('congrad',[{x} Yk {sdp.p}],{dg},[{'x'} Ystr {'p'}],{'dg'});
data.mcongrad = cell(Nx.lin+sum(Nx.psd.^2),length(Ng.psd));
data.lagrhess = casadi.Function('lagrhess',[{x} Yk {lam_g sdp.p}],{Hlag_fg},[{'x'} Ystr {'lam_g' 'p'}],{'ddL'});
data.mconlagrhess = cell(1,length(Ng.psd));

% loop over matrix constraints
for kk = 1:length(Ng.psd)
    % reshape constraints
    Ak{kk} = reshape(Ak{kk},[Ng.psd(kk) Ng.psd(kk)]);

    % sparsity pattern
    spAk{kk} = sparsity(Ak{kk});

    % reshape multipliers
    lam_Ak{kk} = sdp.x.sym(sprintf('lam_A%g',kk), size(spAk{kk})); %reshape(lam_Ak{kk},size(spAk{kk}));

    % label matric constraint
    Astr{kk} = sprintf('A_%g',kk);
    UAstr{kk} = sprintf('UA_%g',kk);

    % gradient of matrix constraint (vectorized Y)
    dAk{kk} = ConicSolver.sdp_vec(jacobian(Ak{kk},sdp.x),[ones(1,Nx.lin) Nx.psd],1,2);

    % gradients w.r.t. single variables
    dAki(:,kk) = arrayfun(@(ii) reshape_or_empty(dAk{kk}(:,ii),spAk{kk}), 1:size(dAk{kk},2), 'UniformOutput', false);

    % Lagrangian of matrix constraints
    lag_Ak{kk} = trace(lam_Ak{kk}*Ak{kk});
    % Hessian of Lagrangian
    Hlag_Ak{kk} = sdp_vec2(hessian(lag_Ak{kk},sdp.x),[ones(1,Nx.lin) Nx.psd],1);

    % data for callback functions
    data.mconfun{kk} = casadi.Function('mcf',[{x} Yk {sdp.p}],Ak(kk),[{'x'} Ystr {'p'}],{'A'});
    data.mconlagrhess{kk} = casadi.Function('mclh',[{x} Yk lam_Ak(kk) {sdp.p}],Hlag_Ak(kk),[{'x'} Ystr {'lam_A' 'p'}],{'ddMCL'});

    % parse constraints + multipliers
    sol.Ak{kk} = casadi.MX.sym(Astr{kk},size(Ak{kk}));
    sol.UAk{kk} = casadi.MX.sym(UAstr{kk},size(Ak{kk}));
    % vectorize solution data
    sol_Ak{kk} = vec(sol.Ak{kk});
    sol_UAk{kk} = vec(sol.UAk{kk});
end

% data for callack function
data.mcongrad = cellfun(@(dA) casadi.Function('mcg',[{x} Yk {sdp.p}],{dA},[{'x'} Ystr {'p'}],{'dA'}), dAki, 'UniformOutput', false);

% build solution data
sol_x = vertcat(sol.x,sol_Yk{:});
sol_f = sol.objx;
sol_g = vertcat(sol.con,sol_Ak{:});
sol_lam_x = vertcat(sol.ux,sol_UYk{:});
sol_lam_g = vertcat(sol.ucon,sol_UAk{:});
sol_lam_p = NaN(size(sdp.p));

% options for Casadi functions
% NOTE: As per Casadi v3.6.5, functions' input and output names 
% must be mutually exclusive unless explicity permitted.
fopt = struct('allow_duplicate_io_names',true);

% return PENLAB problem data
obj.fhan = casadi.Function('f', ...
        struct2cell(obj.args_in), ...
        [{x0} Y0k {obj.args_in.p obj.args_in.lbx obj.args_in.ubx obj.args_in.lbg obj.args_in.ubg}], ...
        fieldnames(obj.args_in), ...
        [{'x0'} Y0str 'p' 'lbx' 'ubx' 'lbg' 'ubg'], fopt);

% return solution
obj.ghan = casadi.Function('g', ...
        [{sol.objx sol.x} sol.Yk {sol.con} sol.Ak {sol.ux} sol.UYk {sol.ucon} sol.UAk], ...
        {sol_x sol_f sol_g sol_lam_x sol_lam_g sol_lam_p}, ...
        [{'objx' 'x'} Ystr {'con'} Astr {'ux'} UYstr {'ucon'} UAstr], ...
        obj.names_out, fopt);

% sparsity patterns
% data.sparsity.A = spAk;

data.NY = length(Nx.psd);

% static PENLAB problem data
% penm.probname = [];
% penm.comment = [];
% penm.userdata = [];
% penm.opts = opts.penlab;
penm.Nx = Nx.lin;           % number of (ordinary) decision variables
penm.NY = length(Nx.psd);   % number of matrix variables
% penm.Y = cell(penm.NY,1);   % cell array of sparsity patterns
penm.Y = Yones;
% penm.lbx = [];              % lower bounds on x
% penm.ubx = [];              % upper bounds on x
% penm.lbxbar = [];           % lbx constraint treatment
% penm.ubxbar = [];           % ubx constraint treatment
penm.lbYx = cell(penm.NY,1); % element-wise lower bounds on Y
penm.ubYx = cell(penm.NY,1); % element-wise upper bounds on Y
penm.lbY = 0;               % lower bounds on Y (eigenvalues)
penm.ubY = Inf;             % upper bounds on Y (eigenvalues)
% penm.lbYbar = 1:penm.NY;           % lbY bound treatment
% penm.ubYbar = [];           % ubY bound treatment
% penm.xinit = [];
penm.Yinit = cell(penm.NY,1);   % initial guesses for matrix variables
penm.NgNLN = Ng.lin;        % number of nonlinear function constraints
penm.NgLIN = 0;             % number of linear function constraints
penm.NANLN = length(Ng.psd);    % number of nonlinear matrix constraints
penm.NALIN = 0;             % number of linear matrix constraints
penm.lbg = [];              % lower bounds on g
penm.ubg = [];              % upper bounds on g
penm.lbA = 0;               % lower bounds on A
penm.ubA = Inf;             % upper bounds on A
% penm.objfun = [];           % objective function handle
% penm.confun = [];           % constraints function handle
% penm.mconfun = [];          % matrix constraints function handle
% penm.objgrad = [];          % objective gradient function handle
% penm.congrad = [];          % constraints gradient function handle
% penm.mcongrad = [];         % matrix constraints derivative function handle
% penm.lagrhess = [];         % Lagrangian hessian function handle
% penm.mconlagrhess = [];     % matrix constraint Lagrangian hessian function handle

% store data
obj.penm = penm;
obj.data = data;

% fill info struct
obj.solver_info.numel_x = numel(x);
obj.solver_info.numel_g = numel(g);
obj.solver_info.nnz_Y = sum(cellfun(@nnz, Yk));
obj.solver_info.nnz_A = sum(cellfun(@nnz, Ak));

end

function D = reshape_or_empty(dAi,sp)
% Reshape derivative or return empty matrix.

    if (nnz(dAi) > 0)
        % reshape to sparsity
        D = reshape(dAi,size(sp));
    else
        % return empty matrix
        D = casadi.DM;
    end
end

function varargout = separate(A,varargin)
% Separate array into subarrays.

    varargout = mat2cell(A,varargin{:});
end

function V = sdp_vec2(M,Ks,scale)
% Apply vectorization twice.

    import casos.package.solvers.ConicSolver

    V = ConicSolver.sdp_vec(ConicSolver.sdp_vec(M,Ks,scale,2),Ks,scale,1);
end
