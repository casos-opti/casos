% SPDX-FileCopyrightText: 2023 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/ifr-ofc/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

function buildproblem(obj,solver,sos)
% Build SDP problem from SOS relaxation.

opts   = obj.opts;

% problem size
n = length(sos.x);
m = length(sos.g);

% get cone dimensions
% get cone dimensions for the decision variables 
Nl   = get_dimension(obj.get_cones,opts.Kx,'lin');
Ns   = get_dimension(obj.get_cones,opts.Kx,'sos');
Nds  = get_dimension(obj.get_cones,opts.Kx,'dsos');
Nsds = get_dimension(obj.get_cones,opts.Kx,'sdsos');

% get cone dimensions for the constraints
Ml   = get_dimension(obj.get_cones,opts.Kc,'lin');
Ms   = get_dimension(obj.get_cones,opts.Kc,'sos');
Mds  = get_dimension(obj.get_cones,opts.Kc,'dsos');
Msds = get_dimension(obj.get_cones,opts.Kc,'sdsos');

assert(n == (Nl + Ns + Nds + Nsds), 'Dimension of Kx must be equal to number of variables (%d).', n);
assert(m == (Ml + Ms + Mds + Msds), 'Dimension of Kc must be equal to number of constraints (%d).', m)

% select sum-of-squares variables and constraints
Is = [false(Nl,1); true(Ns,1); true(Nds,1); true(Nsds,1)];
Js = [false(Ml,1); true(Ms,1); true(Mds,1); true(Msds,1)];

% set options for Gram basis reduction
gram_opts.reduction = opts.grambasis_reduction;
gram_opts.solver    = opts.newton_solver;

% obtain Gram basis for decision variables
[Zvar_s,Ksdp_x_s,~,Mp_x,Md_x] = grambasis(sparsity(sos.x),Is);
% obtain Gram basis for sum-of-squares constraints
[Zcon_s,Ksdp_g_s,~,Mp_g,Md_g,reduction_info] = grambasis(sparsity(sos.g),Js,gram_opts);

% matrix decision variables for variables
Qvar_G = casadi.SX.sym('P',sum(Ksdp_x_s.^2),1);
% matrix decision variables for constraints
Qcon_G = casadi.SX.sym('Q',sum(Ksdp_g_s.^2),1);

% linear decision variables
[Qvar_l,Zvar_l] = poly2basis(sos.x,~Is); % TODO: internal
% linear constraints
Zcon_l = basis(sos.g,~Js);
% handle parameters
[Qpar,Zpar] = coordinates(sos.p);
% get cost function
[Qobj,Zobj] = coordinates(sos.f);

% get combined variables / constraints
[Qvar,Zvar] = coordinates(sos.x);
[Qcon,Zcon] = coordinates(sos.g,[Zcon_l; Zcon_s]);

% number of linear variables / constraints
nnz_lin_x = nnz(Zvar_l);
nnz_lin_g = nnz(Zcon_l);
% number of sum-of-squares variables / constraints
nnz_sos_x = nnz(Zvar_s);
nnz_sos_g = nnz(Zcon_s);
% number of Gram variables / constraints
nnz_gram_x = sum(Ksdp_x_s.^2);
nnz_gram_g = sum(Ksdp_g_s.^2);
% number of SDP variables
nnz_sdp_x = nnz_lin_x + nnz_gram_x;

assert(numel(Qvar) == (nnz_lin_x + nnz_sos_x), 'Sum-of-squares decision variables must be in Gram form.')

% matrix decision variables
Qvar_sdp = [Qvar_l; Qvar_G];

if (Nds + Nsds + Mds + Msds) > 0
    % create reordering map (for DSOS/SDSOS)
    permute_x = process_reorder(Qvar_G,Qcon_G,Ksdp_x_s,Ksdp_g_s,Qvar_l,Ns,Ms,Nds,Mds)';
else
    permute_x = speye(nnz_sdp_x + nnz_gram_g);
end

% replace sum-of-squares decision variables
% and pre-compute derivatives
% gradient and hessian of objective
if ~isfield(sos,'derivatives')
    % compute derivatives if not  pre-computed
    if (n > 0)
        % compute Hessian for optimization
        Hf = hessian(Qobj,Qvar);
    else
        % no Hessian for feasibility
        Hf = casadi.SX();
    end
    Df = jacobian(Qobj,Qvar);
    Dg = jacobian(Qcon,Qvar);
else
    % use pre-computed derivatives (undocumented)
    Hf = op2basis(sos.derivatives.Hf,Zvar,Zvar);
    Df = op2basis(sos.derivatives.Df,Zvar,Zobj);
    Dg = op2basis(sos.derivatives.Dg,Zvar,Zcon);
end

% create CasADi functions for objective and constraints
sosprob_f = casadi.Function('sos_f', {Qvar}, {Hf Df Qobj}, struct('allow_free', true));
sosprob_g = casadi.Function('sos_g', {Qvar}, {Dg Qcon}, struct('allow_free', true));

% map sum-of-squares decision variables to matrix variables
map_x = blkdiag(speye(nnz_lin_x), Mp_x);
Qvar_mapped = map_x*Qvar_sdp;

% evaluate functions
[sdp_Hf, sdp_Jf, sdp_f] = sosprob_f(Qvar_mapped);
[sdp_Jg, sdp_g] = sosprob_g(Qvar_mapped);

% map sum-of-squares constraints to matrix variables
map_g = blkdiag(sparse(nnz_lin_g,0), Mp_g);

% build SDP problem
sdp.x = permute_x'*[Qvar_sdp; Qcon_G];
sdp.f = sdp_f;
sdp.g = sdp_g - map_g*Qcon_G;
sdp.p = Qpar;

% store derivatives
sdp.derivatives.Hf = permute_x(1:nnz_sdp_x,:)'*map_x'*sdp_Hf*map_x*permute_x(1:(nnz_sdp_x),:);
sdp.derivatives.Jf = sdp_Jf*map_x*permute_x(1:nnz_sdp_x,:);
sdp.derivatives.Jg = sdp_Jg*map_x*permute_x(1:nnz_sdp_x,:)-map_g*permute_x(nnz_sdp_x+1:end,:);

% SDP options
sdpopt = opts.sdpsol_options;

% define the cones in the sdp level
sdpopt.Kx.lin = nnz_lin_x;

% split the matrices using mat2cell
cell_Kmat_x = mat2cell(Ksdp_x_s, [Ns Nds Nsds], 1);
cell_Kmat_g = mat2cell(Ksdp_g_s, [Ms Mds Msds], 1);

% split and assign to struct fields
if ~isempty(cell_Kmat_x{1}) || ~isempty(cell_Kmat_g{1})
    % PSD cones
    sdpopt.Kx.psd = [cell_Kmat_x{1}; cell_Kmat_g{1}];
end
if ~isempty(cell_Kmat_x{2}) || ~isempty(cell_Kmat_g{2})
    % DD cones
    sdpopt.Kx.dd  = [cell_Kmat_x{2}; cell_Kmat_g{2}];
end
if ~isempty(cell_Kmat_x{3}) || ~isempty(cell_Kmat_g{3})
    % SDD cones
    sdpopt.Kx.sdd = [cell_Kmat_x{3}; cell_Kmat_g{3}];
end

% number of linear cones in constraints
sdpopt.Kc = struct('lin', nnz_lin_g + nnz_sos_g);

% inverse permutation of Hessian for Cholesky decomposition
sdpopt.hessian_permute = map_x*permute_x(1:(nnz_sdp_x),:);

% initialize SDP solver
obj.sdpsolver = casos.package.solvers.SdpsolInternal('SDP',solver,sdp,sdpopt);

% store basis
obj.sparsity_x  = Zvar;
obj.sparsity_xl = Zvar_l;
obj.sparsity_xs = Zvar_s;
obj.sparsity_p  = Zpar;
obj.sparsity_f  = Zobj;
obj.sparsity_g  = Zcon;
obj.sparsity_gl = Zcon_l;
obj.sparsity_gs = Zcon_s;

% map SDP solution to SOS solution
% symbolic SDP solution
sdpsol.x = casadi.SX.sym('sol_x',size(sdp.x));
sdpsol.f = casadi.SX.sym('sol_f');
sdpsol.g = casadi.SX.sym('sol_g',size(sdp.g));
sdpsol.lam_x = casadi.SX.sym('sol_lam_x',size(sdp.x));
sdpsol.lam_g = casadi.SX.sym('sol_lam_g',size(sdp.g));
sdpsol.lam_p = casadi.SX.sym('sol_lam_p',size(sdp.p));

% constant maps from SDP variables (cone-ordered) to SOS coordinates
% NOTE: permute_x is the identity unless DSOS/SDSOS cones are present
map_sol_x  = blkdiag(speye(nnz_lin_x), Mp_x, sparse(0,nnz_gram_g))*permute_x;
map_sol_gs = blkdiag(sparse(0,nnz_lin_x+nnz_gram_x), Mp_g)*permute_x;
map_dual_x = blkdiag(speye(nnz_lin_x), Md_x, sparse(0,nnz_gram_g))*permute_x;

% coordinates of SOS solution
sossol.x = map_sol_x*sdpsol.x;
sossol.f = sdpsol.f;
sossol.g = [sdpsol.g(1:nnz_lin_g); map_sol_gs*sdpsol.x];
sossol.lam_x = map_dual_x*sdpsol.lam_x;

% multipliers of SDP equality constraints, ordered as Zcon = [Zcon_l; Zcon_s]
% (not recovered via Md_g, which loses duals of pruned monomials)
sossol.lam_g = sdpsol.lam_g;

% options for Casadi functions
% NOTE: As per Casadi v3.6.5, functions' input and output names 
% must be mutually exclusive unless explicity permitted.
fopt = struct('allow_duplicate_io_names',true);

% output function
obj.gram2sos = casadi.Function('L', ...
                struct2cell(sdpsol), ...
                struct2cell(sossol), ...
                fieldnames(sdpsol), ...
                fieldnames(sossol), ...
                fopt ...
);

% function to retrieve Gram solution with dimensions (currently unused)
% obj.sdp2gram = casadi.Function('G', ...
%     {sdp.x}, {Qvar_G Ksdp_x_s Qcon_G Ksdp_g_s}, ...
%     {'x_sol'}, {'Qx', 'Qx_dim' 'Qc', 'Qc_dim'});

% Fill info struct
obj.sosopt_info.gram = struct('Kx', Ksdp_x_s, 'Kc', Ksdp_g_s);

% set the reduction info structure
obj.sosopt_info.reduction = reduction_info;

end
