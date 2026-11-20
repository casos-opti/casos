% SPDX-FileCopyrightText: 2024 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/ifr-ofc/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

function argout = eval_on_basis(obj,argin)
% Evaluate SDP relaxation to solve SOS problem.

% project arguments to obtain SDP inputs
% only linear coefficients are handled (p, lbx, ubx, lbg, ubg)
% TODO: handle SOS inputs
[x0,p,lbx,ubx,~,lbg,ubg] = argin{:};

% prepare arguments to SDP
args.x0 = casadi.DM([x0; ones(obj.nnz_tril,1)]); %TODO: initial guess?
args.p = casadi.DM(p);
args.lbx = casadi.DM([lbx; -inf(obj.nnz_tril,1)]);
args.ubx = casadi.DM([ubx; +inf(obj.nnz_tril,1)]);
args.lbg = casadi.DM([lbg; sparse(nnz(obj.sparsity_gs),1)]);
args.ubg = casadi.DM([ubg; sparse(nnz(obj.sparsity_gs),1)]);

% call SDP solver
sdpsol = call(obj.sdpsolver, args);

% retrieve SOS coordinates
sossol = call(obj.gram2sos,sdpsol);

% build polynomial solution
argout = {sossol.x sossol.f sossol.g sossol.lam_x sossol.lam_g};

end
