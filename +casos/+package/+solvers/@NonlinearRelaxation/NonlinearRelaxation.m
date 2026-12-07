% SPDX-FileCopyrightText: 2026 Institute of Flight Mechanics and Controls, University of Stuttgart
% SPDX-FileCopyrightText: Author(s): Torbjørn Cunis <tcunis@ifr.uni-stuttgart.de>
% SPDX-FileContributor: For a full list of contributors, see <https://github.com/ifr-ofc/casos>
%
% SPDX-License-Identifier: GPL-3.0-only

classdef NonlinearRelaxation < casos.package.solvers.SosoptCommon
% Solve nonlinear sum-of-squares problems by relaxation to (nonlinear) SDP.

properties (Access=private)
    sdpsolver;

    gram2sos;
    % sdp2gram;     not used yet

    % number of variables in lower triangle
    nnz_tril;
    % number of generators in image representation
    nnz_null;
end

properties (Constant,Access=protected)
    nlsossdp_options = [casos.package.solvers.SosoptCommon.sosopt_options
        {'sdpsol_options', 'Options to be passed to the nonlinear SDP solver.'
         'newton_solver', 'Solver used for the Newton simplification (defaults to the one used in sdpsol)'
         'gram_basis_reduction', 'Monomial reduction method.'
         'representation', 'Method of representation for the Gram decomposition: implicit (default) or explicit.'}
    ];
end

properties (SetAccess=private)
    class_name = 'NonlinearRelaxation';
end

methods (Static)
    function options = get_options
        % Return static options.
        options = casos.package.solvers.NonlinearRelaxation.nlsossdp_options;
    end
end

methods (Access=protected)
    % internal evaluation
    out = eval_on_basis(obj,in);
end

methods
    function obj = NonlinearRelaxation(name,solver,sos,varargin)
        obj@casos.package.solvers.SosoptCommon(name,sos,varargin{:});

        % default options
        if ~isfield(obj.opts,'sdpsol_options'), obj.opts.sdpsol_options = struct; end
        if ~isfield(obj.opts,'newton_solver'), obj.opts.newton_solver = []; end
        if ~isfield(obj.opts,'grambasis_reduction'), obj.opts.grambasis_reduction = 'none'; end
        if ~isfield(obj.opts,'representation'), obj.opts.representation = 'implicit'; end
        
        % pass options to sdpsol
        if ~isfield(obj.opts.sdpsol_options,'error_on_fail')
            obj.opts.sdpsol_options.error_on_fail = obj.opts.error_on_fail;
        end

        % states
        if ~isfield(sos,'x')
            % feasibility without decision variables
            sos.x = casos.PS;
        else
            sos.x = casos.PS(sos.x);
        end
        % parameter
        if ~isfield(sos,'p')
            % not parametrized
            sos.p = casos.PS;
        else
            sos.p = casos.PS(sos.p);
        end
        % objective
        if ~isfield(sos,'f')
            % feasibility without objective function
            sos.f = casos.PS(0);
        else
            sos.f = casos.PS(sos.f);
        end
        % constraints
        if ~isfield(sos,'g')
            % unconstrained optimization
            sos.g = casos.PS;
        else
            sos.g = casos.PS(sos.g);
        end

        % build SDP problem
        buildproblem(obj,solver,sos);
    end

    function s = get_stats(obj)
        % Return stats.
        s = obj.sdpsolver.stats;
    end

    function s = get_info(obj)
        % Return info.
        s = get_info@casos.package.solvers.SosoptCommon(obj);
        % add sdp solver info
        s.sdpsol = obj.sdpsolver.info;
    end
end

end
