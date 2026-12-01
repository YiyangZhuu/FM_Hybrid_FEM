% SET_BOUNDARY_CONDITION
% Choose the boundary condition on the outer circular boundary and return
% the global DOF bookkeeping used by both the solver and the plot routines.
%
%   bc = set_boundary_condition(type, mesh, dofs, outerRadius, tolerance)
%
%   type = 'pec'  Perfect electric conductor (essential BC). The tangential
%                 E_t edge DOFs and the E_z node DOFs on the outer circle are
%                 removed from the system.
%   type = 'pmc'  Perfect magnetic conductor (natural BC). No DOF is removed;
%                 the full matrices are solved and the boundary condition is
%                 enforced weakly by the weak form itself.
%
% Returned fields (besides everything identify_pec_dofs returns):
%   bc.type               'pec' or 'pmc'
%   bc.constrainedGlobalIds  DOFs eliminated from the system
%   bc.freeGlobalIds      DOFs kept in the system; modes.vectors from the
%                         solver is indexed by these ids, so the plot code
%                         uses this field to scatter them back into the
%                         full [E_t; E_z] vector.
% The outer-boundary DOF lists (vectorEdgeIds, scalarNodeIds, ...) are always
% reported, also for PMC, where they are simply not constrained.

function bc = set_boundary_condition(type, mesh, dofs, outerRadius, tolerance)
    if ~(ischar(type) && isrow(type)) && ~(isstring(type) && isscalar(type))
        error('set_boundary_condition:InvalidType', ...
            'type must be a character vector or scalar string.');
    end
    type = lower(char(type));

    bc = identify_pec_dofs(mesh, dofs, outerRadius, tolerance);
    switch type
        case 'pec'
            % Keep the constrained / free split from identify_pec_dofs.
        case 'pmc'
            bc.constrainedGlobalIds = zeros(0, 1);
            bc.freeGlobalIds = (1:dofs.totalCount).';
        otherwise
            error('set_boundary_condition:UnknownType', ...
                'Unknown boundary condition "%s". Use ''pec'' or ''pmc''.', type);
    end
    bc.type = type;
end
