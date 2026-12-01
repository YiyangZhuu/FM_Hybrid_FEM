% SOLVE_FIBER_MODES
% Assemble (or reuse) the hybrid system for one set of material parameters
% and solve for the modes with the chosen outer boundary condition.
%
%   [modes, bc, mesh, A, B] = solve_fiber_modes(mesh, dofs, setup, ...
%       boundaryCondition)
%   [modes, bc] = solve_fiber_modes(mesh, dofs, setup, boundaryCondition, A, B)
%
% setup fields: k0, epsilonR.core / .cladding / .air, materialDomain.core /
%   .cladding / .air, outerRadius, boundaryTolerance, numberOfModes.
% The returned mesh carries k0 and the element permittivities (needed by
% plot_utils). Pass the returned A and B back in to solve the same structure
% with another boundary condition without assembling again; they are only
% valid for the same k0 and permittivities.

function [modes, bc, mesh, A, B] = solve_fiber_modes(mesh, dofs, setup, ...
        boundaryCondition, A, B)
    mesh.k0 = setup.k0;
    mesh.relativePermittivity = nan(size(mesh.domains));
    mesh.relativePermittivity(mesh.domains == setup.materialDomain.core) = ...
        setup.epsilonR.core;
    mesh.relativePermittivity(mesh.domains == setup.materialDomain.cladding) = ...
        setup.epsilonR.cladding;
    mesh.relativePermittivity(mesh.domains == setup.materialDomain.air) = ...
        setup.epsilonR.air;

    bc = set_boundary_condition(boundaryCondition, mesh, dofs, ...
        setup.outerRadius, setup.boundaryTolerance);
    if nargin < 6
        [A, B] = assemble_hybrid_blocks(mesh, dofs);
    end

    freeDofIds = bc.freeGlobalIds;
    sigma = -(setup.k0 * sqrt(setup.epsilonR.cladding))^2;
    options.lossless = true;
    modes = solve_beta_modes(A(freeDofIds, freeDofIds), ...
        B(freeDofIds, freeDofIds), sigma, setup.numberOfModes, setup.k0, options);
end
