%% Physical and numerical parameters
k0 = 25;                      % Free-space wavenumber [1/m] between [18, 25]
epsilonR.core = 2.16;           % Core relative permittivity
%epsilonR.core = 2.1;            % Validation value
epsilonR.cladding = 2.1;        % Cladding relative permittivity
epsilonR.air = 1.0;             % Air relative permittivity

% Domain IDs are inferred from the supplied mesh geometry:
% domain 3 is central, 2 is the surrounding ring, and 1 is the outer region.
materialDomain.core = 3;
materialDomain.cladding = 2;
materialDomain.air = 1;

% Boundary condition on the outer circle: 'pec' or 'pmc'
%   'pec' : boundary E_t / E_z DOFs are removed from the system
%   'pmc' : nothing is removed (natural boundary condition)
boundaryCondition = 'pmc';

outerRadius = 0.5;              % Outer boundary radius in mesh coordinate units
boundaryTolerance = 1e-6;      % Mesh nodes are within 7e-8 of r = 0.5

% Desired number of modes
numberOfModes = 6;

%% Mesh loading and material assignment

projectDirectory = fileparts(mfilename('fullpath'));
addpath(projectDirectory);

meshDirectory = fullfile(projectDirectory, 'Mesh_Files');
mesh = load_fem_mesh(meshDirectory);
dofs = build_fem_dofs(mesh);

mesh.k0 = k0;
mesh.relativePermittivity = nan(size(mesh.domains));
mesh.relativePermittivity(mesh.domains == materialDomain.core) = epsilonR.core;
mesh.relativePermittivity(mesh.domains == materialDomain.cladding) = epsilonR.cladding;
mesh.relativePermittivity(mesh.domains == materialDomain.air) = epsilonR.air;

%% Boundary-condition identification and application
% The outer circular boundary DOFs are always identified. For 'pec' they are
% eliminated from the assembled system; for 'pmc' all DOFs are kept.
bc = set_boundary_condition(boundaryCondition, mesh, dofs, ...
    outerRadius, boundaryTolerance);
freeDofIds = bc.freeGlobalIds;

fprintf('Mesh: %d nodes, %d triangles, %d edges.\n', ...
    size(mesh.nodes, 1), size(mesh.elements, 1), size(mesh.edgeNodes, 1));
fprintf('Outer boundary: %d transverse edge DOFs, %d longitudinal nodal DOFs.\n', ...
    numel(bc.vectorEdgeIds), numel(bc.scalarNodeIds));
fprintf('Boundary condition: %s (%d of %d DOFs eliminated).\n', ...
    upper(bc.type), numel(bc.constrainedGlobalIds), dofs.totalCount);

%% Matrix assembly
[A, B, blocks] = assemble_hybrid_blocks(mesh, dofs);

%% Generalized eigenvalue solver

% For PMC freeDofIds contains every DOF, so this is just A and B.
Afree = A(freeDofIds, freeDofIds);
Bfree = B(freeDofIds, freeDofIds);
sigma = -(k0 * sqrt(epsilonR.cladding))^2;
options.lossless = true;
% solve_beta_modes uses standard shift-invert on (A - sigma*B)\B, maps
% lambda = sigma + 1/nu, and checks each residual in the original pencil.
modes = solve_beta_modes(Afree, Bfree, sigma, numberOfModes, k0, options);

%% Mode post-processing and visualization
% plot_utils contains the combined plot_modes routine and the individual
% field-plot actions (|E_t|, |E_z|, Im(E_z), H_z, E_t arrows, S_z, |E|, power
% fractions). Modes are scaled to unit power; degenerate pairs are rotated to
% a canonical orientation. Optional fifth argument: struct with e.g.
% plotRadius or rotatePairs (see the header of plot_utils.m).
% The exact-solution comparison, core perturbation, PEC/PMC table and the
% dispersion plot are in run_fiber_studies.m.
plot_utils('plot_modes', mesh, dofs, bc, modes);
