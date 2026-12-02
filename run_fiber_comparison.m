%% Additional studies for the report
% Runs the analyses for the report and creates their plots:
%   1. FEM against the exact characteristic equation (homogeneous rod)
%   2. effect of the core, FEM shift against first-order perturbation theory
%   3. PEC against PMC outer boundary for the six modes
%   4. power fractions in core, cladding and air
%   5. dispersion n_eff(k0) with the exact rod curves
% Run run_optical_fiber_modes.m for the field plots of the fiber itself.
% Step 5 assembles the system once per k0 value, so it takes a while.

%% Parameters
k0 = 25;                         % wavenumber of steps 1-4
epsilonCore.fiber = 2.16;        % core of the core/cladding fiber
epsilonCore.rod = 2.1;           % rod: core permittivity = cladding
epsilonCladding = 2.1;
epsilonAir = 1.0;
glassRadius = 0.19;              % outer radius of the glass (cladding)
k0Values = 10:1:30;              % dispersion sweep

setup.materialDomain.core = 3;
setup.materialDomain.cladding = 2;
setup.materialDomain.air = 1;
setup.outerRadius = 0.5;
setup.boundaryTolerance = 1e-6;
setup.numberOfModes = 6;
setup.epsilonR.cladding = epsilonCladding;
setup.epsilonR.air = epsilonAir;

%% Mesh
projectDirectory = fileparts(mfilename('fullpath'));
addpath(projectDirectory);
mesh = load_fem_mesh(fullfile(projectDirectory, 'Mesh_Files'));
dofs = build_fem_dofs(mesh);

%% Modes at k0 for fiber and rod, with PEC and PMC outer boundary
setup.k0 = k0;

setup.epsilonR.core = epsilonCore.fiber;
[fiberPec, bcPec, meshFiber, A, B] = solve_fiber_modes(mesh, dofs, setup, 'pec');
[fiberPmc, bcPmc] = solve_fiber_modes(meshFiber, dofs, setup, 'pmc', A, B);

setup.epsilonR.core = epsilonCore.rod;
[rodPec, ~, meshRod, A, B] = solve_fiber_modes(mesh, dofs, setup, 'pec');
[rodPmc, ~] = solve_fiber_modes(meshRod, dofs, setup, 'pmc', A, B);

%% 1. FEM against the exact rod characteristic equation
exactOptions.exact = struct('epsCore', epsilonCore.rod, ...
    'epsOuter', epsilonAir, 'radius', glassRadius);
plot_utils('plot_exact_comparison', meshRod, dofs, bcPec, rodPec, exactOptions);

%% 2. Effect of the core: perturbation theory against the FEM shift
perturbationOptions.perturbedModes = fiberPec;
perturbationOptions.deltaEpsilon = epsilonCore.fiber - epsilonCore.rod;
plot_utils('plot_perturbation', meshRod, dofs, bcPec, rodPec, perturbationOptions);

%% 3. PEC against PMC
fiberInfo = plot_utils('classify_modes', meshFiber, dofs, bcPec, fiberPec);
plot_utils('plot_boundary_table', struct( ...
    'labels', {fiberInfo.label}, 'neffPec', real(fiberPec.n_eff), ...
    'neffPmc', real(fiberPmc.n_eff), ...
    'fileTag', 'fiber', ...
    'title', sprintf('Fiber, k0 = %g: PEC versus PMC outer boundary', k0)));
rodInfo = plot_utils('classify_modes', meshRod, dofs, bcPec, rodPec);
plot_utils('plot_boundary_table', struct( ...
    'labels', {rodInfo.label}, 'neffPec', real(rodPec.n_eff), ...
    'neffPmc', real(rodPmc.n_eff), ...
    'fileTag', 'rod', ...
    'title', sprintf('Rod, k0 = %g: PEC versus PMC outer boundary', k0)));

%% 4. Power fractions
plot_utils('plot_power_fractions', meshFiber, dofs, bcPec, fiberPec, ...
    struct('label', sprintf('fiber (core %.4g)', epsilonCore.fiber), ...
    'fileTag', 'fiber'));
plot_utils('plot_power_fractions', meshRod, dofs, bcPec, rodPec, ...
    struct('label', sprintf('rod (core %.4g)', epsilonCore.rod), ...
    'fileTag', 'rod'));

%% 5. Dispersion
numberOfModes = setup.numberOfModes;
numberOfK = numel(k0Values);
neffPec = NaN(numberOfK, numberOfModes);
neffPmc = NaN(numberOfK, numberOfModes);
labels = repmat({'n/a'}, numberOfK, numberOfModes);
setup.epsilonR.core = epsilonCore.fiber;
for index = 1:numberOfK
    sweepSetup = setup;
    sweepSetup.k0 = k0Values(index);
    try
        [sweepPec, sweepBc, sweepMesh, A, B] = ...
            solve_fiber_modes(mesh, dofs, sweepSetup, 'pec');
        sweepPmc = solve_fiber_modes(sweepMesh, dofs, sweepSetup, 'pmc', A, B);
        sweepInfo = plot_utils('classify_modes', sweepMesh, dofs, sweepBc, sweepPec);
        neffPec(index, :) = real(sweepPec.n_eff).';
        neffPmc(index, :) = real(sweepPmc.n_eff).';
        labels(index, :) = sweepInfo.label.';
    catch problem
        warning('run_fiber_studies:SolveFailed', ...
            'k0 = %g skipped: %s', k0Values(index), problem.message);
    end
    fprintf('dispersion: k0 = %g done\n', k0Values(index));
end

kExact = linspace(min(k0Values), max(k0Values), 101);
exactModes = {'HE11', 'HE', 1; 'TE01', 'TE', 0; 'HE21', 'HE', 2; 'TM01', 'TM', 0};
exact.k0 = kExact;
for q = 1:size(exactModes, 1)
    exact.(exactModes{q, 1}) = arrayfun(@(value) exact_rod_neff(value, ...
        epsilonCore.rod, epsilonAir, glassRadius, ...
        exactModes{q, 2}, exactModes{q, 3}, 1), kExact);
end

% Cutoffs of the exact rod in terms of V = k0*a*sqrt(eps_core - eps_air).
cutoffV = [fzero(@(V) besselj(0, V), 2.4), ...
    fzero(@(V) (epsilonCore.rod / epsilonAir + 1) * besselj(1, V) ...
    - V * besselj(2, V), 2.76)];
dispersion.k0 = k0Values(:);
dispersion.neff = neffPec;
dispersion.neffPmc = neffPmc;
dispersion.labels = labels;
dispersion.exact = exact;
dispersion.fiberText = sprintf('core/cladding fiber (\\epsilon_{core} = %.4g, \\epsilon_{clad} = %.4g)', ...
    epsilonCore.fiber, epsilonCladding);
dispersion.rodText = sprintf('homogeneous rod (\\epsilon = %.4g, radius %.4g)', ...
    epsilonCore.rod, glassRadius);
dispersion.outerIndex = sqrt(epsilonAir);
dispersion.cutoffK0 = cutoffV / (glassRadius * sqrt(epsilonCore.rod - epsilonAir));
dispersion.cutoffLabels = {'TE_{01}, TM_{01} cutoff', 'HE_{21} cutoff'};
plot_utils('plot_dispersion', dispersion);
