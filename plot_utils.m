function varargout = plot_utils(action, varargin)
%PLOT_UTILS Mode-field plots, mode classification and study plots.
%
%   Field plots (all take: mesh, dofs, bc, modes, [options]):
%     plot_utils('plot_modes', mesh, dofs, bc, modes) creates all field plots.
%     'plot_transverse_magnitude'    |E_t| per element 
%     'plot_longitudinal_magnitude'  |E_z| (blank panel for TE modes)
%     'plot_longitudinal_signed'     Im(E_z) = beta*u, diverging colormap
%     'plot_magnetic_longitudinal'   Im(eta0*H_z) ~ curl E_t (blank for TM)
%     'plot_transverse_vectors'      Re(E_t) arrows at the element centroids
%     'plot_power_density'           S_z per element + power fractions
%     'plot_total_magnitude'         |E|
%     'plot_power_fractions'         power in core / cladding / air (bars)
%     'plot_perturbation'            first-order core-shift prediction
%     'plot_exact_comparison'        FEM n_eff against the exact rod values
%     info = plot_utils('classify_modes', mesh, dofs, bc, modes) only
%     classifies the modes (names TE01, TM01, HE11, ...) without plotting.
%
%   Study plots (take one data struct, see plot_dispersion and
%   plot_boundary_table below):
%     'plot_dispersion', 'plot_boundary_table'
%
%   bc is the struct from set_boundary_condition (PEC or PMC); its
%   freeGlobalIds map modes.vectors back to the full [E_t; E_z] vector.
%
%   Conventions (they follow from the matrices in calculate_integral.m):
%     fields ~ exp(j(beta*z - omega*t)), E_z = j*beta*u with u the scalar
%     DOF, H_t = beta/(omega*mu0) * z x (E_t - grad_t u),
%     eta0*H_z = -j*curl_z(E_t)/k0.
%     S_z = beta/(2*omega*mu0) * Re(E_t . conj(E_t - grad_t u)).
%   Eigenvectors have an arbitrary complex factor. Each mode is made real,
%   scaled to unit power (integral of S_z over the cross-section = 1, with
%   eta0 = 1) and given a fixed sign. The orientation of degenerate pairs
%   (HE11, HE21, ...) is arbitrary in the solver; unless
%   options.rotatePairs = false each pair is rotated so that the first mode
%   has u ~ cos(nu*phi) and the second u ~ sin(nu*phi).
%
%   options (optional struct, all fields optional):
%     plotRadius      zoom radius of the field plots (default 0.3)
%     rotatePairs     rotate degenerate pairs (default true)
%     normalizePower  scale each mode to unit power (default true)
%     domainIds       struct core/cladding/air domain ids (default 3/2/1)
%     pairTolerance   relative n_eff gap to treat two hybrids as a pair
%                     (default 2e-3)
%     outerIndex      modes with n_eff below this are called non-guided
%                     (default: sqrt of the smallest permittivity in mesh)
%     classifyTE/classifyTM  thresholds on E_z/(E_z+H_z) energy ratio below
%                     which a mode is TE / above which it is TM (0.15/0.80)
%     saveFigures     save every figure as PNG and .fig (default true)
%     figureDirectory folder of the PNG files (default: plots next to this file)
%     fileTag         text added to the file names, e.g. 'fiber' or 'rod'
%     label           text added to the title of 'plot_power_fractions'
%     perturbedModes, deltaEpsilon   inputs of 'plot_perturbation'
%     exact           struct epsCore/epsOuter/radius for 'plot_exact_comparison'

    if ~(ischar(action) && isrow(action)) && ...
            ~(isstring(action) && isscalar(action))
        error('plot_utils:InvalidAction', ...
            'action must be a character vector or scalar string.');
    end
    action = lower(char(action));
    fieldActions = {'plot_modes', 'plot_transverse_magnitude', ...
        'plot_longitudinal_magnitude', 'plot_longitudinal_signed', ...
        'plot_magnetic_longitudinal', 'plot_transverse_vectors', ...
        'plot_power_density', 'plot_total_magnitude', ...
        'plot_power_fractions', 'plot_perturbation', ...
        'plot_exact_comparison', 'classify_modes'};
    studyActions = {'plot_dispersion', 'plot_boundary_table'};
    if ~any(strcmp(action, [fieldActions, studyActions]))
        error('plot_utils:UnknownAction', ...
            'Unknown plot action "%s".', action);
    end

    if any(strcmp(action, studyActions))
        switch action
            case 'plot_dispersion'
                plot_dispersion(varargin{:});
            case 'plot_boundary_table'
                plot_boundary_table(varargin{:});
        end
        return;
    end

    [mesh, dofs, bc, modes, options] = parse_plot_inputs(varargin);
    if isfield(bc, 'type')
        modes.boundaryCondition = upper(bc.type);
    else
        modes.boundaryCondition = 'PEC';
    end
    [fields, info] = reconstruct_mode_fields(mesh, dofs, bc, modes, options);
    if strcmp(action, 'classify_modes')
        varargout{1} = info;
        return;
    end
    interfaceEdges = find_material_interface_edges(mesh);

    switch action
        case 'plot_modes'
            plot_modes(mesh, fields, modes, info, interfaceEdges, options);
        case 'plot_transverse_magnitude'
            plot_transverse_magnitude(mesh, fields, modes, info, ...
                interfaceEdges, options);
        case 'plot_longitudinal_magnitude'
            plot_longitudinal_magnitude(mesh, fields, modes, info, ...
                interfaceEdges, options);
        case 'plot_longitudinal_signed'
            plot_longitudinal_signed(mesh, fields, modes, info, ...
                interfaceEdges, options);
        case 'plot_magnetic_longitudinal'
            plot_magnetic_longitudinal(mesh, fields, modes, info, ...
                interfaceEdges, options);
        case 'plot_transverse_vectors'
            plot_transverse_vectors(mesh, fields, modes, info, ...
                interfaceEdges, options);
        case 'plot_power_density'
            plot_power_density(mesh, fields, modes, info, ...
                interfaceEdges, options);
        case 'plot_total_magnitude'
            plot_total_magnitude(mesh, fields, modes, info, ...
                interfaceEdges, options);
        case 'plot_power_fractions'
            plot_power_fractions(fields, modes, info, options);
        case 'plot_perturbation'
            plot_perturbation(mesh, fields, modes, info, options);
        case 'plot_exact_comparison'
            plot_exact_comparison(fields, modes, info, options);
    end
end

%% ------------------------------------------------------------------
%  Input handling
%  ------------------------------------------------------------------

function [mesh, dofs, bc, modes, options] = parse_plot_inputs(inputs)
    if numel(inputs) < 4 || numel(inputs) > 5
        error('plot_utils:InvalidInputs', ...
            'Provide mesh, dofs, bc, modes and optionally options.');
    end
    mesh = inputs{1};
    dofs = inputs{2};
    bc = inputs{3};
    modes = inputs{4};
    userOptions = struct();
    if numel(inputs) == 5
        userOptions = inputs{5};
        if ~isstruct(userOptions)
            error('plot_utils:InvalidOptions', 'options must be a struct.');
        end
    end
    validate_plot_inputs(mesh, dofs, bc, modes);
    options = set_default_options(userOptions, mesh);
end

function validate_plot_inputs(mesh, dofs, bc, modes)
    if ~isstruct(mesh) || ~all(isfield(mesh, ...
            {'nodes', 'elements', 'domains', 'edgeNodes', ...
             'elementEdges', 'elementArea', ...
             'elementJacobianInverseTranspose', ...
             'elementJacobianDeterminant'})) || ...
            ~isstruct(dofs) || ~all(isfield(dofs, ...
            {'totalCount', 'vectorRange', 'scalarRange', ...
             'vectorElementIds', 'vectorElementSigns'})) || ...
            ~isstruct(bc) || ~isfield(bc, 'freeGlobalIds') || ...
            ~isstruct(modes) || ~all(isfield(modes, ...
            {'vectors', 'n_eff', 'beta'}))
        error('plot_utils:InvalidInputs', ...
            ['Expected mesh, DOF, boundary-condition, and mode data ', ...
            'from the FEM workflow.']);
    end
    if size(modes.vectors, 1) ~= numel(bc.freeGlobalIds) || ...
            size(modes.vectors, 2) < 1 || ...
            size(modes.vectors, 2) ~= numel(modes.n_eff) || ...
            numel(dofs.vectorRange) ~= size(mesh.edgeNodes, 1) || ...
            numel(dofs.scalarRange) ~= size(mesh.nodes, 1) || ...
            size(dofs.vectorElementIds, 1) ~= size(mesh.elements, 1)
        error('plot_utils:InconsistentInputs', ...
            'The mode vectors and mesh DOF mappings have inconsistent sizes.');
    end
end

function options = set_default_options(options, mesh)
    defaults.plotRadius = 0.3;
    defaults.rotatePairs = true;
    defaults.normalizePower = true;
    defaults.domainIds = struct('core', 3, 'cladding', 2, 'air', 1);
    defaults.pairTolerance = 2e-3;
    defaults.classifyTE = 0.15;
    defaults.classifyTM = 0.80;
    defaults.saveFigures = true;
    defaults.figureDirectory = fullfile(fileparts(mfilename('fullpath')), 'plots');
    defaults.fileTag = '';
    if isfield(mesh, 'relativePermittivity') && ...
            any(isfinite(mesh.relativePermittivity(:)))
        defaults.outerIndex = sqrt(min(mesh.relativePermittivity(:)));
    else
        defaults.outerIndex = 1;
    end
    names = fieldnames(defaults);
    for k = 1:numel(names)
        name = names{k};
        if ~isfield(options, name) || isempty(options.(name))
            options.(name) = defaults.(name);
        end
    end
end

function k0 = get_k0(mesh, modes)
    if isfield(modes, 'k0')
        k0 = modes.k0;
    elseif isfield(mesh, 'k0')
        k0 = mesh.k0;
    else
        k0 = real(modes.beta(1)) / real(modes.n_eff(1));
    end
end

%% ------------------------------------------------------------------
%  Mesh helpers
%  ------------------------------------------------------------------

function interfaceEdges = find_material_interface_edges(mesh)
    % Edges that border two different material domains.
    numberOfEdges = size(mesh.edgeNodes, 1);
    edgeIds = mesh.elementEdges(:);
    elementDomains = repmat(mesh.domains(:), 3, 1);
    lowest = accumarray(edgeIds, elementDomains, [numberOfEdges, 1], @min);
    highest = accumarray(edgeIds, elementDomains, [numberOfEdges, 1], @max);
    interfaceEdges = mesh.edgeNodes(lowest ~= highest, :);
end

function geometry = element_geometry(mesh)
    % Centroid values of the edge basis (x/y components), its curl and the
    % nodal-basis gradients, for all elements at once. They are the same
    % functions that fem_basis evaluates, using that the centroid is the
    % mean of the symmetric quadrature points.
    numberOfElements = size(mesh.elements, 1);
    inverseTranspose = mesh.elementJacobianInverseTranspose;
    determinant = mesh.elementJacobianDeterminant(:);
    referenceGradients = [-1, -1; 1, 0; 0, 1];
    edgePairs = [1, 2; 2, 3; 3, 1];
    referenceBasis = zeros(2, 3);
    referenceCurl = zeros(1, 3);
    for edge = 1:3
        first = edgePairs(edge, 1);
        second = edgePairs(edge, 2);
        referenceBasis(:, edge) = ...
            (referenceGradients(second, :) - referenceGradients(first, :)).' / 3;
        referenceCurl(edge) = 2 * ( ...
            referenceGradients(first, 1) * referenceGradients(second, 2) - ...
            referenceGradients(first, 2) * referenceGradients(second, 1));
    end
    j11 = reshape(inverseTranspose(1, 1, :), numberOfElements, 1);
    j12 = reshape(inverseTranspose(1, 2, :), numberOfElements, 1);
    j21 = reshape(inverseTranspose(2, 1, :), numberOfElements, 1);
    j22 = reshape(inverseTranspose(2, 2, :), numberOfElements, 1);
    nodalGradients = referenceGradients.';
    geometry.basisX = j11 * referenceBasis(1, :) + j12 * referenceBasis(2, :);
    geometry.basisY = j21 * referenceBasis(1, :) + j22 * referenceBasis(2, :);
    geometry.curl = (1 ./ determinant) * referenceCurl;
    geometry.gradientX = j11 * nodalGradients(1, :) + j12 * nodalGradients(2, :);
    geometry.gradientY = j21 * nodalGradients(1, :) + j22 * nodalGradients(2, :);
    geometry.centers = (mesh.nodes(mesh.elements(:, 1), :) + ...
        mesh.nodes(mesh.elements(:, 2), :) + ...
        mesh.nodes(mesh.elements(:, 3), :)) / 3;
end

%% ------------------------------------------------------------------
%  Field reconstruction, classification, normalisation
%  ------------------------------------------------------------------

function s = evaluate_mode(mesh, dofs, geometry, x, k0, beta)
    % Fields of one mode on every element. Et is constant per element after
    % evaluation at the centroid, grad(u) and curl(Et) are constant on the
    % linear / lowest-order edge elements.
    coefficients = x(dofs.vectorElementIds) .* dofs.vectorElementSigns;
    nodalU = x(dofs.scalarRange(:));
    elementU = nodalU(mesh.elements);
    area = mesh.elementArea(:);

    s.Etx = sum(geometry.basisX .* coefficients, 2);
    s.Ety = sum(geometry.basisY .* coefficients, 2);
    s.curl = sum(geometry.curl .* coefficients, 2);
    s.gux = sum(geometry.gradientX .* elementU, 2);
    s.guy = sum(geometry.gradientY .* elementU, 2);
    s.elementU = elementU;
    s.flux = real(s.Etx .* conj(s.Etx - s.gux) + ...
                  s.Ety .* conj(s.Ety - s.guy));
    s.Sz = beta / (2 * k0) * s.flux;
    s.power = sum(s.Sz .* area);
    % Exact integral of |u|^2 over each linear element.
    s.u2 = area / 12 .* (sum(abs(elementU).^2, 2) + abs(sum(elementU, 2)).^2);
    s.Et2 = (abs(s.Etx).^2 + abs(s.Ety).^2) .* area;
    s.E2 = s.Et2 + beta^2 * s.u2;
    s.EtNorm = sqrt(sum(s.Et2));
    s.EzNorm = beta * sqrt(sum(s.u2));
    s.HzNorm = sqrt(sum(abs(s.curl / k0).^2 .* area));
end

function [fields, info] = reconstruct_mode_fields(mesh, dofs, bc, modes, options)
    numberOfModes = size(modes.vectors, 2);
    numberOfNodes = size(mesh.nodes, 1);
    numberOfElements = size(mesh.elements, 1);
    k0 = get_k0(mesh, modes);
    beta = real(modes.beta(:));
    neff = real(modes.n_eff(:));
    geometry = element_geometry(mesh);
    area = mesh.elementArea(:);

    vectors = zeros(dofs.totalCount, numberOfModes);
    vectors(bc.freeGlobalIds, :) = modes.vectors;
    for mode = 1:numberOfModes
        x = vectors(:, mode);
        % Remove the arbitrary complex factor: choose the phase that makes
        % the vector as real as possible.
        x = x * exp(-0.5i * angle(x.' * x));
        if norm(imag(x)) <= 1e-6 * norm(x)
            x = real(x);
        end
        vectors(:, mode) = x;
    end

    % First pass (scale is irrelevant): TE / TM / hybrid classification.
    energyRatio = zeros(numberOfModes, 1);
    for mode = 1:numberOfModes
        s = evaluate_mode(mesh, dofs, geometry, vectors(:, mode), k0, beta(mode));
        energyRatio(mode) = s.EzNorm / max(s.EzNorm + s.HzNorm, eps);
    end
    kind = repmat({'HY'}, numberOfModes, 1);
    kind(energyRatio < options.classifyTE) = {'TE'};
    kind(energyRatio > options.classifyTM) = {'TM'};
    guided = neff > options.outerIndex;

    % Group hybrid modes into degenerate pairs (neighbouring n_eff).
    hybrid = find(strcmp(kind, 'HY'));
    groups = {};
    groupOf = zeros(numberOfModes, 1);
    h = 1;
    while h <= numel(hybrid)
        first = hybrid(h);
        if h < numel(hybrid) && abs(neff(hybrid(h + 1)) - neff(first)) < ...
                options.pairTolerance * neff(first)
            groups{end + 1} = [first, hybrid(h + 1)]; %#ok<AGROW>
            h = h + 2;
        else
            groups{end + 1} = first; %#ok<AGROW>
            h = h + 1;
        end
        groupOf(groups{end}) = numel(groups);
    end

    % Azimuthal order of every hybrid group from the angular harmonics of u.
    nodeAngle = atan2(mesh.nodes(:, 2), mesh.nodes(:, 1));
    nodeWeight = accumarray(mesh.elements(:), ...
        repmat(area / 3, 3, 1), [numberOfNodes, 1]);
    scalarRange = dofs.scalarRange(:);
    azimuthalOrder = zeros(numberOfModes, 1);
    for g = 1:numel(groups)
        members = groups{g};
        harmonicEnergy = zeros(1, 4);
        for member = members
            u = real(vectors(scalarRange, member));
            for harmonic = 1:4
                [c, sn] = harmonic_projection(nodeWeight, nodeAngle, u, harmonic);
                harmonicEnergy(harmonic) = harmonicEnergy(harmonic) + c^2 + sn^2;
            end
        end
        [~, nu] = max(harmonicEnergy);
        azimuthalOrder(members) = nu;
    end

    % Rotate each degenerate pair to a canonical orientation.
    rotated = false(numberOfModes, 1);
    if options.rotatePairs
        for g = 1:numel(groups)
            members = groups{g};
            if numel(members) ~= 2
                continue;
            end
            a = members(1);
            b = members(2);
            nu = azimuthalOrder(a);
            [ca, ~] = harmonic_projection(nodeWeight, nodeAngle, ...
                real(vectors(scalarRange, a)), nu);
            [cb, ~] = harmonic_projection(nodeWeight, nodeAngle, ...
                real(vectors(scalarRange, b)), nu);
            scale = hypot(ca, cb);
            if scale == 0
                continue;
            end
            xa = (ca * vectors(:, a) + cb * vectors(:, b)) / scale;
            xb = (-cb * vectors(:, a) + ca * vectors(:, b)) / scale;
            [~, sineB] = harmonic_projection(nodeWeight, nodeAngle, ...
                real(xb(scalarRange)), nu);
            if sineB < 0
                xb = -xb;
            end
            vectors(:, a) = xa;
            vectors(:, b) = xb;
            rotated([a, b]) = true;
        end
    end

    % Unit power and a fixed sign.
    for mode = 1:numberOfModes
        x = vectors(:, mode);
        s = evaluate_mode(mesh, dofs, geometry, x, k0, beta(mode));
        if options.normalizePower
            if s.power > 0
                x = x / sqrt(s.power);
            else
                warning('plot_utils:NonPositivePower', ...
                    'Mode %d has non-positive power; it is not normalized.', mode);
            end
        end
        if ~rotated(mode)
            if strcmp(kind{mode}, 'TE')
                reference = real(s.curl);
            else
                reference = real(x(scalarRange));
            end
            [~, index] = max(abs(reference));
            if reference(index) < 0
                x = -x;
            end
        end
        vectors(:, mode) = x;
    end

    % Names: TE0m / TM0m / HE<nu><m>. Hybrid modes are all called HE; EH
    % modes are not distinguished. Modes with n_eff below the outer index
    % are not guided in the physical sense (they are box modes).
    label = cell(numberOfModes, 1);
    name = cell(numberOfModes, 1);
    countTE = 0;
    countTM = 0;
    countHE = zeros(1, 9);
    for mode = 1:numberOfModes
        if ~isempty(label{mode})
            continue;
        end
        members = mode;
        if strcmp(kind{mode}, 'HY')
            members = groups{groupOf(mode)};
        end
        if ~guided(mode)
            labelText = 'box';
        elseif strcmp(kind{mode}, 'TE')
            countTE = countTE + 1;
            labelText = sprintf('TE0%d', countTE);
        elseif strcmp(kind{mode}, 'TM')
            countTM = countTM + 1;
            labelText = sprintf('TM0%d', countTM);
        else
            nu = min(azimuthalOrder(mode), 9);
            countHE(nu) = countHE(nu) + 1;
            labelText = sprintf('HE%d%d', nu, min(countHE(nu), 9));
        end
        for member = members
            label{member} = labelText;
            if strcmp(labelText, 'box')
                name{member} = 'non-guided';
            else
                name{member} = sprintf('%s_{%s}', labelText(1:2), labelText(3:4));
            end
        end
    end
    info.label = label;
    info.name = name;
    info.kind = kind;
    info.azimuthalOrder = azimuthalOrder;
    info.guided = guided;
    info.rotated = rotated;
    info.energyRatio = energyRatio;

    % Final per-mode data used by the plots.
    fields.ImEz = zeros(numberOfNodes, numberOfModes);
    fields.EzMagnitude = zeros(numberOfNodes, numberOfModes);
    fields.ImHz = zeros(numberOfElements, numberOfModes);
    fields.Etx = zeros(numberOfElements, numberOfModes);
    fields.Ety = zeros(numberOfElements, numberOfModes);
    fields.EtMagnitude = zeros(numberOfElements, numberOfModes);
    fields.EMagnitude = zeros(numberOfElements, numberOfModes);
    fields.Sz = zeros(numberOfElements, numberOfModes);
    fields.flux = zeros(numberOfElements, numberOfModes);
    fields.E2 = zeros(numberOfElements, numberOfModes);
    fields.power = zeros(numberOfModes, 1);
    fields.powerFraction = zeros(numberOfModes, 3);
    fields.k0 = k0;
    regions = [options.domainIds.core, options.domainIds.cladding, ...
        options.domainIds.air];
    for mode = 1:numberOfModes
        s = evaluate_mode(mesh, dofs, geometry, vectors(:, mode), k0, beta(mode));
        u = vectors(scalarRange, mode);
        fields.ImEz(:, mode) = beta(mode) * real(u);
        fields.EzMagnitude(:, mode) = beta(mode) * abs(u);
        % eta0*H_z = -j*curl(E_t)/k0, so its imaginary part is -Re(curl)/k0.
        fields.ImHz(:, mode) = -real(s.curl) / k0;
        fields.Etx(:, mode) = real(s.Etx);
        fields.Ety(:, mode) = real(s.Ety);
        fields.EtMagnitude(:, mode) = sqrt(abs(s.Etx).^2 + abs(s.Ety).^2);
        centerU = abs(mean(s.elementU, 2));
        fields.EMagnitude(:, mode) = sqrt(abs(s.Etx).^2 + abs(s.Ety).^2 + ...
            beta(mode)^2 * centerU.^2);
        fields.Sz(:, mode) = s.Sz;
        fields.flux(:, mode) = s.flux;
        fields.E2(:, mode) = s.E2;
        fields.power(mode) = s.power;
        for region = 1:3
            inRegion = mesh.domains(:) == regions(region);
            fields.powerFraction(mode, region) = ...
                sum(s.Sz(inRegion) .* area(inRegion)) / s.power;
        end
    end
end

function [cosine, sine] = harmonic_projection(weight, angles, values, harmonic)
    cosine = sum(weight .* values .* cos(harmonic * angles));
    sine = sum(weight .* values .* sin(harmonic * angles));
end

%% ------------------------------------------------------------------
%  Combined view and individual field plots
%  ------------------------------------------------------------------

function plot_modes(mesh, fields, modes, info, interfaceEdges, options)
%PLOT_MODES Create all field figures.
    plot_transverse_magnitude(mesh, fields, modes, info, interfaceEdges, options);
    plot_longitudinal_magnitude(mesh, fields, modes, info, interfaceEdges, options);
    plot_longitudinal_signed(mesh, fields, modes, info, interfaceEdges, options);
    plot_magnetic_longitudinal(mesh, fields, modes, info, interfaceEdges, options);
    plot_transverse_vectors(mesh, fields, modes, info, interfaceEdges, options);
    plot_power_density(mesh, fields, modes, info, interfaceEdges, options);
    plot_total_magnitude(mesh, fields, modes, info, interfaceEdges, options);
    plot_power_fractions(fields, modes, info, options);
end

function plot_transverse_magnitude(mesh, fields, modes, info, interfaceEdges, options)
%PLOT_TRANSVERSE_MAGNITUDE |E_t| per element. E_t is evaluated at the element
% centroids and not averaged to the nodes, so the jump of its normal
% component at the material interfaces stays visible.
    draw_mode_panels(mesh, fields.EtMagnitude, 'element', modes, info, ...
        'Transverse field magnitude (unit power)', '|E_t|', interfaceEdges, ...
        options, false, false(size(fields.EtMagnitude, 2), 1), '', {});
    save_figure(gcf, 'Et_magnitude', modes.boundaryCondition, options, [1300, 850]);
end

function plot_longitudinal_magnitude(mesh, fields, modes, info, interfaceEdges, options)
%PLOT_LONGITUDINAL_MAGNITUDE |E_z| (nodal). TE modes have E_z = 0, so the
% panel states that instead of showing numerical noise.
    isTE = strcmp(info.kind, 'TE');
    draw_mode_panels(mesh, fields.EzMagnitude, 'node', modes, info, ...
        'Longitudinal field magnitude (unit power)', '|E_z|', ...
        interfaceEdges, options, false, isTE, 'E_z \equiv 0 (TE mode)', {});
    save_figure(gcf, 'Ez_magnitude', modes.boundaryCondition, options, [1300, 850]);
end

function plot_longitudinal_signed(mesh, fields, modes, info, interfaceEdges, options)
%PLOT_LONGITUDINAL_SIGNED Im(E_z) = beta*u with a diverging colormap that
% is centred at zero. Re(E_z) vanishes identically for E_z = j*beta*u.
    isTE = strcmp(info.kind, 'TE');
    draw_mode_panels(mesh, fields.ImEz, 'node', modes, info, ...
        'Longitudinal field Im(E_z) = \beta u (unit power)', ...
        'Im(E_z)', interfaceEdges, options, true, isTE, ...
        'E_z \equiv 0 (TE mode)', {});
    save_figure(gcf, 'Ez', modes.boundaryCondition, options, [1300, 850]);
end

function plot_magnetic_longitudinal(mesh, fields, modes, info, interfaceEdges, options)
%PLOT_MAGNETIC_LONGITUDINAL Im(eta0*H_z) = -curl(E_t)/k0, constant per
% element. TM modes have H_z = 0.
    isTM = strcmp(info.kind, 'TM');
    draw_mode_panels(mesh, fields.ImHz, 'element', modes, info, ...
        'Longitudinal magnetic field (unit power)', ...
        'Im(\eta_0 H_z)', interfaceEdges, options, true, isTM, ...
        'H_z \equiv 0 (TM mode)', {});
    save_figure(gcf, 'Hz', modes.boundaryCondition, options, [1300, 850]);
end

function plot_power_density(mesh, fields, modes, info, interfaceEdges, options)
%PLOT_POWER_DENSITY S_z per element with the power fractions of the regions.
    numberOfModes = size(fields.Sz, 2);
    notes = cell(numberOfModes, 1);
    for mode = 1:numberOfModes
        notes{mode} = sprintf('core %.0f%% | clad %.0f%% | air %.0f%%', ...
            100 * fields.powerFraction(mode, :));
    end
    draw_mode_panels(mesh, fields.Sz, 'element', modes, info, ...
        'Axial power density S_z (unit power)', 'S_z', interfaceEdges, ...
        options, false, false(numberOfModes, 1), '', notes);
    save_figure(gcf, 'Sz', modes.boundaryCondition, options, [1300, 850]);
end

function plot_total_magnitude(mesh, fields, modes, info, interfaceEdges, options)
%PLOT_TOTAL_MAGNITUDE |E| per element.
    draw_mode_panels(mesh, fields.EMagnitude, 'element', modes, info, ...
        'Total electric-field magnitude (unit power)', '|E|', ...
        interfaceEdges, options, false, ...
        false(size(fields.EMagnitude, 2), 1), '', {});
    save_figure(gcf, 'E_magnitude', modes.boundaryCondition, options, [1300, 850]);
end

function plot_transverse_vectors(mesh, fields, modes, info, interfaceEdges, options)
%PLOT_TRANSVERSE_VECTORS Re(E_t) arrows at the element centroids on a light
% |E_t| background.
    numberOfModes = size(fields.Etx, 2);
    [numberOfRows, numberOfColumns] = tile_dimensions(numberOfModes);
    figure('Name', 'Transverse field vectors', 'NumberTitle', 'off');
    layout = tiledlayout(numberOfRows, numberOfColumns);
    layout.TileSpacing = 'compact';
    layout.Padding = 'compact';
    title(layout, sprintf('Real transverse electric-field vectors (%s)', ...
        modes.boundaryCondition));

    geometry = element_geometry(mesh);
    centers = geometry.centers;
    inside = hypot(centers(:, 1), centers(:, 2)) <= 1.02 * options.plotRadius;
    vertices = [mesh.nodes, -1e-3 * ones(size(mesh.nodes, 1), 1)];
    lightGray = 1 - 0.5 * repmat((0:255).' / 255, 1, 3);
    for mode = 1:numberOfModes
        ax = nexttile(layout);
        patch('Parent', ax, 'Faces', mesh.elements, 'Vertices', vertices, ...
            'FaceVertexCData', fields.EtMagnitude(:, mode), ...
            'FaceColor', 'flat', 'EdgeColor', 'none');
        colormap(ax, lightGray);
        hold(ax, 'on');
        quiver3(ax, centers(inside, 1), centers(inside, 2), ...
            zeros(nnz(inside), 1), fields.Etx(inside, mode), ...
            fields.Ety(inside, mode), zeros(nnz(inside), 1), 'k');
        hold(ax, 'off');
        finish_panel(ax, mesh, interfaceEdges, options, ...
            mode_title(mode, modes, info));
    end
    save_figure(gcf, 'Et_vectorfield', modes.boundaryCondition, options, [1300, 850]);
end

function plot_power_fractions(fields, modes, info, options)
%PLOT_POWER_FRACTIONS Share of the axial power in core, cladding and air.
% An optional options.label (e.g. 'fiber' or 'rod') is added to the title.
    numberOfModes = size(fields.powerFraction, 1);
    heading = 'Power fraction per region';
    if isfield(options, 'label') && ~isempty(options.label)
        heading = sprintf('%s, %s', heading, options.label);
    end
    figure('Name', heading, 'NumberTitle', 'off');
    bar(100 * fields.powerFraction, 'stacked');
    xticks(1:numberOfModes);
    tickLabels = cell(numberOfModes, 1);
    for mode = 1:numberOfModes
        tickLabels{mode} = sprintf('%d: %s', mode, info.name{mode});
    end
    xticklabels(tickLabels);
    ylabel('share of power  \int S_z dA  [%]');
    ylim([0 100]);
    legend({'core', 'cladding', 'air'}, 'Location', 'eastoutside');
    title(sprintf('%s (%s)', heading, modes.boundaryCondition));
    save_figure(gcf, 'power_fractions', modes.boundaryCondition, options, [900, 550]);

    fprintf('\n%s (%s boundary)\n', heading, modes.boundaryCondition);
    fprintf('%-4s %-10s %9s %8s %9s %8s\n', 'mode', 'name', 'n_eff', ...
        'core %', 'clad. %', 'air %');
    for mode = 1:numberOfModes
        fprintf('%-4d %-10s %9.5f %8.2f %9.2f %8.2f\n', mode, ...
            info.label{mode}, real(modes.n_eff(mode)), ...
            100 * fields.powerFraction(mode, :));
    end
end

%% ------------------------------------------------------------------
%  Analysis plots
%  ------------------------------------------------------------------

function plot_perturbation(mesh, fields, modes, info, options)
%PLOT_PERTURBATION First-order shift of n_eff when the core permittivity
% is raised by deltaEpsilon, evaluated with the fields of the unperturbed
% structure (modes, fields) and compared with the FEM shift:
%   dn = deltaEps/(2 n_eff) * int_core |E|^2 dA / int (|E_t|^2 - E_t.grad u) dA
% with |E|^2 = |E_t|^2 + beta^2 |u|^2. options.perturbedModes are the FEM
% modes of the perturbed structure, matched to the unperturbed ones by index.
    if ~isfield(options, 'perturbedModes') || ~isfield(options, 'deltaEpsilon')
        error('plot_utils:MissingOptions', ...
            ['plot_perturbation needs options.perturbedModes and ', ...
            'options.deltaEpsilon.']);
    end
    perturbed = options.perturbedModes;
    numberOfModes = size(fields.E2, 2);
    if numel(perturbed.n_eff) ~= numberOfModes
        error('plot_utils:InconsistentInputs', ...
            'Both mode sets must contain the same number of modes.');
    end
    area = mesh.elementArea(:);
    inCore = mesh.domains(:) == options.domainIds.core;
    neff = real(modes.n_eff(:));
    deltaFem = real(perturbed.n_eff(:)) - neff;
    numerator = sum(fields.E2(inCore, :), 1).';
    denominator = sum(fields.flux .* area, 1).';
    deltaPerturbation = options.deltaEpsilon ./ (2 * neff) .* ...
        numerator ./ denominator;

    figure('Name', 'Core perturbation', 'NumberTitle', 'off');
    bar([deltaFem, deltaPerturbation]);
    xticks(1:numberOfModes);
    tickLabels = cell(numberOfModes, 1);
    for mode = 1:numberOfModes
        tickLabels{mode} = sprintf('%d: %s', mode, info.name{mode});
    end
    xticklabels(tickLabels);
    ylabel('\Delta n_{eff}');
    legend({'FEM difference', 'first-order perturbation'}, ...
        'Location', 'northeastoutside');
    title(sprintf('Effect of the core, \\Delta\\epsilon_r = %.3g (%s)', ...
        options.deltaEpsilon, modes.boundaryCondition));
    save_figure(gcf, 'core_perturbation', modes.boundaryCondition, options, [900, 550]);

    fprintf('\nFirst-order core perturbation (%s boundary)\n', ...
        modes.boundaryCondition);
    fprintf('%-4s %-6s %10s %10s %12s %12s %9s\n', 'mode', 'name', ...
        'n_eff ref', 'n_eff pert', 'dn FEM', 'dn pert.', 'ratio');
    for mode = 1:numberOfModes
        fprintf('%-4d %-6s %10.5f %10.5f %12.6f %12.6f %9.3f\n', mode, ...
            info.label{mode}, neff(mode), real(perturbed.n_eff(mode)), ...
            deltaFem(mode), deltaPerturbation(mode), ...
            deltaPerturbation(mode) / deltaFem(mode));
    end
end

function plot_exact_comparison(fields, modes, info, options)
%PLOT_EXACT_COMPARISON FEM n_eff against the exact step-index rod values
% (exact_rod_neff). Meant for the homogeneous glass rod (core permittivity =
% cladding permittivity); options.exact holds epsCore, epsOuter and radius.
    if ~isfield(options, 'exact')
        error('plot_utils:MissingOptions', ...
            'plot_exact_comparison needs options.exact.');
    end
    exact = options.exact;
    numberOfModes = numel(modes.n_eff);
    k0 = fields.k0;
    femNeff = real(modes.n_eff(:));
    exactNeff = NaN(numberOfModes, 1);
    for mode = 1:numberOfModes
        label = info.label{mode};
        if strcmp(label, 'box')
            continue;
        end
        family = label(1:2);
        nu = str2double(label(3));
        order = str2double(label(4));
        if strcmp(family, 'HE') && order ~= 1
            continue;
        end
        exactNeff(mode) = exact_rod_neff(k0, exact.epsCore, exact.epsOuter, ...
            exact.radius, family, nu, order);
    end
    relativeError = 100 * (femNeff - exactNeff) ./ exactNeff;

    figure('Name', 'FEM versus exact', 'NumberTitle', 'off');
    bar(relativeError);
    xticks(1:numberOfModes);
    tickLabels = cell(numberOfModes, 1);
    for mode = 1:numberOfModes
        tickLabels{mode} = sprintf('%d: %s', mode, info.name{mode});
    end
    xticklabels(tickLabels);
    ylabel('(n_{eff}^{FEM} - n_{eff}^{exact}) / n_{eff}^{exact}  [%]');
    title(sprintf('FEM error against the exact rod solution, k_0 = %g (%s)', ...
        k0, modes.boundaryCondition));
    grid on;
    save_figure(gcf, 'exact_comparison', modes.boundaryCondition, options, [900, 550]);

    fprintf('\nFEM versus exact characteristic equation, k0 = %g (%s)\n', ...
        k0, modes.boundaryCondition);
    fprintf('%-4s %-6s %12s %12s %10s\n', 'mode', 'name', 'n_eff FEM', ...
        'n_eff exact', 'error %');
    for mode = 1:numberOfModes
        fprintf('%-4d %-6s %12.5f %12.5f %10.4f\n', mode, info.label{mode}, ...
            femNeff(mode), exactNeff(mode), relativeError(mode));
    end
end

%% ------------------------------------------------------------------
%  Study plots (one data struct each)
%  ------------------------------------------------------------------

function plot_dispersion(data)
%PLOT_DISPERSION n_eff(k0) of the FEM modes with the exact rod curves.
%   data.k0        [nk x 1] free-space wavenumbers
%   data.neff      [nk x nm] FEM n_eff (PEC), NaN where a solve failed
%   data.labels    {nk x nm} plain mode names ('HE11', 'TE01', 'box', ...)
%   data.neffPmc   (optional) [nk x nm] FEM n_eff with PMC boundary
%   data.exact     (optional) struct: k0 vector plus one vector per name
%                  (HE11, TE01, HE21, TM01) with the exact rod n_eff
%   data.cutoffK0, data.cutoffLabels  (optional) vertical cutoff markers
%   data.outerIndex (optional) light line n = n_outer (default 1)
%   data.fiberText, data.rodText (optional) short descriptions of the two
%                  structures, shown in the title (markers = fiber FEM,
%                  lines = exact rod)
    if ~isstruct(data) || ~all(isfield(data, {'k0', 'neff', 'labels'}))
        error('plot_utils:InvalidInputs', ...
            'data needs the fields k0, neff and labels.');
    end
    knownLabels = {'HE11', 'TE01', 'HE21', 'TM01'};
    colors = lines(7);
    if isfield(data, 'neffPmc')
        numberOfTiles = 2;
    else
        numberOfTiles = 1;
    end
    figure('Name', 'Dispersion', 'NumberTitle', 'off');
    layout = tiledlayout(numberOfTiles, 1);
    layout.TileSpacing = 'compact';
    layout.Padding = 'compact';
    ax = nexttile(layout);
    hold(ax, 'on');
    if isfield(data, 'exact')
        for q = 1:numel(knownLabels)
            label = knownLabels{q};
            if isfield(data.exact, label)
                plot(ax, data.exact.k0, data.exact.(label), '-', ...
                    'Color', colors(q, :), 'LineWidth', 1.2, ...
                    'DisplayName', ['exact rod ', label]);
            end
        end
    end
    [~, numberOfModes] = size(data.neff);
    kMatrix = repmat(data.k0(:), 1, numberOfModes);
    uniqueLabels = unique(data.labels(:)).';
    for q = 1:numel(uniqueLabels)
        label = uniqueLabels{q};
        mask = strcmp(data.labels, label) & isfinite(data.neff);
        if ~any(mask(:))
            continue;
        end
        index = find(strcmp(knownLabels, label));
        if isempty(index)
            color = [0.55 0.55 0.55];
            marker = 'x';
        else
            color = colors(index, :);
            marker = 'o';
        end
        plot(ax, kMatrix(mask), data.neff(mask), marker, ...
            'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 4, ...
            'LineStyle', 'none', 'DisplayName', ['FEM fiber ', label]);
    end
    if isfield(data, 'outerIndex')
        outerIndex = data.outerIndex;
    else
        outerIndex = 1;
    end
    xLimits = xlim(ax);
    yLimits = ylim(ax);
    plot(ax, xLimits, [outerIndex, outerIndex], 'k:', ...
        'HandleVisibility', 'off');
    if isfield(data, 'cutoffK0')
        for q = 1:numel(data.cutoffK0)
            plot(ax, data.cutoffK0(q) * [1, 1], yLimits, '--', ...
                'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
            if isfield(data, 'cutoffLabels')
                text(ax, data.cutoffK0(q), yLimits(1), ...
                    [' ', data.cutoffLabels{q}], 'Rotation', 90, ...
                    'VerticalAlignment', 'bottom', 'FontSize', 8);
            end
        end
    end
    xlim(ax, xLimits);
    ylim(ax, yLimits);
    hold(ax, 'off');
    grid(ax, 'on');
    xlabel(ax, 'k_0');
    ylabel(ax, 'n_{eff}');
    fiberText = 'core/cladding fiber';
    rodText = 'homogeneous glass rod';
    if isfield(data, 'fiberText') && ~isempty(data.fiberText)
        fiberText = data.fiberText;
    end
    if isfield(data, 'rodText') && ~isempty(data.rodText)
        rodText = data.rodText;
    end
    title(ax, {'Effective index versus k_0 (PEC outer boundary)', ...
        ['markers: FEM, ', fiberText], ...
        ['lines: exact solution, ', rodText]});
    legend(ax, 'Location', 'eastoutside');

    if isfield(data, 'neffPmc')
        ax2 = nexttile(layout);
        difference = max(abs(data.neff - data.neffPmc), [], 2);
        semilogy(ax2, data.k0, max(difference, 1e-16), 'o-');
        grid(ax2, 'on');
        xlabel(ax2, 'k_0');
        ylabel(ax2, 'max |n_{eff}^{PEC} - n_{eff}^{PMC}|');
        title(ax2, 'Influence of the outer boundary condition');
    end
    save_figure(gcf, 'dispersion', '', set_default_options(data, struct()), [900, 750]);
end

function plot_boundary_table(data)
%PLOT_BOUNDARY_TABLE Table of n_eff for PEC and PMC outer boundaries.
%   data.labels   {nm x 1} plain mode names
%   data.neffPec, data.neffPmc   [nm x 1]
%   data.title    (optional) heading
    if ~isstruct(data) || ~all(isfield(data, {'labels', 'neffPec', 'neffPmc'}))
        error('plot_utils:InvalidInputs', ...
            'data needs the fields labels, neffPec and neffPmc.');
    end
    if isfield(data, 'title')
        heading = data.title;
    else
        heading = 'PEC versus PMC outer boundary';
    end
    pec = real(data.neffPec(:));
    pmc = real(data.neffPmc(:));
    difference = abs(pec - pmc);
    numberOfModes = numel(pec);

    fprintf('\n%s\n', heading);
    fprintf('%-4s %-6s %12s %12s %12s\n', 'mode', 'name', 'n_eff PEC', ...
        'n_eff PMC', '|difference|');
    rows = cell(numberOfModes + 1, 1);
    rows{1} = sprintf('%-5s %-6s %12s %12s %14s', 'mode', 'name', ...
        'n_eff PEC', 'n_eff PMC', '|difference|');
    for mode = 1:numberOfModes
        fprintf('%-4d %-6s %12.6f %12.6f %12.2e\n', mode, ...
            data.labels{mode}, pec(mode), pmc(mode), difference(mode));
        rows{mode + 1} = sprintf('%-5d %-6s %12.6f %12.6f %14.2e', mode, ...
            data.labels{mode}, pec(mode), pmc(mode), difference(mode));
    end

    % The table is drawn as text in an axes (not a uitable) so that it can
    % be saved as a PNG.
    fig = figure('Name', heading, 'NumberTitle', 'off');
    ax = axes(fig, 'Position', [0 0 1 1]);
    axis(ax, 'off');
    text(ax, 0.04, 0.82, rows, 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'FontName', 'FixedWidth', ...
        'FontSize', 10, 'Interpreter', 'none');
    text(ax, 0.04, 0.95, heading, 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'FontWeight', 'bold', ...
        'FontSize', 10, 'Interpreter', 'none');
    save_figure(fig, 'PEC_vs_PMC_table', '', set_default_options(data, struct()), [700, 330]);
end

%% ------------------------------------------------------------------
%  Drawing helpers
%  ------------------------------------------------------------------

function draw_mode_panels(mesh, values, location, modes, info, figureLabel, ...
        fieldLabel, interfaceEdges, options, isSigned, blankMask, blankText, ...
        notes)
    numberOfModes = size(values, 2);
    [numberOfRows, numberOfColumns] = tile_dimensions(numberOfModes);
    figure('Name', figureLabel, 'NumberTitle', 'off');
    layout = tiledlayout(numberOfRows, numberOfColumns);
    layout.TileSpacing = 'compact';
    layout.Padding = 'compact';
    title(layout, sprintf('%s (%s)', figureLabel, modes.boundaryCondition));

    vertices = [mesh.nodes, -1e-3 * ones(size(mesh.nodes, 1), 1)];
    if strcmp(location, 'node')
        faceColor = 'interp';
    else
        faceColor = 'flat';
    end
    for mode = 1:numberOfModes
        ax = nexttile(layout);
        panelTitle = mode_title(mode, modes, info);
        if blankMask(mode)
            axis(ax, 'off');
            text(ax, 0.5, 0.5, blankText, 'Units', 'normalized', ...
                'HorizontalAlignment', 'center', 'FontSize', 10);
            title(ax, panelTitle);
            continue;
        end
        patch('Parent', ax, 'Faces', mesh.elements, 'Vertices', vertices, ...
            'FaceVertexCData', values(:, mode), 'FaceColor', faceColor, ...
            'EdgeColor', 'none');
        finish_panel(ax, mesh, interfaceEdges, options, panelTitle);
        if isSigned
            limit = max(abs(values(:, mode)));
            if limit == 0
                limit = 1;
            end
            colormap(ax, diverging_colormap(255));
            ax.CLim = [-limit, limit];
        else
            limit = max(values(:, mode));
            if limit <= 0
                limit = 1;
            end
            ax.CLim = [0, limit];
        end
        colorbarHandle = colorbar(ax);
        ylabel(colorbarHandle, fieldLabel);
        if ~isempty(notes)
            text(ax, 0, -0.93 * options.plotRadius, 1, notes{mode}, ...
                'HorizontalAlignment', 'center', 'FontSize', 7, ...
                'BackgroundColor', [1 1 1], 'Margin', 1);
        end
    end
end

function finish_panel(ax, mesh, interfaceEdges, options, panelTitle)
    overlay_material_interfaces(ax, mesh, interfaceEdges);
    view(ax, 2);
    axis(ax, 'equal');
    xlim(ax, options.plotRadius * [-1, 1]);
    ylim(ax, options.plotRadius * [-1, 1]);
    title(ax, panelTitle);
    xlabel(ax, 'x');
    ylabel(ax, 'y');
end

function overlay_material_interfaces(ax, mesh, interfaceEdges)
    if isempty(interfaceEdges)
        return;
    end
    x = [mesh.nodes(interfaceEdges(:, 1), 1), ...
         mesh.nodes(interfaceEdges(:, 2), 1), ...
         nan(size(interfaceEdges, 1), 1)].';
    y = [mesh.nodes(interfaceEdges(:, 1), 2), ...
         mesh.nodes(interfaceEdges(:, 2), 2), ...
         nan(size(interfaceEdges, 1), 1)].';
    hold(ax, 'on');
    plot3(ax, x(:), y(:), zeros(numel(x), 1), 'k-', 'LineWidth', 1.0);
    hold(ax, 'off');
end

function cmap = diverging_colormap(numberOfColors)
    % Blue - near-white - red, with the white exactly at the centre.
    half = floor(numberOfColors / 2);
    blue = [0.230, 0.299, 0.754];
    white = [0.97, 0.97, 0.97];
    red = [0.706, 0.016, 0.150];
    t = linspace(0, 1, half + 1).';
    blueHalf = (1 - t) * blue + t * white;
    redHalf = (1 - t) * white + t * red;
    cmap = [blueHalf; redHalf(2:end, :)];
end

function save_figure(figureHandle, baseName, suffix, options, sizePixels)
    % Save a figure as <baseName>[_fileTag][_suffix].png and .fig in the figure folder.
    if ~options.saveFigures
        return;
    end
    name = baseName;
    if ~isempty(options.fileTag)
        name = [name, '_', options.fileTag];
    end
    if ~isempty(suffix)
        name = [name, '_', suffix];
    end
    if ~exist(options.figureDirectory, 'dir')
        mkdir(options.figureDirectory);
    end
    figureHandle.Position(3:4) = sizePixels;
    drawnow;
    file = fullfile(options.figureDirectory, name);
    print(figureHandle, [file, '.png'], '-dpng', '-r200');
    savefig(figureHandle, [file, '.fig']);
    fprintf('saved %s (.png and .fig)\n', file);
end

function [numberOfRows, numberOfColumns] = tile_dimensions(numberOfModes)
    numberOfColumns = ceil(sqrt(numberOfModes));
    numberOfRows = ceil(numberOfModes / numberOfColumns);
end

function label = mode_title(mode, modes, info)
    label = sprintf('%d: %s, n_{eff} = %s', mode, info.name{mode}, ...
        num2str(real(modes.n_eff(mode)), '%.5g'));
end
