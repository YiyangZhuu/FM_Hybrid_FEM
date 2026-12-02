# Hybrid 2D FEM for Optical-Fiber Modes

This is a project for the course "_Physical modeling and simulation_". Topic is "2D Eigenvalue Analysis of Optical Fiber (Vector FEM)". The goal is first derive the theoretical description of the 2D FEM electromagnetic vector eigenvalue problem, implementing the hybrid vector-nodal FEM solver, computing and visualization of the first six modes. Potential extension is the analysis of triangular-core hollow optical fiber geometry (lossy case).

## TODOs
1. __Implement the integral form.__
2. __Reuse the integral calculation in the example as much as possible.__
3. __Add plots to reconstruct the electrical field and the mode.__ (implemented in `plot_utils.m`)
4. __use a function to determine refractive index n based on n(x,y)?__


## Geometris

The provided mesh in `Mesh_Files` is read as zero-based triangle
and `bcs.txt` edge connectivity, then converted to MATLAB's one-based indices.
The edges in `bcs.txt` are mapped to mesh edges without assuming that all are
on the exterior boundary; duplicate records are preserved.

## Files

- `run_fiber_modes.m` is the main workflow, organized into physical
  and numerical parameters, mesh/material assignment, PEC identification,
  assembly, eigenvalue solving, and post-processing sections.
- `load_fem_mesh.m` loads the mesh and constructs canonical global edges,
  element-to-edge maps, edge orientation signs, per-element edge lengths,
  areas, and outward unit normals for the three directed local edges. It
  requires triangle vertices to be counterclockwise. Exterior edges are found
  by triangle adjacency, not by assuming every record in `bcs.txt` is an
  exterior edge.
- `build_fem_dofs.m` numbers the unknowns: one transverse-vector DOF per
  global edge and one longitudinal-scalar DOF per node. It records local-to-
  global maps and the two index ranges in the combined vector `[E_t; E_z]`.
- `identify_pec_dofs.m` checks only the edge records in `mesh.bcEdges` and
  identifies transverse edge and longitudinal nodal DOFs for those whose
  endpoints lie on the outer circle. It also returns the unconstrained global
  indices needed to eliminate PEC unknowns from the system.
- `set_boundary_condition.m` selects the outer boundary condition,
  `'pec'` (outer boundary DOFs eliminated) or `'pmc'` (nothing eliminated,
  natural BC), and returns the `bc` struct with `freeGlobalIds` used by both
  the solver and `plot_utils`. Choose it with `boundaryCondition` at the top
  of `run_optical_fiber_modes.m`.
- `fem_basis.m` provides first-order Nedelec edge functions, their scalar
  curls, first-order Lagrange shape functions and gradients, and degree-1/2
  triangle quadrature rules.
- `calculate_integral.m` computes local quadrature contributions to `A` and
  `B`, using physical element area and the three local edge lengths.
- `assemble_hybrid_blocks.m` calls `calculate_integral` for each element and
  assembles the four independent blocks of both global matrices `A` and `B`.
  Edge orientation is accounted for in every block involving vector DOFs.
- `solve_beta_modes.m` solves a generalized eigenvalue pencil `A*x =
  lambda*B*x` near a shift using standard shift-invert. It does not derive
  or assemble `A` and `B`; those must come from the weak-form derivation.
- `plot_utils.m` exposes individual plotting actions: |E_t| per element,
  |E_z|, Im(E_z) = beta*u (diverging colormap), H_z, E_t arrows, axial power
  density S_z, |E|, and power fractions in core/cladding/air. Its `plot_modes`
  action combines them. It also classifies the modes (TE01, TM01, HE11, ...,
  `plot_utils('classify_modes', ...)`), scales each to unit power, rotates
  degenerate pairs to a canonical orientation, and holds the study plots
  (`plot_perturbation`, `plot_exact_comparison`, `plot_dispersion`,
  `plot_boundary_table`).
  Every plot is also saved as PNG and as editable .fig in the `plots` folder (for example
  `Et_magnitude_PEC.png`, `Ez_PEC.png`, `Hz_PEC.png`); switch it off with
  `struct('saveFigures', false)` as the fifth argument.
- `exact_rod_neff.m` solves the exact step-index characteristic equation
  (TE, TM, HE) for the homogeneous rod.
- `solve_fiber_modes.m` assembles and solves for given material parameters
  and boundary condition; used by `run_fiber_studies.m`.
- `run_fiber_comparison.m` runs the report studies: FEM against exact, core
  perturbation, PEC vs PMC, power fractions and the n_eff(k0) dispersion.

## Remaining mathematical work

Confirm the derivation of the triangular fiber.

## Generalized eigenvalue solver

Once the weak form is known to be linear in `beta^2`, identify matrices `A`
and `B` such that `A*x = lambda*B*x` with `lambda = -beta^2`. Eliminate PEC
DOFs from both matrices, or keep the whole matrices if PMC boundary condition is considered, then call:

```matlab
options.lossless = true;
modes = solve_beta_modes(Afree, Bfree, sigma, numberOfModes, options);
```

The matrices are assembled directly once with
`[A, B, blocks] = assemble_hybrid_blocks(mesh, dofs)`.

The solver applies the standard operator `(A - sigma*B)^(-1)*B` through
linear solves, asks `eigs` for its largest-magnitude eigenvalues `nu`, and
maps them back with `lambda = sigma + 1/nu`. It deliberately does not use
ARPACK's generalized mode with `B`, so `B` may be symmetric indefinite. Every
returned mode is checked using the relative residual of the original pencil.
For lossless materials, `options.lossless = true` additionally enforces that
`beta^2 = -lambda` is real to the configured tolerance. The suggested initial
shift is `sigma = -(k0*n_clad)^2`, with `n_clad = sqrt(epsilonR.cladding)`.

The mesh's `bcs.txt` records are loaded and mapped. PEC identification filters
only those listed edges by the outer-radius test, leaving room to identify
other boundary-condition types separately later. PEC unknowns are identified
but not yet applied to a matrix because assembly remains unimplemented.

## Global parameters

`k0` and the relative permittivities are set in the main script and must match
the optical-fiber specification. The mesh domain IDs are assigned as core =
3, cladding = 2, and air = 1 based on their radial locations. The PEC radius
is 0.5 mesh units, with a 1e-6 tolerance.