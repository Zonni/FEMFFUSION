# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What FEMFFUSION Is

FEMFFUSION is a C++ finite element code for nuclear reactor neutronics. It solves the multigroup
neutron transport equation with the diffusion or SPN approximations in 1D, 2D and 3D, using
continuous Galerkin FEM on top of deal.II, PETSc and SLEPc. The core problem is the generalized
eigenvalue problem `L·phi = (1/keff)·M·phi`; everything else (transients, frequency-domain noise,
reduced-order models) is built on that static solve.

## Build and Run

**Dependencies (Ubuntu 24.04):** deal.II 9.5.1, PETSc 3.19, SLEPc 3.19, OpenMP.
```bash
sudo apt-get install libdeal.ii-dev petsc-dev slepc-dev cmake gmsh
```

**Build:**
```bash
cmake .            # re-run whenever a .cc/.h file is ADDED or RENAMED (see note below)
make release       # or: make debug   — switches build type, then rebuilds
make -j$(nproc)
```

`CMakeLists.txt` uses `FILE(GLOB_RECURSE TARGET_SRC "*.cc")` over the **whole repository**, so
new source files are only picked up after re-running `cmake .`, and stray `.cc` files anywhere in
the tree (including reactor data directories) will be compiled into the binary. `make` is
deal.II's autopilot Makefile: `release`, `debug`, `run`, `info`, `clean`, `distclean`.

**Run a problem:**
```bash
./femffusion.exe -f examples/2D_BIBLIS/biblis_SP3.prm
```

**Flags:** `-f <file.prm>`, `-t`/`--test`, `-v`/`--verbose`, `-s`/`--silent`, `-p`/`--performance`.

**Parallel core control** (the code otherwise grabs all cores):
```bash
export OMP_NUM_THREADS=1     # or: mpirun -n 1 ./femffusion.exe ...
```

## Testing

```bash
./femffusion.exe -t          # runs the entire suite
```

- **Tests only run in Release mode.** `run_tests()` aborts immediately under `#ifdef DEBUG`.
- The suite is a hardcoded sequential list in `src/test.cc::run_tests()` — there is no filter flag
  and no test framework. Each entry names a `.prm` under `test/` plus its expected value:
  - `test_keff_problem(prm, keff, tol=2e-5)` — static eigenvalue check
  - `test_power_evolution(prm, power_vector, tol=1e-4)` — transient
  - `test_noise_problem(prm, l2norm_delta_phi, tol=1e-2)` — frequency-domain noise
  - `test_keff_problem_mpi(prm, keff, n_procs=2, tol=2e-5)` — shells out to `mpirun` and
    reads k-effective back from the `.out`. The suite is a single-process binary, so this is
    the only way it exercises the parallel paths; it skips itself if `mpirun` is missing. The
    child runs under `timeout 600`, because the defect these cases catch is a deadlock — ranks
    that disagree on how many collectives to call spin in MPI forever — and a failure is more
    use than a hung suite.
  - `chek_output_vector(out_file, headline, values)` — greps a labelled block out of the `.out` file
  - `test_rom_static(prm, max_delta_keff_pcm, max_rms_phi)` — runs a `ROM_Static` problem and
    asserts the reduced model stays that close to the full-order one it replaces
  - `test_rom_power_evolution(prm, power_vector, tol)` — `ROM_Transient` end to end
  - `test_rom_noise(prm, max_rel_error)` — `ROM_Noise` over frequency, plus its affine check
  - pure unit tests `run_tests_utils()` and the basis-construction tests
    (`test_POD_groupwise`, `test_LUPOD_extended`, `test_SOPT`, …)
- **To run a single test case**, run its `.prm` directly and compare by hand:
  `./femffusion.exe -f test/2D_biblis_test/biblis_FE3.prm` — reference numbers live next to the
  call in `src/test.cc`. Temporarily commenting out the rest of `run_tests()` is the only way to
  narrow `-t` itself.
- `test/**/*.out` files are **generated**, not committed (`.gitignore` excludes `*.out`, `*.vtk`,
  `*.log`, `*.sta`). Reference values live in `src/test.cc`, not in files.
- Adding a test = add a `test/<case>/` directory with `.prm` + cross sections, then add a call in
  `run_tests()`.

Run the reactor examples end-to-end with `./run_examples.sh` (stops at first error).

## Code Formatting

`.clang-format` is LLVM-based, tabs, indent width 4:
```bash
clang-format -i src/**/*.cc include/**/*.h
```

## Architecture

### The template dispatch tree

Every solver class is templated on `<int dim, int n_fe_degree>` (dim 1–3, degree 1–5), and all 15
combinations are **explicitly instantiated** at the bottom of each `.cc` file
(`template class StaticDiffusion<1,1>; …`). Because the template arguments must be compile-time
constants, `main()` in `src/femffusion.cc` is a huge nested `if` tree over
`Transport_Appr` × `dim` × `FE_Degree` that constructs exactly one instantiation.
`src/test.cc::test_keff_problem()` duplicates the same tree.

Consequences to keep in mind:
- Adding a new templated solver class means adding its explicit instantiation block, *and* new
  branches in the `femffusion.cc` dispatch tree (and possibly in `test.cc`).
- Full rebuilds are slow and the binary is large (~400 MB) — this is expected.

### Solver layering

A **static solver** is always constructed first and computes the steady-state eigenproblem
(lambda / alpha / gamma modes). Downstream solvers take a reference to the completed static solver:

```
StaticDiffusion<dim,deg>  |  StaticSPN  |  StaticSDPN  |  StaticFullSPN
   ↓ (passed by reference)
TimeNeutronDiffusion / TimeNeutronSPN   — time domain      (Transient = true)
NoiseDiffusion / NoiseSPN / NoiseFullSPN — frequency domain (Noise_Calculation = true)
ROMKinetics / ROMStatic                  — reduced order    (ROM_Transient / ROM_Static = true)
```

Only one downstream mode runs per invocation; the dispatch in `main()` picks it via `else if`.

### Matrix operators

`include/matrix_operators/matrix_operators_base.h` defines the two abstract bases
`TransportMatrixBase` (the L operator) and `FisionMatrixBase` (M, plus mass/velocity/gamma/delayed
variants). Concrete implementations are selected by the `Matrix_Free_Type` enum:

| Value | Meaning |
|---|---|
| `full_allocated` | all blocks assembled as PETSc sparse matrices |
| `non_diagonal` (default) | diagonal blocks allocated, off-diagonal applied matrix-free |
| `full_matrixfree` | everything applied matrix-free via deal.II `MatrixFree` |

Each approximation has its own operator file: `_petsc` (diffusion), `_spn`, `_sdpn`,
`_noise_diff`/`_noise_spn` (complex arithmetic, on `matrix_operators_complex_base.h`),
`_petsc_time`/`_spn_time`/`_small_time_mat` (transients), `_lupod` (ROM). When changing the
operator interface, all of these must be updated together.

### Eigenvalue solvers

`src/eps_solvers/eps_solver.cc` dispatches on `Solver_Type`:
`power_it`, `slepc_2g`, `slepc_7g`, `gd`, `bifpam` (default), `newton`, `ks`, `hybrid`.
Preconditioners live in `preconditioner.cc` and `pc_multilevel.cc` (a multilevel PC that coarsens
in FE degree and/or transport order — see `-n_fe_coarse`, `-transport_coarse`, `-pc_coarse`).

`bifpam` starts from random vectors when it is given no initial guess (`-init_type random`, or
fewer initial vectors than eigenvalues). Those entries now come from a counter-based generator
keyed on the global index of the entry, so a starting vector is the same run after run and the
same however many processes the mesh is split over. It used to come from `PetscRandom` with
`PETSCRAND`, which draws from the process-global `rand()`: unseeded, the vectors depended on how
many random numbers the rest of the process had already drawn, so a case converged to a slightly
different eigenvector run alone and run from inside `-t`. On more than one process every rank drew
the same sequence, which made the starting vector periodic across ranks and ended the run in
`nan`. Values are all positive, as `PetscRandom`'s were: the dominant flux mode is positive and a
sign-alternating start can be close enough to orthogonal to it that the Rayleigh-Ritz step returns
nonsense.

### I/O layer (`src/io/`)

- `materials.cc` — the `Materials` class, all cross-section I/O and runtime XS modification
  (`modify_xsec`, `add_perturbation_xsec`, `make_critical`, `create_new_mixed_mat`, …).
  Formats selected by `XSEC_Type`: `XS2G` (2-group `.xs2g`), `XSEC` (multigroup `.xsec`),
  `XML` (FOREST-style), `Valkin`.
- `input_geom.cc` / `prob_geom.cc` — geometry. `Geometry_Type` is `Rectangular`, `Hexagonal`,
  `Unstructured` (GMsh `.msh` via `Mesh_Filename`) or `Composed` (an XML geometry file via
  `Geometry_Filename`; for Composed the boundary conditions come from that file, not the `.prm`).
- `perturbation.cc` / `input_complex_pert.cc` — time-dependent and complex (noise) perturbations.
- `printing.cc` / `matlab_io.cc` — `.out` text output, `.vtk` for ParaView, `.mat` for MATLAB.

### Frequency-domain noise (`src/noise/`)

Complex-valued solve of `delta_phi` at a single `Frequency`. Needs three companion files beyond
the `.prm`: `DYN_Filename` (`.dyn.prm` — neutron velocities, frequency, beta/lambda effective),
`DS_Filename` (`.dxs` — per-material complex cross-section perturbations, real/imag pairs), and
optionally `RESULTS_Filename` for `.mat` output. `complex_solver.cc` holds the shared complex
linear-algebra machinery.

### ROM (`src/rom/`)

POD-based reduced order models. `LUPOD_Type` selects the snapshot-reduction technique
(`POD`, `LUPOD`, `LUPOD_ext`, `SOPT`, `Random`, `FEM1`) with `Epsilon_N` / `Epsilon_M` /
`N_LUPOD_Points` as its knobs; `ROM_Group_Wise` chooses monolithic vs per-energy-group bases.
`rom_utils.cc` holds the snapshot/basis algorithms (and is what the ROM unit tests exercise).

`ROMStatic` solves `N_Test` randomly perturbed configurations with both the reduced and the full
model and prints the gap (`Mean/Max Delta Keff` in pcm, `Mean/Max RMS Phi` in %). Those four
numbers are also members, which is what `test_rom_static()` asserts on.

`ROM_Group_Wise` decides whether the basis is built per energy group or over the whole vector at
once, and it changes how many modes `N_Snapshots` buys you: group-wise keeps that many modes *per
block*, monolithic that many in total. Comparing the two at the same `N_Snapshots` therefore
compares bases of different size. On `test/1D_hom_ROM_static`, 50 tests at a 0.2 perturbation
fraction, monolithic POD converges perfectly once the basis is large enough:

| `N_Snapshots` | max Δkeff | max RMS phi |
|---|---|---|
| 3 | 372 pcm | 1.6 % |
| 6 | 1.9e-4 pcm | 6.8e-4 % |
| 10 | 3.8e-10 pcm | 7.5e-10 % |

The collocation techniques are the exception: `LUPOD` and `LUPOD_ext` are **refused** with
`ROM_Group_Wise = Monolithic` and have to be run group-wise. Their points must be chosen per block
because `assemble_ROM_matrices()` reduces into an `auxT(n_groups, n_LUPOD_points)` and so wants
that many entries from every block, while a monolithic selection draws from the whole vector and
leaves the blocks with whatever share falls to them. Monolithic LUPOD_ext landed 1.8e4 pcm from
the full order solve and drifted further as `N_Snapshots` grew; monolithic LUPOD ended in a
singular reduced matrix. `LUPOD_Type = LUPOD` is a collocation method: it builds its basis from the handful of points its
LU factorisation selects rather than from the whole snapshot, so it is the one technique not
expected to reproduce the full order solve to machine precision. Group-wise it lands at 1.26 pcm
and 0.014% on the case above.

One hole remains: on `3D_Langenbuch_rom_rods.prm` the reduced *transient* settles about 3% below
the converged full-order power at t = 1 s (1.0260 against 1.0583) and does not approach it as
`N_Snapshots` grows from 2 to 9 — so `test_rom_power_evolution()` there is a regression guard, not
an accuracy claim.

The reduced transient used to depend on what ran before it in the same process:
`3D_Langenbuch_rom_rods.prm` gave one trajectory run on its own and another when the same binary
reached it through `-t`, drifting by 1.6e-5 at step 8 and 1.3e-4 near step 21. The cause was
`ROMKinetics::delta_t`, which the constructor never initialised and the first pass of the `run()`
loop adds to `time_init_upd` before computing it. A fresh process reads zero there; a process that
has already run a hundred problems reads their leftovers, and since every recorded time is
`ts_time + time_init_upd` and the perturbation is evaluated at that time, the whole transient ran
against a rod in the wrong place. It is initialised now, the two runs agree exactly, and
`test_rom_power_evolution()` holds them to 1e-8. Relatedly, `get_unique_random_integers()` in
`rom_utils.cc` used to seed from `std::random_device`, so `LUPOD_Type = Random` drew a different
basis on every run; it now uses the fixed seed that was sitting commented out beside it.

### Noise ROM over frequency (`ROM_Noise`)

`ROMNoise` (`src/rom/rom_noise.cc`) is a reduced-basis model of the *diffusion* noise problem with
the frequency as its parameter. It is the C++ counterpart of the MATLAB study in
`~/difusion_matlab/ROM/POD_FDM_BIBLIS_NOISE/`. It rests on two facts, and the run checks both:

- `A(omega) = A_0 + i*omega*A_v + sum_p theta_p(omega) A_p`, with `theta_p = lambda_p/(lambda_p+i*omega)`.
  `NoiseAMatrix::reinit_affine_term()` assembles each term by itself. Every term is projected
  once, so a query at a new frequency is a dense solve of the basis size and never touches the
  mesh. The run compares the affine reduced operator with `V^T A(omega) V` built from the
  full-order operator, and refuses a mismatch above 1e-10.
- The source does not depend on the frequency when the perturbation leaves `nuSigma_f` alone,
  which the model refuses otherwise. Each energy group of the source is its own direction, so the
  basis spans any source with that shape. The decay constants must be the same in every material
  with delayed neutrons.

The basis is real and closed under multiplication by i. Every snapshot enters with `i*u`, which
makes the real Galerkin projection of the split system the complex one. Singular values
therefore come in pairs. The basis is built from a Gram-Schmidt QR (run twice) followed by the
SVD of the small R; `Epsilon_M` is the relative singular-value cutoff (0 means 1e-12).

`ROM_Noise_Sampling` chooses the snapshot frequencies:
- `log`: a log grid.
- `chebyshev`: Chebyshev nodes in log f.
- `greedy`: repeatedly picks the frequency with the largest exact residual out of
  `ROM_Noise_N_Train` candidates.

Each rule is measured at every K in `ROM_Noise_K_List`, against full-order solves at `N_Test`
log-spaced frequencies. Errors are relative FE L2 norms. The tables are appended to the `.out`;
`postprocess/rom_noise_frequency.py` prints them and plots error against K, error against
frequency, and the singular values.

The full-order solves are the reference, so they need a far tighter `KSP_Noise_Tolerance` than the
default 1e-6; the study input uses 1e-11.

It works for `Diffusion` and `SPN`; in SPN the seven source directions cover both moments and
the error is measured on the scalar flux. It refuses `SDPN` and `Full_SPN`.

`2D_C5G7_noise/NN1.1/c5g7_ref0_FE1_DIFF_ROM.prm`:
- Case: the absorption noise of one UO2 pin, 7 groups, degree 1, 167k unknowns.
- Setup: 7 source directions, 10 affine terms, 61 test frequencies from 0.01 to 100 Hz.
- Cost: 945 full-order solves, 2 h 13 min.

Mean / max relative L2 error, with the basis size r:

| K | log | chebyshev | greedy | r |
|---|---|---|---|---|
| 2 | 6.0e-1 / 7.3e-1 | 3.0e-1 / 1.4e+0 | 1.5e-1 / 1.3e+0 | 28 |
| 4 | 7.8e-4 / 3.1e-3 | 5.4e-4 / 2.7e-3 | 6.6e-4 / 1.5e-3 | 56 |
| 6 | 9.3e-6 / 4.0e-5 | 5.8e-6 / 2.2e-5 | 6.5e-6 / 1.9e-5 | 84 |
| 8 | 3.4e-6 / 2.2e-5 | 2.0e-6 / 6.4e-6 | 1.5e-6 / 7.0e-6 | 96-100 |
| 10 | 8.9e-8 / 1.0e-6 | 6.4e-8 / 3.9e-7 | 7.2e-8 / 2.7e-7 | 106-108 |
| 12 | 4.5e-8 / 5.8e-7 | 2.9e-9 / 1.7e-8 | 9.3e-9 / 4.2e-8 | 110-112 |

What the numbers show:
- **Basis size.** r = 14K until about K = 6, then saturates near 110 as the singular values reach
  the cutoff.
- **Snapshot frequencies.** They are reproduced to 1e-9 or better, which is the level set by the
  FOM tolerance.
- **Rules.** Chebyshev and greedy beat the log grid from K = 8. Unlike on BIBLIS, the greedy has
  no clear lead.
- **Affine check.** 1.05e-15.
- **Cost per frequency.** All 7 directions take 45 s full order (6.4 s and 50 FGMRES iterations
  per solve), against 2e-4 s for the reduced model at K = 12.

The same study on the refined mesh, degree 2 (`c5g7_ref1_FE2_DIFF_ROM.prm` and
`c5g7_ref1_FE2_DSP3_ROM.prm`, 21 test frequencies, Chebyshev and greedy, `KSP_Noise_Tolerance`
1e-9 with `PC_Noise_Block = amg`). Mean / max relative L2 error of the scalar flux noise:

| K | FE2 diffusion (cheb) | FE2 diffusion (greedy) | FE2 SP3 (cheb) | FE2 SP3 (greedy) | r |
|---|---|---|---|---|---|
| 2 | 3.3e-1 / 1.4 | 1.7e-1 / 1.3 | 3.3e-1 / 1.4 | 1.8e-1 / 1.3 | 28 |
| 4 | 6.0e-4 / 2.8e-3 | 6.3e-4 / 1.5e-3 | 5.6e-4 / 2.7e-3 | 5.8e-4 / 1.5e-3 | 54 |
| 6 | 8.7e-6 / 2.8e-5 | 6.4e-6 / 2.1e-5 | 8.8e-6 / 2.8e-5 | 6.4e-6 / 2.0e-5 | 68-72 |
| 8 | 4.6e-6 / 1.4e-5 | 1.6e-6 / 6.4e-6 | 4.8e-6 / 1.4e-5 | 1.7e-6 / 6.9e-6 | 74-76 |
| 10 | 8.0e-8 / 4.4e-7 | 9.0e-8 / 3.6e-7 | 8.6e-8 / 4.6e-7 | 1.0e-7 / 3.8e-7 | 78 |
| 12 | 6.0e-8 / 2.5e-7 | 4.1e-8 / 1.6e-7 | 7.0e-8 / 2.9e-7 | 4.6e-8 / 1.5e-7 | 80 |

What that says:
- **Refinement and transport order are free to the ROM.** Ten times the unknowns (1.6M) in
  diffusion and twenty (3.2M) in SP3 leave the error at a given K where it was on the coarse
  mesh, and the basis no larger. The greedy even picks the same frequencies in both.
- **The floor is the reference, not the ROM.** From K = 10 the model reproduces its own
  snapshots only to 2e-7: a 1e-9 relative residual on this near-critical operator is worth
  about that much error in the solution.
- **Cost.** 57 s per full-order solve in diffusion and 171 s in SP3 (398 s and 1195 s per
  frequency for the 7 directions), against 1.5e-4 s per reduced query: 2.7e6 and 9.3e6.
  The two studies ran concurrently (11 h and 30 h), so the full-order times are a few percent
  pessimistic.

`doc/reports/rb_noise_c5g7/report.tex` is the write-up, built from these `.out` files by
`postprocess/rom_noise_report.py`.

## Input Files

All configuration goes through deal.II's `ParameterHandler`. **Every parameter must be declared in
`prm_declare_entries()` in `src/femffusion.cc`** (~100 entries) — an undeclared `set` in a `.prm`
is an error, and that function is the single authoritative list of options with their allowed
values. `prm_dyn_entries()` does the same for the noise `.dyn.prm` file.

Main switches:

| Parameter | Options |
|---|---|
| `Transport_Appr` | `Diffusion`, `SPN`, `SDPN`, `Full_SPN` (+ `N_SPN`, `SPDN_Type`) |
| `Geometry_Type` | `Rectangular`, `Hexagonal`, `Unstructured`, `Composed` |
| `Solver_Type` | `bifpam`, `power_it`, `slepc_2g`, `newton`, `gd`, `hybrid` |
| `Precond_Type` | `default`, `gs-cgilu`, `gs-cgamg`, `gs-cgcheb`, `gs-preconly`, `gmresnone` |
| `Matrix_Free_Type` | `full_allocated`, `non_diagonal`, `full_matrixfree` |
| `Mapping_Degree` | `1` (straight edges, default) .. `3` (curved fuel boundary) |
| `Spatial_Modes` | `lambda`, `alpha`, `gamma` |
| `Transient` / `Noise_Calculation` / `ROM_Transient` / `ROM_Static` | `true`/`false` — pick the downstream solver |
| `Type_Perturbation` | `Rods`, `Mechanical_Vibration`, `Single_Material`, `Flux_Distributed`, `Out_Of_Phase`, `Ramp_Two_Mats`, `Step_Change_Material`, `AECL`, `Read_XS_File`, `Read_XML_File`, `C5G7-TD1.1`, `Random_XS`, `None` |

Not every parameter reaches every solver, and the ones that cannot now say so rather than being
accepted and ignored. `Adjoint`, `Spatial_Modes` other than `lambda`, and the adjoint flux output
are `Diffusion` only; `Output_To_Noise` works for `Diffusion`, `SPN` and `SDPN` but not `Full_SPN`;
`Precond_Type` and `Static_KSP_Tolerance` mean nothing to `Full_SPN`, which drives SLEPc's `EPS`
itself with its own Generalized Davidson and ILU. `Static_KSP_Tolerance` only changes the power
iteration, which is the one solver that tightens its within-group tolerance as the outer residual
falls; on 2D BIBLIS it costs 7272 inner iterations held fixed against 5328 adaptive, for the same
k-effective.

`KSP_Tolerance` and `EPS_Tolerance` control different things, and neither has to be larger than the
other.

`EPS_Tolerance` is tested on the outer residual, which is formed with exact L and M products. It
alone decides how accurate k-effective is. `KSP_Tolerance` decides how much work each outer step
costs. For `power_it` and `slepc_2g` the linear solve applies the operator itself, so loosening it
slows the outer convergence. For `bifpam`, `gd` and `newton` the within-group solves are a
preconditioner, so the value changes the rate of convergence but not what it converges to.

Measured on 2D C5G7, degree 2, 116k unknowns, `bifpam` with `gs-cgilu` and `EPS_Tolerance = 1e-7`:

| `KSP_Tolerance` | Wall time | k-effective |
|---|---|---|
| 1e-3  | 36.8 s | 1.183340 |
| 1e-5  | 48.4 s | 1.183340 |
| 1e-7  | 56.3 s | 1.183340 |
| 1e-9  | 58.4 s | 1.183340 |
| 1e-14 | 58.8 s | 1.183340 |

k-effective does not move over eleven orders of magnitude of inner tolerance; only the cost does.
Looser is not always better either: below about 1e-3 the preconditioner gets too weak and the outer
iteration count climbs, so there is an optimum in the middle.

Left at its declared default, the three block solvers derive `EPS_Tolerance * 50`, which lands near
that optimum. Any value you set is used exactly as given, tighter or looser, for every solver. The
`.log` records both the requested value and the one actually in force:

```
 KSP_Tolerance: 1e-09 (requested)
 KSP tolerance used: 5e-06
```

The within-group solves inside the eigenvalue solver are roughly 90% of a steady-state run, so
`Precond_Type` is the main performance knob. `default` keeps the historical choice (`gs-cgilu`, or
`gs-cgcheb` under `full_matrixfree`). `gs-cgamg` uses algebraic multigrid per group: it halves the
run on pin-level multigroup cases such as 2D C5G7 and costs about 1.9x on smoother two-group cores
such as BIBLIS and 3D IAEA, so it is opt-in. The block solver also takes PETSc options directly
under the `group_` prefix, e.g. `-group_ksp_type gmres -group_pc_type gamg`.

`Mapping_Degree` controls how a `Composed` pin draws its fuel circle. At 1 the cells have straight
edges, which is what the code has always done. Above 1 the fuel boundary is a polynomial arc of that
degree, following the `SphericalManifold` that `prob_geom.cc` attaches to each pin. The fuel area is
preserved either way: `calculate_effective_radius()` corrects the radius so the discretised area
equals `pi*r^2`, using the closed-form polygon formula at degree 1 and a measured coefficient above
it. Check it with `-print_pin_area true`.

One consequence worth knowing: the option applies to the static diffusion and SPN solves only; combining it with
`Transient`, `Noise_Calculation` or the ROM modes is refused rather than silently mixing orders.

### Boundary conditions and `Albedo_Factors`

`Boundary_Conditions` takes one entry per boundary: `0` zero flux, `1` zero current, `2` vacuum, and
`3` and up an albedo boundary whose factor is read from `Albedo_Factors`. **The two solver families
index and apply that list differently**, and each matrix-free operator has to match the assembled
one of its own family:

| | `Albedo_Factors` layout | how the factor is applied |
|---|---|---|
| Diffusion (and its time/noise/ROM variants) | one entry per energy group and albedo boundary, `[(bc-3)*n_groups + g]` | replaces the `0.5` of a vacuum face |
| `SPN`, `SDPN` | one entry per albedo boundary, `[bc-3]` | multiplies the Marshak coefficient of the block |

`PoissonOperator::reinit()` takes a `_spn_albedo` flag for exactly this, and `MassOperator`'s
boundary overload is only ever called by the SPN family. Getting it wrong does not produce a small
error: the off-diagonal blocks then describe a different operator than the diagonal ones and the
eigenvalue solver stops converging. The three `Matrix_Free_Type` values must agree to the last
digit on any albedo case, which is what `biblis_SP3_albedo_*.prm` check.

The SPN noise operator used to disagree with itself between `Matrix_Free_Type` values: the
matrix-free `non_diagonal` path added the Marshak boundary term once per moment to the diagonal
blocks (so twice at SP3) and left it out of the blocks coupling the moments of a group, which
the assembled path and `StaticSPN` both carry. On 2D C5G7 the two storages now agree on every
block; before, 28 blocks differed and `test/1D_noise_SPN/1D_noise_sp3` gave 0.338155 instead of
0.342197. Every SP3 noise result computed with the default storage before this was solving a
slightly different boundary condition. Related and still open: in 1D, asking deal.II's
`MatrixFree` for boundary-face data changes what the cell kernels return — `StaticSPN` shows it
as a 2.8 pcm gap between storages on that case — so the noise SPN operator assembles every block
when `dim == 1`.

`SDPN` is implemented for `N_SPN` = 1, 2 and 3 (SDP1, SDP2, SDP3). `N_SPN` is declared up to 7 for
the SPN solver; above SDP3 the SDPN closure coefficients in `matrix_operators_sdpn.cc` are not
tabulated, so `StaticSDPN` refuses at input parsing rather than solving with zero-filled tables and
reporting `keff = nan` with a zero exit status. The Nazari closure at SDP3 is tabulated only for the
first row of `get_sdpn_u_to_phi_coeff()`, and on 2D BIBLIS it stalls at a residual of 1.4e-5, so the
suite covers Nazari at SDP2.

### Time-domain solver

The transient loop (`TimeNeutronDiffusion`, `src/time_computation.cc`) advances the flux with
implicit Euler and the delayed precursors with the treatment chosen by `Distributed_Time_Scheme`.
The mesh-dependent part of every operator (deal.II `MatrixFree` data, sparsity pattern, matrix
allocation, per-cell mass/stiffness/boundary integrals) is built on the first step and only the
coefficient tables are refreshed afterwards, so a step costs an assembly of coefficient
combinations plus one FGMRES solve. The Krylov solver, the shell matrix and the work vectors
persist across steps. Per-step `Assembly Time per Step` and `Solve Time per Step` vectors are
written to the `.out` next to `Solver Its`.

| Scheme | Precursor update over a step (x = lambda dt) |
|---|---|
| `Implicit-Exponential` (default) | exact: `C^{n+1} = e^{-x} C^n + (1-e^{-x})/lambda S^{n+1}` |
| `Backward-Euler` | implicit Euler: `C^{n+1} = C^n/(1+x) + dt/(1+x) S^{n+1}` |
| `Semi-Implicit-Exponential` | exact decay, explicit source |
| `Semi-Implicit-Euler` | implicit Euler on the precursor equation, explicit coupling |

The two implicit schemes differ only in three coefficients (`include/time_scheme.h`), which agree
to `O(x^2)`; the global errors are both `O(dt)` with different constants. Measured on the 60 s
3D Langenbuch rod transient, maximum relative error of the total power at t = 10, 20, ... 60 s
against a Richardson-extrapolated reference (the extrapolations of the two schemes agree to
5e-7, which is the check that both converge to the same solution):

| `dt` | `Implicit-Exponential` | `Backward-Euler` |
|---|---|---|
| 0.2 | 8.5e-3 | 1.9e-3 |
| 0.1 | 4.3e-3 | 9.6e-4 |
| 0.05 | 2.1e-3 | 4.8e-4 |
| 0.02 | 8.5e-4 | 9.3e-4 |
| 0.01 | 4.3e-4 | 4.6e-4 |

Backward Euler has the smaller error constant at coarse steps on this transient and the two are
equal below `dt = 0.02`; the cost per step is the same. `postprocess/langenbuch_scheme_study.py`
builds this table from the `Time vector` / `Total Power vector` blocks of the `.out` files.

### Time-domain preconditioners

The step is one FGMRES solve on a shell operator, so the preconditioner is the whole cost. Two
parameters choose it, and both now work in the diffusion and the SPN solver; `TimeNeutronSPN`
used to hard-code them and silently discard whatever the input asked for.

| Parameter | Options | Meaning |
|---|---|---|
| `Initial_Time_Preconditioner` | `gs-cgilu` (default), `diagonal` | The base preconditioner |
| `Type_Time_Preconditioner` | `fixed` (default), `good-broyden`, `bad-broyden` | A secant correction on top of it |

`gs-cgilu` is one forward block Gauss-Seidel sweep: `n_blocks` block solves with CG and ILU, and
`n_blocks(n_blocks-1)/2` off-diagonal products. It handles scattering, which is mostly downward
and so lands in the lower triangle, and discards the upper triangle, which is where the fission
feedback lives. `diagonal` is a single block-diagonal apply, far cheaper and on its own far
weaker.

The Broyden options build a low-rank secant correction from a rolling window of previous
solutions, which is the right shape for a transient because consecutive steps solve nearly the
same system. `-time_pc_dim_subs` sets the window, default 5. They are what makes the difference:

3D Langenbuch, degree 2, 21.5k unknowns, 200 steps, per step:

| `Type_Time_Preconditioner` | `Initial_Time_Preconditioner` | outer its | solve |
|---|---|---|---|
| `fixed` | `gs-cgilu` | 17.0 | 161 ms |
| `fixed` | `diagonal` | 62.0 | 126 ms |
| `good-broyden` | `gs-cgilu` | 2.8 | 83 ms |
| `bad-broyden` | `gs-cgilu` | 3.1 | 65 ms |
| `good-broyden` | `diagonal` | 4.4 | 28 ms |
| `bad-broyden` | `diagonal` | 4.2 | 27 ms |
| `bad-broyden` | `diagonal`, `-time_pc_dim_subs 3` | 5.0 | **22 ms** |

The secant update does more for the iteration count than the base preconditioner does, so the
best combination pairs it with the *cheapest* base rather than the strongest one: Broyden on the
diagonal is 7.2x faster per solve than the old default and 3.5x on the whole run. The window is
a genuine trade: 3 gives more iterations but a cheaper setup and the best wall time, while 8 and
12 keep cutting iterations (3.9 and 3.6) and lose on setup cost.

None of this carries over to SPN, where the base preconditioner has 14 coupled blocks rather
than 2. 2D C5G7-TD SP3, 116k unknowns per block, per step:

| `Type_Time_Preconditioner` | outer its | solve |
|---|---|---|
| `fixed` | 16.0 | 35.5 s |
| `bad-broyden` | 14.9 | 39.5 s |
| `good-broyden` | does not converge in 400 iterations | |

`diagonal` as the base does not converge there either. So the default stays `fixed` with
`gs-cgilu` for both solvers, and the Broyden pairing is the documented opt-in for diffusion.

One consequence of the tolerances being made honestly relative: the SPN baseline moved from
29.9 s to 35.5 s per step. Nothing got slower; the old absolute component was letting the outer
solve stop an iteration early.

`chebyshev` and `multilevel` are declared but refuse at run time. Their Chebyshev smoother sets
its polynomial interval from an eigenvalue estimate that assumes a symmetric positive definite
operator; the transient operator is neither, the estimate comes from the real parts of complex
Ritz values, and the iteration diverges. Before the guard they ran to completion and wrote NaN
into every power value from the first step.

Both solvers now check `KSPGetConvergedReason` after the step solve. Nothing used to, so a
preconditioner bad enough to exhaust the iteration cap let the transient continue with an
unconverged step and no warning.

Solver knobs, all command line only:

| Option | Default | Meaning |
|---|---|---|
| `-time_block_tol` | `1e-3` | Relative tolerance of the inner block solves of the Gauss-Seidel preconditioner (was 1e-7) |
| `-time_block_pc` | `ilu` | `ilu`, `lu` (frozen factorisation of the step-0 blocks) or `amg` |
| `-time_ksp_type` | `fgmres` | Outer Krylov solver; `gmres` restores the old one |
| `-tol_ksp` | derived | Outer relative tolerance, see below |

`KSP_Tolerance` follows the same rule in the transient as in the eigenvalue solvers: left at its
declared default it yields a derived working value of 1e-6, and any value set in the input or
with `-tol_ksp` is used exactly as given. The `.out` records `Time KSP Tolerance used`. On the
60 s Langenbuch run 1e-6 moves the total power by 1.4e-7 relative to 1e-9 and saves a third of
the wall time. The two precursor treatments differ by 3.4e-4 at that step and the time
discretisation error is 4e-4, so the linear solver is three orders of magnitude away from being
what limits the answer.

Measured on 3D Langenbuch (`3D_Langenbuch/3D_Langenbuch_ds_fe2.prm`, degree 2, 21.5k unknowns,
`dt = 0.01`), per step on the first 200 steps:

| | before | after |
|---|---|---|
| assembly | 124 ms | 23 ms |
| linear solve + precursors | 357 ms | 216 ms |
| whole step | 489 ms | 242 ms |
| whole step, derived outer tolerance | | 184 ms |
| full 60 s transient (6000 steps), outer 1e-9 | 3090 s | 1464 s |
| full 60 s transient, derived outer 1e-6 | | 1004 s |

At 1e-9 the total power of the full run is identical before and after to 1.8e-10 at every step:
none of the restructuring changes the arithmetic of a step, only how much of it is redone.

`TimeNeutronSPN` gets the same treatment throughout, and one bug of its own: its outer tolerance
was never initialised, so unless `-tol_ksp` was passed the solve ran against whatever the member
held and every step hit the 400-iteration cap. Measured at a matched tolerance, so this is the
loop and not the bug, on 2D C5G7-TD SP3 (`examples/2D_C5G7-TD/c5g7_SP3_ref1_FE2.prm`, seven
groups, two moments, 116k unknowns per block, 14 blocks):

| per step | before | after |
|---|---|---|
| assembly | 16.5 s | 1.4 s |
| linear solve | 30.0 s | 30.0 s |
| whole step | 46.6 s | 31.7 s |

Assembly is now 5% of an SPN step and the solve is the rest, at 14 iterations. Because the inner
block tolerance also moved to 1e-3 the preconditioner differs, so the power agrees to 1.2e-7
rather than exactly. Adding the tolerance fix on top, 2D TWIGL SP3 goes from 230 s to 9.4 s.

Exact LU block solves and algebraic multigrid were both tried for the inner blocks and both lose:
the outer FGMRES count stays at 24 whatever the inner accuracy, because the group coupling that
block Gauss-Seidel leaves to the Krylov solver is what limits convergence, not the block solves.

The `Ramp` perturbation function (`Perturbation_Function = Ramp`, used by the 2D TWIGL examples
and the 1D seven-group tests) had been disabled behind an assertion; it is back, and the 24
seven-group transient tests it drives run again in `-t`, reproducing their recorded values to
5e-10 across all three original schemes.

### Noise solver knobs

A noise run solves one complex system, `(A - i*omega*B) dphi = S`, with a single outer FGMRES on a
shell matrix preconditioned by a shell PC whose apply does per-block inner solves. Profiling
2D C5G7 (`examples/2D_C5G7_NN/NN1.2/c5g7_ref1_FE2_DSP3.prm`, SP3, seven groups, 116k unknowns per
block) puts 87% of the run in that solve and 83% of the total inside the preconditioner apply, so
these three parameters are where the time goes.

| Parameter | Default | Meaning |
|---|---|---|
| `KSP_Noise_Tolerance` | `1e-6` | Relative residual of the outer FGMRES |
| `KSP_Noise_Block_Tolerance` | `1e-2` | Relative residual of the inner one-block solves |
| `PC_Noise_Block` | `ilu` | Preconditioner of those block solves: `ilu` or `amg` |

`KSP_Noise_Tolerance` is relative to the norm of the noise source. It used to be applied as an
absolute residual against a default of 1e-14, which made the effective accuracy depend on how the
source happened to be scaled. On 2D C5G7 the noise field stops moving below about 1e-6:

| `KSP_Noise_Tolerance` | Outer iterations | Noise solve |
|---|---|---|
| 1e-14 | 60 | 599 s |
| 1e-8  | 32 | 292 s |
| 1e-6  | 29 | 166 s |

`KSP_Noise_Block_Tolerance` does not have to be tight. The outer solver is FGMRES, which is
flexible, so the preconditioner may be inexact and may even vary between iterations. Going from
1e-5 to 1e-2 costs one extra outer iteration and saves about 20% of the apply. Below that the
preconditioner gets too weak and the outer count climbs, the same shape as `KSP_Tolerance` above.

`PC_Noise_Block = amg` puts BoomerAMG on the block solves instead of an incomplete factorisation.
It wins by 1.9x once the blocks are large (2D C5G7 at 116k unknowns per block: 166 s to 88 s) and
loses on small ones, where its setup is not amortised, so it is opt-in exactly like `gs-cgamg`.
The block solves take PETSc options under the `noiseblock_` prefix. All three are also settable at
run time as `-tol_ksp_noise`, `-tol_ksp_block` and `-pc_block`.

One energy group is a special case. Every Gauss-Seidel variant splits the complex system into its
real and imaginary halves and inverts the real diagonal block on its own, and with a single group
that block is the whole static operator `L - F/keff`, which `make_critical()` left singular by
construction. Its inverse amplifies by about 1e12 on `test/1D_noise_SPN_1g`; the Jacobi variants
live with that because each block is solved from the original source, while Gauss-Seidel feeds the
amplified first half into the second and squares it, leaving the outer FGMRES nothing to work
with. So a one-group run silently falls back from any Gauss-Seidel choice to `block_jacobi` and
says so. For more than one group the diagonal block is only the within-group part and none of this
applies.

`PC_Noise` selects the shell preconditioner itself. Of the eight names it accepts, `gauss_seidel`
(the default) is the fastest on every case measured; `block_jacobi` costs an order of magnitude
more. `gs_gs` is only implemented for two real blocks and `multilevel` only for Diffusion and SP1;
both refuse anything else rather than crashing. `PSSS` has no apply and reports as much. `psss_2x2`
needs `-alpha` set above zero.

The noise solve appends its convergence to the `.log`, after the block the static solver writes:

```
// Noise solver
 PC_Noise: gauss_seidel
 KSP_Noise_Tolerance: 1e-06 (relative residual)
 Outer FGMRES iterations: 29
 Final residual norm: 2.4858e-08
 Total inner block iterations: 1897
```

Companion files referenced from a `.prm`: `.xsec`/`.xs2g`/`.xml` cross sections
(`XSECS_Filename`), `.bar` rod movement (`Bar_Filename`), `.prec` precursors (`PREC_Filename`),
`.dyn.prm` + `.dxs` for noise, `.sta` saved static solution (`STA_Filename` / `Save_Static`),
`Reinit_File` for saving/loading transient state, and `.xs` tabulated cross sections against time
(`Read_XS_Filename`).

### Perturbation shapes

`Type_Perturbation` says *what* is perturbed and `Perturbation_Function` says *how it moves in
time*. The second only applies to the material-driven types (`Single_Material`,
`Flux_Distributed`, `Out_Of_Phase`, `Ramp_Two_Mats`); the others carry their own law.

| `Perturbation_Function` | What it does |
|---|---|
| `Constant` (default) | A step: the cross section named by `XS_Name` jumps by `Amplitude` at t > 0 and stays there. `Amplitude` is an absolute increment in the units of that cross section |
| `Ramp` | Linear, relative to the initial value: up with `Slope_Up` until `Cut_Time`, then down with `Slope_Down` |
| `Ramp_hex` | The 2D VVER-440 rod ejection and reinsertion. The thermal cross section falls from 0.118870 to 0.016917 over the first second, returns over the second, and is then held. Two groups only, and the endpoints are the benchmark's own absolute values |
| `Sinus` | A sinusoid at `Frequency`. Two forms: with `XS_Name = all` the whole `Amplitudes` list moves every cross section of one material, otherwise `Amplitude` moves the single named one |
| `Noise_7g`, `1D_UOX_FA` | The fixed values of their respective noise benchmarks |

`Sinus` with `XS_Name = all` takes `4 * n_groups - 1` amplitudes, listed group by group as
`Sigma_tr`, `Sigma_a`, `nuSigma_f` and then the scattering into the next group, which the last
group does not have. For two groups that is the seven-entry layout this perturbation has always
used, and it now generalises to any number of groups rather than refusing more than two.

Two `Type_Perturbation` values drive the whole reactor rather than a material list:

- `Random_XS` moves seven cross sections of every material (`sigma_r1`, `sigma_r2`, `sigma_s12`,
  `nu_sigma_f1`, `nu_sigma_f2`, `sigma_tr1`, `sigma_tr2`) by up to `XS_Perturbation_Fraction`,
  drawn once at the start and then held, so the transient is a randomised step. Two groups only.
  The seed is fixed, so the same input gives the same reactor twice. This is the same seven and
  the same bound that `ROMStatic` samples for its test configurations.
- `Read_XML_File` names the cross sections the reactor *ends* with, in an XML file given by
  `Read_XML_Filename`, and interpolates linearly to them from the ones it started with over the
  whole run, so at `Time_End` the state is exactly that file. `3D_Seaborg/blockage/` is the case
  this exists for.

`Type_Perturbation = Read_XS_File` drives a transient from that last one. It is two-group only, and
the file gives nine values per perturbed material and time, in the order
`sigma_tr1 sigma_a1 nu_sigma_f1 sigma_f1 sigma_12 sigma_tr2 sigma_a2 nu_sigma_f2 sigma_f2`:

```
N_Perturbed_Materials 1
Perturbed_Materials   2
N_Time_Steps          3
XSECS
Time 0.0
  2   4.67810e-01 1.17659e-02 ... 1.45865e-01
```

The solver interpolates linearly between consecutive `Time` entries, so the table has to span the
whole run; a `Time_End` past the last entry is refused rather than silently freezing the last
value. The reader used to be commented out of `init_transient()`, which made the whole perturbation
a no-op: the transient ran with unperturbed cross sections, the power stayed flat, and a
`Read_XS_Filename` pointing at a nonexistent file finished with status 0. `test/1D_read_xs_file/`
covers it.

### Command-line overrides

Most parameters can be overridden at run time via PETSc-style options parsed by
`get_*_from_options()` in `src/utils.cc`, without editing the `.prm`:

```bash
./femffusion.exe -f case.prm -solver_type bifpam -fe_degree 3 -n_eigenvalues 4 -out_file res.out
```

Roughly 70 such keys exist (`-transport`, `-transient`, `-n_refinements`, `-tol_eps`, `-tol_ksp`,
`-frequency`, `-dim_rom`, `-lupod_type`, `-print_matrices_matlab`, …). To find them all:
`grep -o '"-[a-z_0-9]*"' src/**/*.cc | sort -u`, or look at
`get_parameters_from_command_line()` in each solver.

## Conventions

- `AssertRelease(condition, message)` (`include/utils.h`) is the project's assertion — unlike
  deal.II's `Assert` it stays active in Release builds; use it for all user-input validation.
- `verbose_cout` / `cout` are `ConditionalOStream`s gated by the `-v` and `-s` flags.
- Reactor cases live both in `examples/` (curated, exercised by `run_examples.sh`) and in
  top-level `<dim>_<name>/` directories (working benchmark data, e.g. `3D_Seaborg/`,
  `2D_C5G7_noise/`). The `.prm` files under `examples/` and `test/` are the best reference for
  valid parameter combinations.
- `postprocess/` holds Python scripts for plotting and comparing results (`.out`, `.vtk`, MATLAB).
