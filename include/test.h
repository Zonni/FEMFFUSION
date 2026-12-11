/**
 * @file   test.h
 * @brief  Automated Testing of the program in some  defined inputs.
 */

#ifndef TEST_H
#define TEST_H

using namespace dealii;

/**
 *  @brief Run all tests.
 */
int
run_tests ();

/**
 *  @brief Run a lambda modes test, only keff is checked.
 */
void
test_keff_problem (const std::string &input_file,
  const double keff,
  const double tol = 2e-5);

/**
 *  @brief Run a static 1D problem whose Output_Filename lies in a subfolder of
 *  folder, after removing folder, and check the eigenvalue in its output file.
 */
void
test_output_folder (const std::string &input_file,
  const std::string &folder,
  const double keff,
  const double tol = 2e-5);

/**
 *  @brief Test the power and the flux per cell of a static Full SPN problem with
 *  one material: in every mode and every cell, sum_g sigma_f,g phi_g must be the
 *  power. In every mode, the first cell with power must be positive, the mean
 *  absolute power must be 1, the flux of each group and cell must be the mean
 *  of the nodal flux over the cell, and in 1D SP1 the current must have the
 *  sign of its mode. If flux is not empty, the flux of group g of the first
 *  mode must be flux[g] in every cell.
 */
template <int dim, int n_fe_degree>
  void test_full_spn_per_cell (
    const std::string &input_file,
    const std::vector<double> &flux = std::vector<double>(),
    const double tol = 1e-8);

/*
 * @brief
 */
void
test_power_evolution (const std::string &input_file,
  const std::vector<double> &power,
  const double tol = 1e-4);

/*
 *  @brief Test the power per assembly of a time dependent problem after its
 *  last time step.
 */
template <int dim, int n_fe_degree>
  void test_time_power_per_assembly (
    const std::string &input_file,
    const double assembly_volume,
    const double tol = 1e-8);

/*
 *  @brief Test noise problem through the mean and the l2 norm of the delta_phi.
 */
void test_noise_problem (
  const std::string &input_file,
  const double ref_l2norm_delta_phi,
  const double tol = 1e-2);

/*
 *  @brief Test the noise per cell of a diffusion noise problem: in every cell,
 *  the noise of group g over the static flux of group g must be rho[g].
 */
template <int dim, int n_fe_degree>
  void test_noise_per_cell (
    const std::string &input_file,
    const std::vector<std::complex<double> > &rho,
    const double tol = 1e-6);

/**
 * @brief
 */
void chek_output_vector (
  const std::string &output_file,
  const std::string &headline,
  const std::vector<double> &vector_correct,
  const unsigned int n_lines = 1,
  const double tol = 1e-4);

/**
 *  @brief Test the .vtk output of a static 1D Full SPN problem with linear
 *  elements, unrefined cells and Out_Refinements 1: in every mode and group, the
 *  mean of the two nodal flux values of a cell and the .vtk flux of the cell must
 *  be the flux of the cell computed by the problem.
 */
void test_full_spn_vtk_modes (const std::string &input_file,
  const double tol = 1e-4);

/**
 *  @brief Test the zero-flux faces of a static 1D Full SPN problem through the
 *  .vtk output of the run of input_file just made: in every mode and group, the
 *  nodal flux at a face with boundary condition 0 must be at most tol times the
 *  largest absolute flux of the mode in any group.
 */
void test_full_spn_zero_flux_faces (const std::string &input_file,
  const double tol = 1e-5);

/**
 * @brief test_sum_vector()
 */
void test_sum_vector ();

/**
 * @brief test_compute_eigenvalues()
 */
void test_compute_eigenvalues ();

/**
 * @brief  test_lower_case()
 */
void test_lower_case ();

/**
 * @brief Unit test of the copy_to_Vec() / copy_to_BlockVector() helpers.
 */
void test_copy_to ();
/**
 * @brief test_round
 */
void test_round ();

/**
 * @brief Run @p input_file on @p n_procs MPI processes and check the resulting
 *        k-effective.
 *
 * The suite itself runs on a single process, so this shells out to mpirun and
 * reads the eigenvalue back from the generated .out file. It is skipped when
 * mpirun is unavailable or when the suite is already running in parallel.
 */
void test_keff_problem_mpi (const std::string &input_file,
  const double reference_keff,
  const unsigned int n_procs = 2,
  const double tol = 2e-5);

/**
 * run_tests
 */
void run_tests_utils ();

/**
 * @brief Run a ROM_Noise problem and check the reduced model against the full
 *        order one: the largest relative L2 error over the test points of the
 *        last basis, and the affine reduced operator against the projection of
 *        A(omega). When the sources are built per assembly, also that they add
 *        up to the source of the whole perturbation, and in the location and
 *        joint studies that every training point is reproduced.
 */
void test_rom_noise (const std::string &input_file,
  const double max_rel_error,
  const double max_affine_check = 1e-12);

/**
 * @brief Run a ROM_Static problem end to end and check that the reduced model
 *        reproduces the full order one it is built from.
 *
 * ROMStatic solves N_Test randomly perturbed configurations both ways and
 * measures the difference; this asserts that difference stays inside
 * @p max_delta_keff_pcm (k-effective, pcm) and @p max_rms_phi (flux, %).
 */
void test_rom_static (const std::string &input_file,
  const double max_delta_keff_pcm,
  const double max_rms_phi);

/**
 * @brief Run a ROM_Transient problem end to end and compare its power
 *        evolution against @p ref_power.
 *
 * Covers the whole reduced-order pipeline: snapshots, basis, reduced
 * operators and the time integration on top of them.
 */
void test_rom_power_evolution (const std::string &input_file,
  const std::vector<double> &ref_power,
  const double tol = 1e-4);

/*
 * @brief Run a 1D SPN time dependent problem (FE_Degree 2), only the last
 * power is checked. With full_matrixfree_time, the time steps use the
 * full_matrixfree time operator and the diagonal preconditioner.
 */
void
test_power_evolution_spn (const std::string &input_file,
  const double power,
  const double tol = 1e-8,
  const bool full_matrixfree_time = false);

#endif

