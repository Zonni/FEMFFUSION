/*
 * @file   rom_noise.h
 * @brief  Reduced-basis model of the frequency-domain noise problem,
 *         parametrised by the frequency, by the fuel assembly the perturbation
 *         sits in, or by both.
 */

#ifndef ROM_NOISE_H_
#define ROM_NOISE_H_

#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/timer.h>
#include <deal.II/base/conditional_ostream.h>

#include <deal.II/lac/vector.h>
#include <deal.II/lac/lapack_full_matrix.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/petsc_block_vector.h>

#include <complex>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "../static_diffusion.h"
#include "../static_spn.h"
#include "../noise/noise_diffusion.h"
#include "../noise/noise_spn.h"
#include "../matrix_operators/matrix_operators_noise_diff.h"
#include "../matrix_operators/matrix_operators_noise_spn.h"

using namespace dealii;

/**
 * @brief Reduced-basis model of the noise equation.
 *
 * The noise operator is affine in the frequency,
 *
 *   A(omega) = A_0 + i*omega*A_v + sum_p theta_p(omega)*A_p,
 *   theta_p = lambda_p / (lambda_p + i*omega),
 *
 * so once a basis V is fixed every term is projected once and a query at a new
 * frequency is a dense solve of the size of the basis, which never touches the
 * mesh. The source S = B*phi_0 does not depend on the frequency when the
 * perturbation leaves nuSigma_f alone.
 *
 * ROM_Noise_Parameter chooses what the model is a function of:
 *  - frequency: the source is split into one direction per energy group, and
 *    the basis spans any combination of them over the frequency range. The
 *    source is the whole perturbation of the .dxs, or only the part of it in
 *    the assembly ROM_Perturbed_Assembly.
 *  - location: the frequency is fixed at the one of DYN_Filename and the
 *    parameter is which fissile assembly carries the perturbation. Every
 *    assembly has its own source, the .dxs restricted to its cells.
 *  - joint: both, the assembly and the frequency.
 *
 * In location and joint the training assemblies are chosen by each rule of
 * ROM_Noise_Location_Sampling: a Latin hypercube on the core box mapped to
 * the nearest unused assembly (lhs), a weak greedy on the residual (greedy),
 * or evenly spaced over the list (uniform).
 *
 * Complex vectors are stored split, block 2b the real and 2b+1 the imaginary
 * part of block b, which is group g in diffusion and (g, moment m) in SPN.
 * Errors are measured on the scalar flux noise. The basis is real and closed
 * under multiplication by i (every snapshot u enters together with i*u), which
 * makes the real Galerkin projection of the split system the complex Galerkin
 * projection. It is kept as a dense column-major matrix, so the projections
 * and the lifts are BLAS products.
 *
 * run() measures the reduced model against full-order solves and appends the
 * tables to the .out file.
 */
template <int dim, int n_fe_degree>
  class ROMNoise
  {
    public:

    ROMNoise (
      ParameterHandler &prm,
      StaticDiffusion<dim, n_fe_degree> &static_problem,
      const bool verbose,
      const bool silent);

    ROMNoise (
      ParameterHandler &prm,
      StaticSPN<dim, n_fe_degree> &static_problem,
      const bool verbose,
      const bool silent);

    void run ();

    // Results for the test suite: errors of the last basis measured (the last
    // rule and number of snapshots in frequency mode, the last entry of
    // ROM_Noise_Location_K_List otherwise)
    double mean_rel_error = 0.0;
    double max_rel_error = 0.0;
    double affine_check = 0.0;
    // Location and joint: the assembly sources summed against the whole .dxs
    // source, and the largest error at a training point
    double source_check = 0.0;
    double max_rel_error_trained = 0.0;

    private:

    typedef std::complex<double> complex;
    typedef PETScWrappers::MPI::BlockVector BlockVector;

    /** A reduced model: basis, projected affine terms and projected sources */
    struct ReducedModel
    {
      // Basis, n_total x m, column-major
      unsigned int m = 0;
      std::vector<double> V;
      std::vector<double> singular_values;
      std::vector<LAPACKFullMatrix<double> > P, Q;
      std::vector<Vector<double> > b;
      double time_offline = 0.0;
    };

    void read_parameters (ParameterHandler &prm);

    // The three studies
    void run_frequency ();
    void run_location ();
    void run_joint ();

    // Sources
    void build_sources ();
    void map_assemblies ();
    // Source of every assembly the .dxs perturbs, keyed by assembly
    void assemble_assembly_sources (std::map<unsigned int, BlockVector> &src_assembly);
    std::vector<unsigned int> training_locations (const unsigned int k) const;
    std::vector<unsigned int> lhs_locations (const unsigned int k) const;
    unsigned int central_location () const;
    std::vector<unsigned int> location_k_targets () const;
    // Relative residual ||S_a - A(freq) V y_a|| / ||S_a|| of every location
    // not in @p skip (0 for those in it)
    std::vector<double> location_residuals (const ReducedModel &model,
      const double freq,
      const std::vector<bool> &skip);

    // What differs between the diffusion and the SPN solvers
    unsigned int solve_fom (const double freq,
      const BlockVector &rhs,
      BlockVector &u);
    TransportMatrixComplexBase<dim, n_fe_degree>& assemble_A (const double freq);
    void clear_A ();

    // Full-order solutions for every source direction at a frequency
    void fom_solutions (const double freq, std::vector<BlockVector> &u);
    void fom_solution (const double freq, const unsigned int i, BlockVector &u);
    void snapshots_at (const double freq, std::vector<BlockVector> &u);

    void build_basis (const std::vector<const BlockVector*> &snaps,
      ReducedModel &model);
    void project_affine_terms (ReducedModel &model);

    // Coefficient of every affine term at freq
    std::vector<complex> affine_coefficients (const double freq) const;
    // Reduced solve at freq for every source, or for the sources in @p subset;
    // time per query of one source
    void rom_solve (const ReducedModel &model,
      const double freq,
      std::vector<Vector<double> > &y,
      double *time_query = nullptr,
      const std::vector<unsigned int> *subset = nullptr) const;
    void lift (const ReducedModel &model,
      const Vector<double> &y,
      BlockVector &u) const;
    // Relative errors of V*y[i] against u[i], one per source
    std::vector<double> rel_errors (const ReducedModel &model,
      const std::vector<Vector<double> > &y,
      const std::vector<BlockVector> &u) const;
    // Relative errors of the projection V V^T u[i] against u[i]
    std::vector<double> best_errors (const ReducedModel &model,
      const std::vector<BlockVector> &u) const;

    // Relative errors against the full-order test set: per test frequency and
    // source direction, and per test frequency for the whole source
    void test_errors (const ReducedModel &model,
      std::vector<std::vector<double> > &err,
      std::vector<double> &err_total,
      double &time_online,
      double &time_query) const;
    double check_affine (const ReducedModel &model, const double freq);
    double greedy_indicator (const ReducedModel &model, const double freq);

    void assemble_mass_matrix ();
    // L2 norm of the scalar flux of a split complex field
    double norm_M (const BlockVector &u) const;
    static void apply_J (const BlockVector &src, BlockVector &dst);
    void apply_J (double *x) const;

    // Dense columns
    void to_array (const BlockVector &u, double *x) const;
    void from_array (const double *x, BlockVector &u) const;

    std::vector<double> log_grid (const unsigned int n) const;
    std::vector<double> chebyshev_grid (const unsigned int n) const;

    ConditionalOStream cout;
    std::unique_ptr<NoiseDiffusion<dim, n_fe_degree> > noise_diff;
    std::unique_ptr<NoiseSPN<dim, n_fe_degree> > noise_spn;
    Materials *materials = nullptr;
    ComplexPerturbation *pert = nullptr;
    MPI_Comm comm;
    const DoFHandler<dim> *dof_handler = nullptr;
    unsigned int n_groups = 0;
    unsigned int n_moments = 1;
    unsigned int n_blocks = 0;
    unsigned int n_dofs = 0;
    unsigned int n_total = 0;
    std::string out_file;
    std::string transport;
    double tol_ksp_noise = 0.0;
    // Storage of the full-order operator, -matrixfree_type_A as in the noise run
    MatrixFreeType matrixfree_type_A = non_diagonal;
    // Scalar flux of group g = sum_m phi_coeff[m] * u_(g,m)
    std::vector<double> phi_coeff;

    // Parameters
    std::string parameter;
    std::vector<unsigned int> perturbed_assembly;
    std::vector<unsigned int> loc_k_list;
    std::vector<std::string> loc_rules;
    unsigned int greedy_batch = 1;
    unsigned int n_test_loc = 0;
    unsigned int joint_k_freq = 8;
    std::vector<std::string> rules;
    std::vector<unsigned int> k_list;
    unsigned int k_show;
    unsigned int n_test;
    unsigned int n_train;
    double freq_min, freq_max;
    double epsilon_sv;

    // Assemblies (the cell user index: an assembly of a Rectangular map, a pin
    // of a Composed lattice): map position and centre of every one, and the
    // ones the .dxs perturbs, which are the candidate locations, ordered
    // column-major on the map
    std::vector<unsigned int> assembly_row, assembly_col;
    std::vector<std::vector<double> > assembly_centre;
    std::vector<unsigned int> loc_assembly;
    // Centre of every candidate location, and the box of the mesh
    std::vector<std::vector<double> > loc_centre;
    std::vector<double> core_min, core_size;

    // Source directions: groups whose source is not zero (frequency), or one
    // per candidate location (location and joint)
    std::vector<unsigned int> src_groups;
    std::vector<BlockVector> sources;
    unsigned int n_terms;
    std::vector<double> lambda;

    // Full-order test set
    std::vector<double> test_freqs;
    std::vector<std::vector<BlockVector> > u_test;
    std::vector<double> norm_test_total;
    std::vector<std::vector<double> > norm_test;
    double time_fom_solve = 0.0;
    unsigned int n_fom_solves = 0;
    unsigned int n_fom_its = 0;

    PETScWrappers::MPI::SparseMatrix mass;
    Timer timer;
  };

#endif /* ROM_NOISE_H_ */
