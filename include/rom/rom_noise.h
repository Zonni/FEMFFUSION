/*
 * @file   rom_noise.h
 * @brief  Reduced-basis model of the frequency-domain diffusion noise problem,
 *         parametrised by the frequency and the energy group of the source.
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
 * @brief Reduced-basis model of the diffusion noise equation over frequency.
 *
 * The noise operator is affine in the frequency,
 *
 *   A(omega) = A_0 + i*omega*A_v + sum_p theta_p(omega)*A_p,
 *   theta_p = lambda_p / (lambda_p + i*omega),
 *
 * so once a basis V is fixed every term is projected once and a query at a new
 * frequency is a dense solve of the size of the basis, which never touches the
 * mesh. The source S = B*phi_0 does not depend on the frequency when the
 * perturbation leaves nuSigma_f alone, and it is split into one direction per
 * energy group; a basis built from all of them spans any combination.
 *
 * It drives the diffusion or the SPN noise solver, whichever static problem it
 * is given. Complex vectors are stored split, block 2b the real and 2b+1 the
 * imaginary part of block b, which is group g in diffusion and (g, moment m)
 * in SPN. Errors are measured on the scalar flux noise. The basis is real and closed under multiplication by i
 * (every snapshot u enters together with i*u), which makes the real Galerkin
 * projection of the split system the complex Galerkin projection.
 *
 * run() measures the reduced model against full-order solves over N_Test
 * log-spaced frequencies, for each snapshot-frequency rule and basis size
 * requested, and appends the tables to the .out file.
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

    // Results of the last rule and number of snapshot frequencies, for the test suite
    double mean_rel_error = 0.0;
    double max_rel_error = 0.0;
    double affine_check = 0.0;

    private:

    typedef std::complex<double> complex;
    typedef PETScWrappers::MPI::BlockVector BlockVector;

    /** A reduced model: basis, projected affine terms and projected sources */
    struct ReducedModel
    {
      std::vector<BlockVector> V;
      std::vector<double> singular_values;
      std::vector<LAPACKFullMatrix<double> > P, Q;
      std::vector<Vector<double> > b;
    };

    void read_parameters (ParameterHandler &prm);

    // What differs between the diffusion and the SPN solvers
    unsigned int solve_fom (const double freq,
      const BlockVector &rhs,
      BlockVector &u);
    TransportMatrixComplexBase<dim, n_fe_degree>& assemble_A (const double freq);
    void clear_A ();
    template <class Operator>
    void project_term (Operator &Ak, const unsigned int k, ReducedModel &model);

    // Full-order solutions for every source direction at a frequency
    void fom_solutions (const double freq, std::vector<BlockVector> &u);
    void snapshots_at (const double freq, std::vector<BlockVector> &u);

    void build_basis (const std::vector<BlockVector> &snaps, ReducedModel &model);
    void project_affine_terms (ReducedModel &model);

    // Coefficient of every affine term at freq
    std::vector<complex> affine_coefficients (const double freq) const;
    void rom_solve (const ReducedModel &model,
      const double freq,
      std::vector<Vector<double> > &y) const;
    void lift (const ReducedModel &model,
      const Vector<double> &y,
      BlockVector &u) const;

    // Relative errors against the full-order test set: per test frequency and
    // source direction, and per test frequency for the whole source
    void test_errors (const ReducedModel &model,
      std::vector<std::vector<double> > &err,
      std::vector<double> &err_total,
      double &time_online) const;
    double check_affine (const ReducedModel &model, const double freq);
    double greedy_indicator (const ReducedModel &model, const double freq);

    void assemble_mass_matrix ();
    // L2 norm of the scalar flux of a split complex field
    double norm_M (const BlockVector &u) const;
    static void apply_J (const BlockVector &src, BlockVector &dst);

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
    std::string out_file;
    std::string transport;
    double tol_ksp_noise = 0.0;
    // Storage of the full-order operator, -matrixfree_type_A as in the noise run
    MatrixFreeType matrixfree_type_A = non_diagonal;
    // Scalar flux of group g = sum_m phi_coeff[m] * u_(g,m)
    std::vector<double> phi_coeff;

    // Parameters
    std::vector<std::string> rules;
    std::vector<unsigned int> k_list;
    unsigned int k_show;
    unsigned int n_test;
    unsigned int n_train;
    double freq_min, freq_max;
    double epsilon_sv;

    // Source directions: groups whose source is not zero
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
