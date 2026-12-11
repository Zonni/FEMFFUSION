/**
 * @file   matrix_operators_noise_spn.h
 * @brief  Class to handle complex block matrices.
 */

#ifndef MATFREE_OPERATORS_NOISE_SPN_H_
#define MATFREE_OPERATORS_NOISE_SPN_H_

#include <deal.II/base/quadrature_lib.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_accessor.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/dofs/dof_renumbering.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>
//#include <deal.II/fe/fe_data.h>

#include <deal.II/distributed/shared_tria.h>

#include <deal.II/numerics/vector_tools.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/error_estimator.h>

#include <deal.II/lac/vector.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/block_vector.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/diagonal_matrix.h>

#include <deal.II/meshworker/dof_info.h>
#include <deal.II/meshworker/integration_info.h>
#include <deal.II/meshworker/assembler.h>
#include <deal.II/meshworker/loop.h>

#include <deal.II/integrators/laplace.h>

#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/matrix_free/fe_evaluation.h>

#include <vector>
#include <map>
#include <typeinfo>
#include <string>

#include <iostream>
#include <fstream>
#include <sstream>

#include "../io/materials.h"
#include "../noise/complex_perturbation.h"
#include "matrix_operators_base.h"
#include "matrix_operators_complex_base.h"
#include "matrix_operators_free.h"
#include "matrix_operators_noise_diff.h"

using namespace dealii;
typedef LinearAlgebra::distributed::Vector<double> ParallelVector;

/**
 * @brief Calculate the precursors factor depending on a materials
 */
void calculate_precursors_factor_spn (
  const unsigned int mat_id,
  const Materials &materials,
  const double &omega,
  std::vector<complex> &prec_factor);

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

template <int dim, int n_fe_degree>
  class NoiseAMatrixSPN : public TransportMatrixComplexBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor
     */
    NoiseAMatrixSPN (
      const MPI_Comm &_comm,
      const DoFHandler<dim> &dh,
      const AffineConstraints<double> &constraints);

    /**
     * @brief Allocate and assemble the complex SPN noise operator A(omega) for
     *        this @p materials, complex perturbation @p pert and boundary
     *        configuration.
     */
    void reinit (
      const Materials &materials,
      const ComplexPerturbation &pert,
      const unsigned int n_moments,
      const std::vector<unsigned int> &boundary_conditions,
      const std::vector<double> &albedo_factors,
      const MatrixFreeType &matrix_free_type = non_diagonal);

    /**
     * @brief Assemble a single term of the affine decomposition of A(omega),
     *        always as full_allocated PETSc blocks.
     *
     *   A(omega) = A_0 + i*omega*A_v + sum_p theta_p(omega) * A_p,
     *   theta_p(omega) = lambda_p / (lambda_p + i*omega)
     *
     * @p term 0 is A_0 (leakage, Marshak boundary, removal, scattering and
     * prompt fission), 1 is A_v (the 1/v term, with its moment coupling) and
     * 2+p is A_p = -beta_p*chi_d,p*nuSigma_f. Every term has real
     * coefficients; the complex weights are applied by the caller. Needs
     * lambda_p to be the same in every material.
     */
    void reinit_affine_term (
      const Materials &materials,
      const ComplexPerturbation &pert,
      const unsigned int n_moments,
      const std::vector<unsigned int> &boundary_conditions,
      const std::vector<double> &albedo_factors,
      const int term);

    /**
     * @brief Map an (energy group, SPN moment) pair to its block index,
     *        n_moments * group + moment.
     */
    unsigned int gm_to_b (
      const unsigned int group,
      const unsigned int moment) const;

    /**
     * @brief Bytes held by this operator, real and imaginary blocks included.
     */
    std::size_t memory_consumption () const;

    void clear ();

    dealii::MatrixFree<dim, double> matfree_data;

    std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_real;
    std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_imag;

    std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_grad;
    std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_val;
    std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_bound;

    // Easy access to problem structures
    const Triangulation<dim> &tria;
    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    private:

    unsigned int n_moments;
    unsigned int n_groups;
    // Term of the affine decomposition being assembled, -1 for all of A(omega)
    int affine_term = -1;


    /**
     * @brief non_diagonal setup: assemble only the diagonal blocks, keep the
     *        coupling blocks matrix-free.
     */
    void reinit_non_diagonal (
      const Materials &materials,
      const ComplexPerturbation &pert,
      const std::vector<unsigned int> &boundary_conditions,
      const std::vector<double> &albedo_factors);

    /**
     * @Calculate A factor
     */
    void calculate_A_factor (
      const unsigned int mat_id,
      const Materials &materials,
      const ComplexPerturbation &pert,
      std::vector<std::vector<std::vector<std::vector<complex> > > > &A_factor);

    /**
     * @brief full_matrixfree setup: keep every block matrix-free.
     */
    void reinit_full_matrixfree (
      const Materials &materials,
      const ComplexPerturbation &pert,
      const std::vector<unsigned int> &boundary_conditions,
      const std::vector<double> &albedo_factors);

    /**
     * @brief Assemble every block of the SPN A(omega) as a PETSc sparse matrix.
     *
     * The SPN transport and moment coupling, plus the frequency term i*omega/v on
     * the diagonal; stored in the equivalent real form described in
     * TransportMatrixComplexBase::is_block_real().
     */
    void assemble_full_matrices (
      const Materials &materials,
      const ComplexPerturbation &pert,
      const std::vector<unsigned int> &boundary_conditions,
      const std::vector<double> &albedo_factors);

    /**
     * @brief Assemble only the diagonal blocks of the SPN A(omega).
     */
    void assemble_diagonal_matrices (
      const Materials &materials,
      const ComplexPerturbation &pert,
      const std::vector<unsigned int> &boundary_conditions,
      const std::vector<double> &albedo_factors);

  };

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Right-hand-side operator of the SPN frequency-domain noise problem.
 *
 * As NoiseBMatrix, indexed over (group, moment) blocks.
 */
template <int dim, int n_fe_degree>
  class NoiseBMatrixSPN : public MassMatrixComplexBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
     * It stores references to this objects
     */
    NoiseBMatrixSPN (
      const MPI_Comm &comm,
      const DoFHandler<dim> &dof_handler,
      const AffineConstraints<double> &constraints);

    /**
     * @Calculate B factor
     */
    void calculate_B_factor (
      const unsigned int mat_id,
      const unsigned int pert_id,
      const Materials &materials,
      const ComplexPerturbation &pert,
      std::vector<std::vector<std::vector<std::vector<complex> > > > &B_factor);

    /**
     * @brief Allocate and assemble the matrix associated to this materials and fission
     * cross sections.
     */
    void reinit (const Materials &materials,
      const ComplexPerturbation &pert,
      const unsigned int n_moments,
      const MatrixFreeType &matrix_free_type = non_diagonal);

    /**
     * @brief
     */
    std::size_t memory_consumption () const;

    void clear ();

    dealii::MatrixFree<dim, double> matfree_data;

    private:

    unsigned int n_moments;
    unsigned int n_groups;

    /**
     * @brief Map an (energy group, SPN moment) pair to its block index,
     *        n_moments * group + moment.
     */
    unsigned int gm_to_b (
      const unsigned int group,
      const unsigned int moment) const;

    /**
     * @brief
     */
    void assemble_full_rhs_cell_wise (
      const Materials &materials,
      const ComplexPerturbation &pert);

    /**
     * @brief Assemble the noise source contributed by a vibrating boundary between
     *        two materials, integrating over the faces that move.
     */
    void assemble_full_rhs_borders (
      const Materials &materials,
      const ComplexPerturbation &pert);

    /**
     * @brief As assemble_full_rhs_borders(), for hexagonal geometries.
     */
    void assemble_full_rhs_bordershex (
      const Materials &materials,
      const ComplexPerturbation &pert);

    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_real;
    std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_imag;
  };
#endif /* MATFREE_OPERATORS_NOISE_SPN_H_ */
