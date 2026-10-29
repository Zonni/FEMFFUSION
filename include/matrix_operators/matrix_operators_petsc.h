/**
 * @file   matrix_operators.h
 * @brief  Class to handle block matrices.
 */

#ifndef MATFREE_OPERATORS_H_
#define MATFREE_OPERATORS_H_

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
#include <deal.II/lac/la_parallel_vector.h>
#include <deal.II/lac/la_parallel_block_vector.h>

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
#include "matrix_operators_base.h"
#include "matrix_operators_free.h"

using namespace dealii;
typedef LinearAlgebra::distributed::Vector<double> ParallelVector;

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

template <int dim, int n_fe_degree>
  class TransportMatrix : public TransportMatrixBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor
     */
    TransportMatrix (
      const MPI_Comm& _comm,
      const DoFHandler<dim> &dh,
      const AffineConstraints<double> &constraints);

    /**
     * @brief Allocate and assemble the transport (L) operator for this @p materials
     *        and boundary configuration, in whichever MatrixFreeType was selected.
     *        Dispatches to assemble_full_matrices(), reinit_non_diagonal() or
     *        reinit_full_matrixfree().
     */
    void reinit (
      const Materials &materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors,
      const MatrixFreeType & matrix_free_type = non_diagonal);

    /**
     * @brief Bytes held by this operator: the sparsity pattern, the allocated
     *        blocks and the matrix-free data, depending on the MatrixFreeType.
     */
    std::size_t memory_consumption () const;

    void clear();

    dealii::MatrixFree<dim, double> matfree_data;

    std::vector<std::vector<Vector<double> > > coeffs;
    std::vector<Vector<double>  > coeffs_grad;
    std::vector<Vector<double>  > coeffs_val;
    std::vector<Vector<double>  > coeffs_bound;

    // Easy access to problem structures
    const Triangulation<dim> &tria;
    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    protected:
    /**
     * @brief non_diagonal setup: assemble only the diagonal (within-group) blocks
     *        as sparse matrices and keep the off-diagonal scattering blocks as
     *        matrix-free mass operators.
     */
    void reinit_non_diagonal (
      const Materials &materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);

    /**
     * @brief full_matrixfree setup: build the deal.II MatrixFree data and keep
     *        every block, diagonal included, as a matrix-free operator.
     */
    void reinit_full_matrixfree (
      const Materials &materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);

    /**
     * @brief full_allocated setup: assemble every block as a PETSc sparse matrix.
     *        Diagonal blocks get D*grad(phi_i).grad(phi_j) + sigma_r*phi_i*phi_j
     *        plus the albedo/vacuum boundary term; off-diagonal block (gi, gj)
     *        gets -sigma_s(gj -> gi).
     */
    void assemble_full_matrices (
      const Materials & materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);

    /**
     * @brief Assemble only the diagonal (within-group) blocks as sparse matrices,
     *        leaving the off-diagonal scattering to the matrix-free path.
     */
    void assemble_diagonal_matrices (
      const Materials & materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);



  };

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

template <int dim, int n_fe_degree>
  class LeackageMatrix : public TransportMatrixBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor
     */
  LeackageMatrix (
      const MPI_Comm& _comm,
      const DoFHandler<dim> &dh,
      const AffineConstraints<double> &constraints);

    /**
     * @brief Allocate and assemble the leakage operator for this @p materials and
     *        boundary configuration.
     */
    void reinit (
      const Materials &materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors,
      const MatrixFreeType & matrix_free_type = non_diagonal);

    /**
     * @brief Bytes held by this operator (see TransportMatrix::memory_consumption()).
     */
    std::size_t memory_consumption () const;

    void clear();

    dealii::MatrixFree<dim, double> matfree_data;

    // Easy access to problem structures
    const Triangulation<dim> &tria;
    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    protected:

    /**
     * @brief full_matrixfree setup for the leakage operator.
     */
    void reinit_full_matrixfree (
      const Materials &materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);

    /**
     * @brief Assemble the diagonal blocks D*grad(phi_i).grad(phi_j)
     *        + sigma_r*phi_i*phi_j plus the boundary term. Unlike TransportMatrix
     *        this operator is block-diagonal: the group-to-group scattering is
     *        carried by GammaMatrix on the right-hand side instead.
     */
    void assemble_full_matrices (
      const Materials & materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);


    std::vector<std::vector<Vector<double> > > coeffs;
    std::vector<Vector<double>  > coeffs_val;
    std::vector<Vector<double>  > coeffs_grad;


  };

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

template <int dim, int n_fe_degree>
  class AlphaMatrix : public TransportMatrixBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor
     */
      AlphaMatrix (
      const MPI_Comm& _comm,
      const DoFHandler<dim> &dh,
      const AffineConstraints<double> &constraints);

    /**
     * @brief Allocate and assemble the alpha-mode operator for this @p materials
     *        and boundary configuration.
     */
    void reinit (
      const Materials &materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors,
      const MatrixFreeType & matrix_free_type = non_diagonal);

    /**
     * @brief Bytes held by this operator (see TransportMatrix::memory_consumption()).
     */
    std::size_t memory_consumption () const;

    void clear();

    dealii::MatrixFree<dim, double> matfree_data;

    // Easy access to problem structures
    const Triangulation<dim> &tria;
    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    protected:
    /**
     * @brief non_diagonal setup for the alpha-mode operator.
     */
    void reinit_non_diagonal (
      const Materials &materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);

    /**
     * @brief full_matrixfree setup for the alpha-mode operator.
     */
    void reinit_full_matrixfree (
      const Materials &materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);

    /**
     * @brief Assemble the alpha-mode operator: the negated transport operator plus
     *        the fission term, -D*grad(phi_i).grad(phi_j)
     *        + (nu_sigma_f - sigma_r)*phi_i*phi_j, with the boundary term added.
     *        Solving against VelocityMatrix then gives the alpha eigenvalues.
     */
    void assemble_full_matrices (
      const Materials & materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);

    /**
     * @brief Assemble only the diagonal blocks of the alpha-mode operator.
     */
    void assemble_diagonal_matrices (
      const Materials & materials,
      const std::vector<unsigned int>& boundary_conditions,
      const std::vector<double>& albedo_factors);

    std::vector<std::vector<Vector<double> > > coeffs;
    std::vector<Vector<double>  > coeffs_val;
    std::vector<Vector<double>  > coeffs_grad;

  };

/**
 * @brief Fission operator M of the L*phi = (1/keff) * M*phi eigenproblem.
 *
 * Block (gi, gj) is chi(gi) * nu_sigma_f(gj), i.e. neutrons produced by fissions
 * induced in group gj and born in group gi.
 */
template <int dim, int n_fe_degree>
  class FisionMatrix : public FisionMatrixBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
     * It stores references to this objects
     */
    FisionMatrix (
      const MPI_Comm& comm,
      const DoFHandler<dim> & dof_handler,
      const AffineConstraints<double> & constraints);

    /**
     * @brief Allocate and assemble the matrix associated to this materials and fission
     * cross sections.
     */
    void reinit (const Materials & materials,
      const MatrixFreeType & matrix_free_type = non_diagonal);

    /**
     * @brief
     */
    std::size_t memory_consumption () const;

    void clear();

    dealii::MatrixFree<dim, double> matfree_data;

    protected:

    /**
     * @brief
     */
    void assemble_full_matrices (const Materials &materials);

    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    std::vector<std::vector<Vector<double> > > coeffs;
  };

/**
 * @brief Prompt part of the fission operator, chi * (1 - beta) * nu_sigma_f.
 *
 * Used by the time-dependent and noise solvers, where the delayed fraction beta
 * is carried separately by SpectraBetaFission and the precursor equations.
 */
template <int dim, int n_fe_degree>
  class FisionDelayedMatrix : public FisionMatrixBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
     * It stores references to this objects
     */
	FisionDelayedMatrix (
      const MPI_Comm& comm,
      const DoFHandler<dim> & dof_handler,
      const AffineConstraints<double> & constraints);

    /**
     * @brief Allocate and assemble the matrix associated to this materials and fission
     * cross sections.
     */
    void reinit (const Materials & materials,
      const MatrixFreeType & matrix_free_type = non_diagonal);

    /**
     * @brief
     */
    std::size_t memory_consumption () const;

    void clear();

    dealii::MatrixFree<dim, double> matfree_data;

    protected:

    /**
     * @brief
     */
    void assemble_full_matrices (const Materials &materials);

    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    std::vector<std::vector<Vector<double> > > coeffs;
  };

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Right-hand-side operator of the gamma-mode eigenproblem.
 *
 * Block (gi, gj) collects both production channels,
 * chi(gi) * nu_sigma_f(gj) + sigma_s(gj -> gi), so that the scattering that
 * LeackageMatrix leaves out appears here instead.
 */
template <int dim, int n_fe_degree>
  class GammaMatrix : public FisionMatrixBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
     * It stores references to this objects
     */
     GammaMatrix (
      const MPI_Comm& comm,
      const DoFHandler<dim> & dof_handler,
      const AffineConstraints<double> & constraints);

    /**
     * @brief Allocate and assemble the matrix associated to this materials and fission
     * cross sections.
     */
    void reinit (const Materials & materials,
      const MatrixFreeType & matrix_free_type = non_diagonal);

    /**
     * @brief
     */
    std::size_t memory_consumption () const;

    void clear();

    dealii::MatrixFree<dim, double> matfree_data;

    protected:

    /**
     * @brief
     */
    void assemble_full_matrices (const Materials &materials);

    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    std::vector<std::vector<Vector<double> > > coeffs;
  };

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Plain mass matrix, block-diagonal with entries phi_i * phi_j.
 */
template <int dim, int n_fe_degree>
  class MassMatrix : public FisionMatrixBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
     * It stores references to this objects
     */
     MassMatrix (
      const MPI_Comm& comm,
      const DoFHandler<dim> & dof_handler,
      const AffineConstraints<double> & constraints);

    /**
     * @brief Allocate and assemble the matrix associated to this materials and fission
     * cross sections.
     */
    void reinit (const Materials & materials,
      const MatrixFreeType & matrix_free_type = non_diagonal);

    /**
     * @brief
     */
    std::size_t memory_consumption () const;

    void clear();

    dealii::MatrixFree<dim, double> matfree_data;

    protected:

    /**
     * @brief
     */
    void assemble_full_matrices (const Materials &materials);

    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    std::vector<std::vector<Vector<double> > > coeffs;
  };

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Inverse-velocity mass matrix, block-diagonal with entries
 *        (1 / v(g)) * phi_i * phi_j.
 *
 * This is the operator multiplying dphi/dt in the time-dependent equations, and
 * the right-hand side of the alpha-mode eigenproblem.
 */
template <int dim, int n_fe_degree>
  class VelocityMatrix : public FisionMatrixBase<dim, n_fe_degree>
  {
    public:

    /**
     * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
     * It stores references to this objects
     */
    VelocityMatrix (
      const MPI_Comm& comm,
      const DoFHandler<dim> & dof_handler,
      const AffineConstraints<double> & constraints);

    /**
     * @brief Allocate and assemble the matrix associated to this materials and fission
     * cross sections.
     */
    void reinit (const Materials & materials,
      const MatrixFreeType & matrix_free_type = non_diagonal);

    /**
     * @brief
     */
    std::size_t memory_consumption () const;

    void clear();

    dealii::MatrixFree<dim, double> matfree_data;

    protected:

    /**
     * @brief
     */
    void assemble_full_matrices (const Materials &materials);

    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    std::vector<std::vector<Vector<double> > > coeffs;
  };

/**
 * @brief Delayed fission source of one precursor group.
 *
 * Block (gi, gj) is delayed_spectra(gi) * beta(precursor) * nu_sigma_f(gj) for
 * the precursor family this object was constructed with.
 */
template<int dim, int n_fe_degree>
class SpectraBetaFission: public FisionMatrixBase<dim, n_fe_degree> {
public:

	/**
	 * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
	 * It stores references to this objects
	 */
	SpectraBetaFission(const MPI_Comm &comm, const DoFHandler<dim> &dof_handler,
			const AffineConstraints<double> &constraints);

	/**
	 * @brief Allocate and assemble the matrix associated to this materials and fission
	 * cross sections.
	 */
	void reinit(
	  const Materials &materials,
			const MatrixFreeType &matrix_free_type = non_diagonal,
			const unsigned int _type_precursor=0);

	void clear();
	/**
	 * @brief
	 */
	std::size_t memory_consumption() const;

	dealii::MatrixFree<dim, double> matfree_data;

protected:

	/**
	 * @brief
	 */
	void assemble_full_matrices(const Materials &materials);

	const DoFHandler<dim> &dof_handler;
	const AffineConstraints<double> &constraints;

	std::vector<std::vector<Vector<double> > > coeffs;
	unsigned int type_precursor;

};

#endif /* EPS_MATFREE_SOLVER_H_ */
