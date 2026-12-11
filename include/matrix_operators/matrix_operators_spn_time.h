/**
 * @file   matrix_operators.h
 * @brief  Class to handle block matrices.
 */

#ifndef MATFREE_OPERATORS_TIME_SPN_H_
#define MATFREE_OPERATORS_TIME_SPN_H_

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
#include "matrix_operators_base.h"
#include "matrix_operators_free.h"
#include "matrix_operators_spn.h"

using namespace dealii;


typedef LinearAlgebra::distributed::Vector<double> ParallelVector;

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

template<int dim, int n_fe_degree>
class SystemMatrixTimeSPN: public TransportMatrixBase<dim, n_fe_degree> {
public:


	/**
	 * @brief Constructor
	 */
		SystemMatrixTimeSPN (
	  const MPI_Comm& comm,
	  const DoFHandler<dim> &dof_handler,
	  const AffineConstraints<double> &constraints);

	/**
	 * @brief Allocate and assemble the SPN time-step system matrix for this
	 *        @p materials, SPN order @p spn and boundary configuration.
	 */
	void reinit (
	  const Materials &materials,
	  const unsigned int spn,
	  const std::vector<unsigned int>& boundary_conditions,
	  const std::vector<double>& albedo_factors,
	  const double delta_t,
	  const std::string time_scheme,
	  const MatrixFreeType& matrix_free = non_diagonal,
	  bool listen_to_material_id = false);

	/**
	 * @brief non_diagonal setup: assemble only the diagonal blocks, keep the
	 *        coupling blocks matrix-free.
	 */
	void reinit_non_diagonal (
	  const Materials &materials,
	  bool listen_to_material_id,
	  const std::vector<unsigned int>& boundary_conditions,
	  const std::vector<double>& albedo_factors);

	/**
	 * @brief full_matrixfree setup: keep every block matrix-free.
	 */
	void reinit_full_matrixfree (
	  const Materials &materials,
	  bool listen_to_material_id,
	  const std::vector<unsigned int>& boundary_conditions,
	  const std::vector<double>& albedo_factors);

	/**
	 * @brief Bytes held by this operator.
	 */
	std::size_t memory_consumption () const;

	/**
	 * @brief Map an (energy group, SPN moment) pair to its block index,
	 *        n_moments * group + moment.
	 */
	unsigned int gm_to_b (const unsigned int group,
	  const unsigned int moment) const;

    std::vector<Vector<double>  > coeffs_grad;
    std::vector<Vector<double>  > coeffs_val;
    std::vector<double>  coeffs_bound;

    bool listen_to_material_id;

	protected:

	/**
	 * @brief Assemble the full implicit SPN time-step operator: the SPN transport
	 *        and moment coupling, plus the time derivative 1 / (delta_t * v) and
	 *        minus the prompt fission source on the zeroth moment. Depends on
	 *        delta_t, so it must be rebuilt whenever the step changes.
	 */
	void assemble_full_matrices (
	  const Materials & materials,
	  const std::vector<unsigned int>& boundary_conditions,
	  const std::vector<double>& albedo_factors);

	/**
	 * @brief Assemble only the diagonal blocks of the SPN time-step operator.
	 */
	void assemble_diagonal_matrices (
	  const Materials & materials,
	  const std::vector<unsigned int>& boundary_conditions,
	  const std::vector<double>& albedo_factors);

	unsigned int n_groups;

	// Easy access to problem structures
	const DoFHandler<dim> &dof_handler;
	const AffineConstraints<double> &constraints;


	/**
	 * @brief Per-cell integrals of the diagonal blocks that depend only on the
	 * mesh: mass, stiffness and, on an albedo boundary, the face term. Filled
	 * by the first assemble_diagonal_matrices() and recombined with the cross
	 * sections on every later call. The Marshak coefficient of each moment is
	 * a scalar, so one boundary matrix per cell serves every block.
	 */
	struct CellGeometry
	{
		typename DoFHandler<dim>::active_cell_iterator cell;
		std::vector<types::global_dof_index> dofs;
		FullMatrix<double> val, grad, bound;
		bool at_boundary = false;
	};
	std::vector<CellGeometry> cell_cache;

	// Matrix Free Structures
	std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_L;
	dealii::MatrixFree<dim, double> matfree_data;

//	double delta_t;
//	std::string type_scheme;

};

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Fission operator used by the SPN time-dependent solver, indexed over
 *        (group, moment) blocks.
 */
template<int dim, int n_fe_degree>
class FisionMatrixTimeSPN: public FisionMatrixBase<dim, n_fe_degree> {
public:

	/**
	 * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
	 * It stores references to this objects
	 */
	FisionMatrixTimeSPN(const MPI_Comm &comm, const DoFHandler<dim> &dof_handler,
			const AffineConstraints<double> &constraints);

    /**
     * @brief Allocate and assemble the matrix associated to this materials and fission
     * cross sections.
     */
    void reinit (const Materials & materials,
      const unsigned int spn,
      const MatrixFreeType& matrix_free = non_diagonal,
      bool listen_to_material_id = false);
	/**
	 * @brief
	 */
	std::size_t memory_consumption() const;


private:

	/**
	 * @brief
	 */

	void assemble_full_matrices(const Materials &materials);

    unsigned int gm_to_b (const unsigned int group,
      const unsigned int moment) const;

    unsigned int n_moments;

    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_M;
    dealii::MatrixFree<dim, double> matfree_data;

};

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Inverse-velocity mass matrix used by the SPN time-dependent solver,
 *        indexed over (group, moment) blocks.
 */
template<int dim, int n_fe_degree>
class MassMatrixTimeSPN: public FisionMatrixBase<dim, n_fe_degree> {
public:

	/**
	 * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
	 * It stores references to this objects
	 */
	MassMatrixTimeSPN(const MPI_Comm &comm, const DoFHandler<dim> &dof_handler,
			const AffineConstraints<double> &constraints);

    /**
     * @brief Allocate and assemble the matrix associated to this materials and fission
     * cross sections.
     */
    void reinit (const Materials & materials,
      const unsigned int spn,
      const MatrixFreeType& matrix_free = non_diagonal,
      bool listen_to_material_id = false);
	/**
	 * @brief
	 */
	std::size_t memory_consumption() const;

private:

	/**
	 * @brief
	 */

	void assemble_full_matrices(const Materials &materials);

    unsigned int gm_to_b (const unsigned int group,
      const unsigned int moment) const;

    unsigned int n_moments;

    const DoFHandler<dim> &dof_handler;
    const AffineConstraints<double> &constraints;

    std::vector<std::vector<std::vector<std::vector<Vector<double> > > > > coeffs_M;
    dealii::MatrixFree<dim, double> matfree_data;

};

#endif /* EPS_MATFREE_SOLVER_H_ */
