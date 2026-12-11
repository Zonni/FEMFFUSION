/**
 * @file   matrix_operators_petsc_time.cc
 * @brief  Implementation of SystemMatrixTime to handle block matrices.
 */


#ifndef MATFREE_OPERATORS_TIME_H_
#define MATFREE_OPERATORS_TIME_H_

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

using namespace dealii;
typedef LinearAlgebra::distributed::Vector<double> ParallelVector;

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

template<int dim, int n_fe_degree>
class SystemMatrixTime: public TransportMatrixBase<dim, n_fe_degree> {
public:

	/**
	 * @brief Constructor
	 */
	SystemMatrixTime(const MPI_Comm &_comm, const DoFHandler<dim> &dh,
			const AffineConstraints<double> &constraints);

	/**
	 * @brief Allocate and assemble the time-step system matrix for this
	 *        @p materials and boundary configuration, in whichever MatrixFreeType
	 *        was selected.
	 */
	void reinit(const Materials &materials,
			const std::vector<unsigned int> &boundary_conditions,
			const std::vector<double> &albedo_factors, double deltat,
			const std::string &_scheme_type,
			const MatrixFreeType &matrix_free_type = non_diagonal,
			bool listen_to_material_id = false);

	/**
	 * @brief Bytes held by this operator: sparsity pattern, allocated blocks and
	 *        matrix-free data, depending on the MatrixFreeType.
	 */
	std::size_t memory_consumption() const;

	dealii::MatrixFree<dim, double> matfree_data;

	// Easy access to problem structures
	const Triangulation<dim> &tria;
	const DoFHandler<dim> &dof_handler;
	const AffineConstraints<double> &constraints;

//	std::vector<unsigned int > boundary_conditions;
//	std::vector<double> albedo_factors;
//
//	double delta_t;
//
//	std::string type_scheme;

private:
	/**
	 * @brief non_diagonal setup: assemble only the diagonal blocks, keep the
	 *        off-diagonal ones matrix-free.
	 */
	/**
	 * @brief Per-cell integrals of the diagonal blocks that depend only on the
	 * mesh: mass, stiffness and, for cells on an albedo boundary, the face
	 * term of every group. Filled by the first assemble_diagonal_matrices()
	 * and recombined with the cross sections on every later call.
	 */
	struct CellGeometry
	{
		typename DoFHandler<dim>::active_cell_iterator cell;
		std::vector<types::global_dof_index> dofs;
		FullMatrix<double> val, grad;
		std::vector<FullMatrix<double> > bound; // empty away from the boundary
	};
	std::vector<CellGeometry> cell_cache;

	void reinit_non_diagonal(const Materials &materials,
			bool listen_to_material_id,
			const std::vector<unsigned int> &boundary_conditions,
			const std::vector<double> &albedo_factors);

	/**
	 * @brief full_matrixfree setup: keep every block matrix-free.
	 */
	void reinit_full_matrixfree(const Materials &materials,
			bool listen_to_material_id,
			const std::vector<unsigned int> &boundary_conditions,
			const std::vector<double> &albedo_factors);

	/**
	 * @brief Assemble the full implicit time-step operator.
	 *
	 * Each diagonal block gets the steady-state transport terms plus the time
	 * derivative 1 / (delta_t * v) and minus the prompt fission source; the
	 * off-diagonal blocks get minus the scattering and prompt fission. Under the
	 * implicit-exponential scheme the analytically integrated precursor
	 * contribution exp(-lambda * delta_t) is folded in as well, which is why this
	 * operator depends on delta_t and must be rebuilt whenever the step changes.
	 */
	void assemble_full_matrices(const Materials &materials,
			const std::vector<unsigned int> &boundary_conditions,
			const std::vector<double> &albedo_factors);

	/**
	 * @brief Assemble only the diagonal blocks of the time-step operator.
	 */
	void assemble_diagonal_matrices(const Materials &materials,
			const std::vector<unsigned int> &boundary_conditions,
			const std::vector<double> &albedo_factors);

	std::vector<std::vector<Vector<double> > > coeffs;
    std::vector<Vector<double>  > coeffs_grad;
    std::vector<Vector<double>  > coeffs_val;



};

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Fission operator used by the time-dependent solvers.
 *
 * Block (gi, gj) is chi(gi) * nu_sigma_f(gj), the same total fission source as
 * FisionMatrix, kept separate so the transient can evaluate the source at the
 * previous time level.
 */
template<int dim, int n_fe_degree>
class FisionMatrixTime: public FisionMatrixBase<dim, n_fe_degree> {
public:

	/**
	 * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
	 * It stores references to this objects
	 */
	FisionMatrixTime(const MPI_Comm &comm, const DoFHandler<dim> &dof_handler,
			const AffineConstraints<double> &constraints);

	/**
	 * @brief Allocate and assemble the matrix associated to this materials and fission
	 * cross sections.
	 */
	void reinit(const Materials &materials,
			const MatrixFreeType &matrix_free_type = non_diagonal,
			bool listen_to_material_id = false);

	/**
	 * @brief
	 */
	std::size_t memory_consumption() const;

	dealii::MatrixFree<dim, double> matfree_data;

private:

	/**
	 * @brief
	 */
	void assemble_full_matrices(const Materials &materials);

	const DoFHandler<dim> &dof_handler;
	const AffineConstraints<double> &constraints;

	std::vector<std::vector<Vector<double> > > coeffs;

};

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Inverse-velocity mass matrix used by the time-dependent solvers,
 *        block-diagonal with entries (1 / v(g)) * phi_i * phi_j.
 */
template<int dim, int n_fe_degree>
class MassMatrixTime: public FisionMatrixBase<dim, n_fe_degree> {
public:

	/**
	 * @brief Constructor associate the object to a DoFHandler and a AffineConstraints<double>.
	 * It stores references to this objects
	 */
	MassMatrixTime(const MPI_Comm &comm, const DoFHandler<dim> &dof_handler,
			const AffineConstraints<double> &constraints);

	/**
	 * @brief Allocate and assemble the matrix associated to this materials and fission
	 * cross sections.
	 */
	void reinit(const Materials &materials,
			const MatrixFreeType &matrix_free_type = non_diagonal,
			bool listen_to_material_id = false);

	/**
	 * @brief
	 */
	std::size_t memory_consumption() const;

	dealii::MatrixFree<dim, double> matfree_data;

private:

	/**
	 * @brief
	 */
	void assemble_full_matrices(const Materials &materials);

	const DoFHandler<dim> &dof_handler;
	const AffineConstraints<double> &constraints;

	std::vector<std::vector<Vector<double> > > coeffs;

};

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//



#endif /* EPS_MATFREE_SOLVER_H_ */
