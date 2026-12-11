/**
 * @brief  Class to handle block matrices.
 */

#ifndef MATRIX_OPERATORS_BASE_H_
#define MATRIX_OPERATORS_BASE_H_

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/fe/mapping_q.h>
#include <memory>
#include <deal.II/base/memory_space.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_accessor.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/dofs/dof_renumbering.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>
//#include <deal.II/fe/fe_data.h>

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
#include "matrix_operators_free.h"

using namespace dealii;

typedef LinearAlgebra::distributed::Vector<double, MemorySpace::Host> ParallelVector;
typedef LinearAlgebra::distributed::BlockVector<double> ParallelBlockVector;

enum MatrixFreeType
{
  non_diagonal = 0,
  full_matrixfree = 1,
  full_allocated = 2
};

/**
 * @brief Convert the Matrix_Free_Type string from the .prm file into the enum.
 * Accepts "non_diagonal", "full_matrixfree" and "full_allocated"
 * (case insensitive); anything else aborts.
 */
MatrixFreeType string_to_enum (std::string matrix_free_string);

/**
 * @brief Inverse of string_to_enum(), used when echoing the configuration.
 */
std::string enum_to_string (MatrixFreeType matrix_free);

/**
 * @brief Get a MatrixFreeType from the options commands with the given keyword.
 *    If the keyword is not given the default behavior is not to change the
 *    given result string.
 */
PetscErrorCode get_enum_from_options (const std::string &keyword,
  MatrixFreeType &result);

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

template <int dim, int n_fe_degree>
  class TransportMatrixBase : public Subscriptor
  {

    public:

    /**
     * @brief Constructor
     */
    TransportMatrixBase (
      const MPI_Comm &comm,
      const DoFHandler<dim> &dh,
      const AffineConstraints<double> &constraints);

    /**
     * @brief Free every allocated block and matrix-free operator. Which structures
     *        exist depends on the MatrixFreeType, so the blocks must be released
     *        through this method rather than deleted directly.
     */
    void clear ();

    /**
     * @brief Return the total number of columns in this matrix.
     */
    unsigned int n () const;

    /**
     * @brief  Return the total number of rows in this matrix.
     */
    unsigned int m () const;

    /**
     * @brief  Return the number of row blocks in a column.
     */
    unsigned int n_blocks_rows () const;

    /**
     * @brief  Return the number of column blocks in a row.
     */
    unsigned int n_blocks_cols () const;

    /**
     * @brief Return the number of dofs per block.
     */
    unsigned int n_dofs_blocks () const;

    /**
     * @brief Return the number of dofs per block.
     */
    unsigned int get_n_moments () const;

    /**
     * @brief Direct access to the assembled (i, j) block.
     *
     * Only valid where the block is really allocated: any block in full_allocated
     * mode, and only the diagonal blocks in non_diagonal mode. Aborts otherwise.
     */
    PETScWrappers::MPI::SparseMatrix& block (
      unsigned int i,
      unsigned int j);

    /**
     * @brief Get the inverse of the diagonal of the (group, group) block, used to
     *        build the diagonal and Gauss-Seidel preconditioners. In
     *        full_matrixfree mode the diagonal is computed on first use and cached.
     */
    void get_inv_diagonal (const unsigned int group,
      PETScWrappers::MPI::Vector &inv_diagonal);

    /**
     * @brief Get the inverse of the diagonal of every diagonal block at once, one
     *        block of @p inv_mat per energy group / moment.
     */
    void get_inv_diagonal (
      PETScWrappers::MPI::BlockVector &inv_mat);
    /**
     * @brief As the other get_inv_diagonal() overloads, but wrapped in a deal.II
     *        DiagonalMatrix so it can be handed straight to a solver as a
     *        preconditioner.
     */
    void get_inv_diagonal (const unsigned int group,
      DiagonalMatrix<PETScWrappers::MPI::Vector> &inv_diagonal);

    // ----------------------------------------------------------------- //
    // --- PETScWrappers::MPI::BlockVector Complete Multiplications  --- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Complete matrix-vector multiplication.
     * dst = TransportMatrix * src
     */
    void vmult (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + TransportMatrix * src
     */
    void vmult_add (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief FIXME
     */
    void vmult_row (
      double &dst,
      const PETScWrappers::MPI::BlockVector &src,
      unsigned int row) const;

    /**
     * @brief FIXME
     */
    void vmult_add_row (
      double &dst,
      const PETScWrappers::MPI::BlockVector &src,
      unsigned int row) const;

    // ----------------------------------------------------------------- //
    // --- PETScWrappers::MPI::BlockVector Adjoint Multiplications  --- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Complete matrix-vector multiplication.
     * dst = TransportMatrix * src
     */
    void vmult_transpose (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    void Tvmult (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + TransportMatrix * src
     */
    void vmult_add_transpose (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief compute the scalar product
     * val = src * dst
     */
    double vmult_dot (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    // ----------------------------------------------------------------- //
    // --------- ParallelBlockVector Complete Multiplications  --------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Complete matrix-vector multiplication.
     * dst = TransportMatrix * src
     */
    void vmult (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + TransportMatrix * src
     */
    void vmult_add (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    // ----------------------------------------------------------------- //
    // --------- ParallelBlockVector Transpose Multiplications  --------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Complete matrix-vector multiplication.
     * dst = TransportMatrix * src
     */
    void vmult_transpose (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + TransportMatrix * src
     */
    void vmult_add_transpose (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    /**
     * @brief compute the scalar product
     * val = src * dst
     */
    double vmult_dot (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    // ----------------------------------------------------------------- //
    // -------------------- Block Multiplications ---------------------- //
    // ------------------ PETScWrappers::MPI::Vector ------------------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Single-block product: dst = A(row, col) * src.
     */
    void vmult (
      const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    /**
     * @brief Single-block accumulation: dst += A(row, col) * src.
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    /**
     * v1 = v2 + A * v3
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &v1,
      PETScWrappers::MPI::Vector &v2,
      const PETScWrappers::MPI::Vector &v3) const;

    /**
     * @brief Accumulate only row @p dst_row of the block product into the scalar
     *        @p dst: dst += (A(row, col) * src)[dst_row].
     *
     * Used by the solvers that need one entry of the residual without forming the
     * whole product.
     */
    void vmult_add_row (
      const unsigned int row,
      const unsigned int col,
      double &dst,
      const PETScWrappers::MPI::Vector &src,
      unsigned int dst_row) const;

    // ----------------------------------------------------------------- //
    // -------------------- Block Multiplications ---------------------- //
    // ----------------------------- Vec ------------------------------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Single-block product on raw PETSc vectors: dst = A(row, col) * src.
     */
    void vmult (
      const unsigned int row,
      const unsigned int col,
      Vec &dst,
      const Vec &src) const;

    /**
     * @brief Single-block accumulation on raw PETSc vectors:
     *        dst += A(row, col) * src.
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      Vec &dst,
      const Vec &src) const;

    /**
     * v1 = v2 + A * v3
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      Vec &v1,
      Vec &v2,
      const Vec &v3) const;

    // ----------------------------------------------------------------- //
    // -------------------- Block Multiplications ---------------------- //
    // ------------------------ Vector<double> ------------------------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Single-block product on deal.II distributed vectors:
     *        dst = A(row, col) * src.
     */
    void vmult (
      const unsigned int row,
      const unsigned int col,
      ParallelVector &dst,
      const ParallelVector &src) const;

    /**
     * @brief Single-block accumulation on deal.II distributed vectors:
     *        dst += A(row, col) * src.
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      ParallelVector &dst,
      const ParallelVector &src) const;

    MPI_Comm comm;

    IndexSet locally_owned_dofs;
    IndexSet locally_relevant_dofs;
    //std::vector<types::global_dof_index> local_dofs_per_process;

    MatrixFreeType matrixfree_type;
    // Time operators build the mesh-dependent part of reinit (MatrixFree
    // data, sparsity pattern, allocations) once and then only refill
    // coefficients; clear() drops it so the next reinit rebuilds everything.
    bool geometry_ready = false;

    /**
     * Degree of the geometric mapping used to integrate over the cells.
     * 1 is the straight-edged mapping and the default; higher values follow
     * whatever manifold the triangulation carries. Set it through
     * set_mapping_degree() so the assembly mapping stays in step.
     */
    unsigned int mapping_degree = 1;

    /** The mapping the assembly integrals use; kept in step with the degree. */
    std::shared_ptr<const MappingQ<dim>> mapping_for_assembly =
                                                                std::make_shared<
                                                                    const MappingQ<
                                                                        dim>>(1);

    /** Set the mapping degree and rebuild the assembly mapping to match. */
    void set_mapping_degree (const unsigned int degree)
    {
      mapping_degree = degree;
      mapping_for_assembly = std::make_shared<const MappingQ<dim>>(degree);
    }

    unsigned int n_dofs_block;
    unsigned int n_blocks;
    unsigned int n_moments;

    std::vector<PoissonOperator<dim, n_fe_degree, double>*> poison_mf_blocks;
    const DoFHandler<dim> &dof_handler;

    std::vector<unsigned int> boundary_conditions;
    std::vector<double> albedo_factors;
    double delta_t;
    std::string type_scheme;
    std::string type_approximation;

    protected:

    // Matrices Structures
    std::vector<std::vector<PETScWrappers::MPI::SparseMatrix*> > matrix_blocks;
    SparsityPattern sp;
    std::vector<std::vector<MassOperator<dim, n_fe_degree, double>*> > mass_mf_blocks;

  };

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Base class for the right-hand-side (fission-like) block operators.
 *
 * Holds the M operator of the L*phi = (1/keff) * M*phi eigenproblem and its
 * relatives: the mass, velocity, gamma and delayed-fission matrices. Same
 * block/matrix-free layout as TransportMatrixBase, but the blocks are rank-one
 * in energy (chi(g) * nu_sigma_f(g')) rather than a discretised operator, so
 * the assembled and matrix-free paths differ.
 */
template <int dim, int n_fe_degree>
  class FisionMatrixBase : public Subscriptor
  {

    public:

    /**
     * @brief Constructor associate the object to a DoFHandler and a AffineConstraints.
     * It stores references to this objects
     */
    FisionMatrixBase (
      const MPI_Comm &comm,
      const DoFHandler<dim> &dof_handler,
      const AffineConstraints<double> &constraints);

    /**
     * @brief Clear the matrix.
     */
    void clear ();

    /**
     * @brief Return the total number of columns in this matrix.
     */
    unsigned int n () const;

    /**
     * @Brief Return the total number of rows in this matrix.
     */
    unsigned int m () const;

    /**
     * @Brief Return the number of row blocks in a column.
     */
    unsigned int n_blocks_rows () const;

    /**
     * @Brief Return the number of column blocks in a row.
     */
    unsigned int n_blocks_cols () const;

    /**
     * @brief Get a  constant reference  SparseMatrix<double> to the block matrix.
     */
    PETScWrappers::MPI::SparseMatrix& block (unsigned int i,
      unsigned int j);

    // ----------------------------------------------------------------- //
    // ------- PETScWrappers::MPI::BlockVector Multiplications  -------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Complete matrix-vector multiplication.
     * dst = FisionMatrix * src
     */
    void vmult (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief FIXME
     */
    void vmult_row (
      double &dst,
      const PETScWrappers::MPI::BlockVector &src,
      unsigned int row) const;

    /**
     * @brief FIXME
     */
    void vmult_add_row (
      double &dst,
      const PETScWrappers::MPI::BlockVector &src,
      unsigned int row) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + FisionMatrix * src
     */
    void vmult_add (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = FisionMatrix * src
     */
    void vmult_velocities (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief compute the scalar product
     * val = src * dst
     */
    double vmult_dot (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;



    /**
     * @brief compute the scalar product.
     * val = src* 1/v * dst
     */
    double vmult_dot_velocities (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    // ----------------------------------------------------------------- //
    // --PETScWrappers::MPI::BlockVector Transpose Multiplications  ---- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Complete matrix-vector multiplication.
     * dst = FisionMatrix * src
     */
    void vmult_transpose (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + FisionMatrix * src
     */
    void vmult_add_transpose (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    // ----------------------------------------------------------------- //
    // --------- ParallelBlockVector Complete Multiplications  --------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Complete matrix-vector multiplication.
     * dst = FisionMatrix * src
     */
    void vmult (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + FisionMatrix * src
     */
    void vmult_add (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = FisionMatrix * src
     */
    void vmult_velocities (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    /**
     * @brief compute the scalar product
     * val = src * dst
     */
    double vmult_dot (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;
    /**
     * @brief compute the scalar product.
     * val = src* 1/v * dst
     */
    double vmult_dot_velocities (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    // ----------------------------------------------------------------- //
    // --------- ParallelBlockVector Transpose Multiplications  --------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Complete matrix-vector multiplication.
     * dst = FisionMatrix * src
     */
    void vmult_transpose (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + FisionMatrix * src
     */
    void vmult_add_transpose (ParallelBlockVector &dst,
      const ParallelBlockVector &src) const;

    // ----------------------------------------------------------------- //
    // -------------------- Block Multiplications ---------------------- //
    // ------------------ PETScWrappers::MPI::Vector ------------------- //
    // ----------------------------------------------------------------- //

    /**
     * @brief Single-block product: dst = M(row, col) * src.
     */
    void vmult (
      const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    /**
     * @brief Single-block accumulation: dst += M(row, col) * src.
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    /**
     * @brief Accumulate only row @p dst_row of the block product into the scalar
     *        @p dst: dst += (M(row, col) * src)[dst_row].
     */
    void vmult_add_row (
      const unsigned int row,
      const unsigned int col,
      double &dst,
      const PETScWrappers::MPI::Vector &src,
      unsigned int dst_row) const;

    /**
     * v1 = v2 + A(row,col) * v3
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &v1,
      PETScWrappers::MPI::Vector &v2,
      const PETScWrappers::MPI::Vector &v3) const;

    /**
     * @brief compute the scalar product of one block
     * val = src * dst
     */
    double vmult_dot (const unsigned int row,
    	    const unsigned int col, PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    // ----------------------------------------------------------------- //
    // -------------------- Block Multiplications ---------------------- //
    // ------------------------ Vector<double> ------------------------- //
    // ----------------------------------------------------------------- //

    /**
     * @brief Single-block product on raw PETSc vectors: dst = M(row, col) * src.
     */
    void vmult (
      const unsigned int row,
      const unsigned int col,
      ParallelVector &dst,
      const ParallelVector &src) const;

    /**
     * @brief Single-block accumulation on raw PETSc vectors:
     *        dst += M(row, col) * src.
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      ParallelVector &dst,
      const ParallelVector &src) const;

    MPI_Comm comm;
    IndexSet locally_owned_dofs;
    IndexSet locally_relevant_dofs;

    // Members
    MatrixFreeType matrixfree_type;
    // Time operators build the mesh-dependent part of reinit (MatrixFree
    // data, sparsity pattern, allocations) once and then only refill
    // coefficients; clear() drops it so the next reinit rebuilds everything.
    bool geometry_ready = false;

    /**
     * Degree of the geometric mapping used to integrate over the cells.
     * 1 is the straight-edged mapping and the default; higher values follow
     * whatever manifold the triangulation carries. Set it through
     * set_mapping_degree() so the assembly mapping stays in step.
     */
    unsigned int mapping_degree = 1;

    /** The mapping the assembly integrals use; kept in step with the degree. */
    std::shared_ptr<const MappingQ<dim>> mapping_for_assembly =
                                                                std::make_shared<
                                                                    const MappingQ<
                                                                        dim>>(1);

    /** Set the mapping degree and rebuild the assembly mapping to match. */
    void set_mapping_degree (const unsigned int degree)
    {
      mapping_degree = degree;
      mapping_for_assembly = std::make_shared<const MappingQ<dim>>(degree);
    }
    unsigned int n_blocks;
    unsigned int n_dofs_block;

    std::vector<std::vector<double>> velocities;

    // Allocate Matrices Structures
    std::vector<std::vector<PETScWrappers::MPI::SparseMatrix*> > matrix_blocks;
    SparsityPattern sp;
    // Matrix Free Structures
    std::vector<std::vector<MassOperator<dim, n_fe_degree, double>*> > mass_mf_blocks;
  };

#endif /* MATRIX_OPERATORS_BASE_H_ */
