/**
 * @file   matrix_operators_complex_base.h
 * @brief  Class to handle complex block matrices.
 */

#ifndef MATRIX_OPERATORS_COMPLEX_BASE_H_
#define MATRIX_OPERATORS_COMPLEX_BASE_H_

#include <deal.II/base/quadrature_lib.h>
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
#include "matrix_operators_base.h"

using namespace dealii;

typedef LinearAlgebra::distributed::Vector<double, MemorySpace::Host> ParallelVector;
typedef LinearAlgebra::distributed::BlockVector<double> ParallelBlockVector;

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

template <int dim, int n_fe_degree>
  class TransportMatrixComplexBase : public Subscriptor
  {

    public:

    /**
     * @brief Constructor
     */
    TransportMatrixComplexBase (
      const MPI_Comm &comm,
      const DoFHandler<dim> &dh,
      const AffineConstraints<double> &constraints);

    /**
     * @brief Free every allocated block and matrix-free operator, real and
     *        imaginary alike.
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
     * @brief Direct access to the assembled (i, j) block of the equivalent real
     *        system. Only valid where the block is really allocated (see
     *        TransportMatrixBase::block()).
     */
    PETScWrappers::MPI::SparseMatrix& block (
      unsigned int i,
      unsigned int j);

    /**
     * @brief Get the inverse of the diagonal of the (group, group) block, used by
     *        the complex preconditioners.
     */
    void get_inv_diagonal (const unsigned int group,
      PETScWrappers::MPI::Vector &inv_diagonal);

    /**
     * @brief Get the inverse of the diagonal of every diagonal block at once.
     */
    void get_inv_diagonal (
      PETScWrappers::MPI::BlockVector &inv_mat);
    /**
     * @brief As the other get_inv_diagonal() overloads, but wrapped in a deal.II
     *        DiagonalMatrix so it can be used directly as a preconditioner.
     */
    void get_inv_diagonal (const unsigned int group,
      DiagonalMatrix<PETScWrappers::MPI::Vector> &inv_diagonal);

    /**
     * @brief True if block (row, col) of the equivalent real system holds a real
     *        part of the complex operator.
     *
     * The complex system A = A_re + i*A_im is stored as the real 2x2 pattern
     * [[A_re, -A_im], [A_im, A_re]] per group pair, with even indices addressing
     * real components and odd indices imaginary ones. The real parts therefore sit
     * on the blocks whose row and column indices have the same parity.
     */
    bool is_block_real (
      const unsigned int row,
      const unsigned int col) const;

    /**
     * @brief True if block (row, col) holds the negated imaginary part -A_im, that
     *        is the top-right block of the 2x2 pattern described in
     *        is_block_real().
     */
    bool is_block_imag_negative (
      const unsigned int row,
      const unsigned int col) const;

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
     * @brief Complete matrix-vector multiplication. k3 real formulation.
     * dst = dst + TransportMatrix * src
     */
    void vmult_add_k3 (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    // ----------------------------------------------------------------- //
    // --- PETScWrappers::MPI::BlockVector Real and Imaginary parts  --- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Complete matrix-vector multiplication.
     * dst = TransportMatrixComplexBase * src
     */
    void vmult_real (
      PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + TransportMatrixComplexBase * src
     */
    void vmult_add_real (
      PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = TransportMatrixComplexBase * src
     */
    void vmult_imag (
      PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief Complete matrix-vector multiplication.
     * dst = dst + TransportMatrixComplexBase * src
     */
    void vmult_add_imag (
      PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    // ----------------------------------------------------------------- //
    // ----------- Block Real and Imag Multiplications ----------------- //
    // ------------------ PETScWrappers::MPI::Vector ------------------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Single-block product with the real part: dst = A_re(row, col) * src.
     */
    void vmult_real (const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    /**
     * @brief Single-block accumulation with the real part:
     *        dst += A_re(row, col) * src.
     */
    void vmult_add_real (const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    /**
     * @brief Single-block product with the imaginary part:
     *        dst = A_im(row, col) * src.
     */
    void vmult_imag (const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    /**
     * @brief Single-block accumulation with the imaginary part:
     *        dst += A_im(row, col) * src.
     */
    void vmult_add_imag (const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;


    // ----------------------------------------------------------------- //
    // ----------- Block Real and Imag Multiplications ----------------- //
    // ------------------ PETScWrappers::MPI::Vector ------------------- //
    // ----------------------------------------------------------------- //
    /**
     * @brief Full complex product for one group pair (g1, g2), taking @p src and
     *        writing @p dst as two-block vectors holding the real part in block 0
     *        and the imaginary part in block 1.
     */
    void vmult_group (const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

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
     * @brief Single-block product of the equivalent real system:
     *        dst = A(row, col) * src.
     */
    void vmult (
      const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    /**
     * @brief Single-block accumulation of the equivalent real system:
     *        dst += A(row, col) * src.
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    /**
     * v1 = v2 + A * v3
     */
//    void vmult_add (
//      const unsigned int row,
//      const unsigned int col,
//      PETScWrappers::MPI::Vector &v1,
//      PETScWrappers::MPI::Vector &v2,
//      const PETScWrappers::MPI::Vector &v3) const;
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

//    /**
//     * v1 = v2 + A * v3
//     */
//    void vmult_add (
//      const unsigned int row,
//      const unsigned int col,
//      Vec &v1,
//      Vec &v2,
//      const Vec &v3) const;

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

    void print_matrix_in_matlab (
      unsigned int block_i,
      unsigned int block_j,
      const std::string &mat_name,
      std::ostream &out,
      const unsigned int precision);

    // ----------------------------------------------------------------- //
    // --------------------  k3 Formultaion       ---------------------- //
    // ------------------------ Vector<double> ------------------------- //
    // ----------------------------------------------------------------- //

    void vmult_add_k3 (const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &dst,
      const PETScWrappers::MPI::Vector &src) const;

    bool is_block_imag_k3 (
      const unsigned int row,
      const unsigned int col) const;

    bool is_block_negative_real_k3 (
      const unsigned int row,
      const unsigned int col) const;

    MPI_Comm comm;

    IndexSet locally_owned_dofs;
    IndexSet locally_relevant_dofs;

    MatrixFreeType matrixfree_type;

    unsigned int n_dofs_block;
    unsigned int n_blocks;
    unsigned int n_blocks_real;
    unsigned int n_moments;

    const DoFHandler<dim> &dof_handler;

    std::vector<unsigned int> boundary_conditions;
    std::vector<double> albedo_factors;
    // double delta_t;
    // std::string type_scheme;

    protected:

    // Matrices Structures
    SparsityPattern sp;
    std::vector<std::vector<PETScWrappers::MPI::SparseMatrix*> > matrix_blocks_real;
    std::vector<std::vector<PETScWrappers::MPI::SparseMatrix*> > matrix_blocks_imag;
    std::vector<std::vector<MassOperator<dim, n_fe_degree, double>*> > mass_mf_blocks_real;
    std::vector<std::vector<MassOperator<dim, n_fe_degree, double>*> > mass_mf_blocks_imag;

    std::vector<PoissonOperator<dim, n_fe_degree, double>*> poison_mf_blocks_real;
  };

// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//
// -------------------------------------------------------------------------------------------------------//

/**
 * @brief Base class for the complex right-hand-side (fission-like) operators
 *        used by the frequency-domain noise solvers.
 *
 * Same equivalent-real storage as TransportMatrixComplexBase: see
 * is_block_real() for how the complex blocks are laid out.
 */
template <int dim, int n_fe_degree>
  class MassMatrixComplexBase : public Subscriptor
  {

    public:

    /**
     * @brief Constructor associate the object to a DoFHandler and a AffineConstraints.
     * It stores references to this objects
     */
    MassMatrixComplexBase (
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

    /**
     * @brief True if block (row, col) holds a real part of the complex operator
     *        (see TransportMatrixComplexBase::is_block_real()).
     */
    bool is_block_real (
      const unsigned int row,
      const unsigned int col) const;

    /**
     * @brief True if block (row, col) holds the negated imaginary part -M_im.
     */
    bool is_block_imag_negative (
      const unsigned int row,
      const unsigned int col) const;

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
     * @brief Complete matrix-vector multiplication.
     * dst = dst + FisionMatrix * src
     */
    void vmult_add (PETScWrappers::MPI::BlockVector &dst,
      const PETScWrappers::MPI::BlockVector &src) const;

    /**
     * @brief compute the scalar product
     * val = src * A * dst
     */
    double vmult_dot (const PETScWrappers::MPI::BlockVector &dst,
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
     * v1 = v2 + A * v3
     */
    void vmult_add (
      const unsigned int row,
      const unsigned int col,
      PETScWrappers::MPI::Vector &v1,
      PETScWrappers::MPI::Vector &v2,
      const PETScWrappers::MPI::Vector &v3) const;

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
    unsigned int n_blocks;
    unsigned int n_blocks_real;
    unsigned int n_dofs_block;

    // Allocate Matrices Structures
    std::vector<std::vector<PETScWrappers::MPI::SparseMatrix*> > matrix_blocks_real;
    std::vector<std::vector<PETScWrappers::MPI::SparseMatrix*> > matrix_blocks_imag;
    SparsityPattern sp;
    // Matrix Free Structures
    std::vector<std::vector<MassOperator<dim, n_fe_degree, double>*> > mass_mf_blocks_real;
    std::vector<std::vector<MassOperator<dim, n_fe_degree, double>*> > mass_mf_blocks_imag;
  };

#endif /* MATRIX_OPERATORS_COMPLEX_BASE_H_ */
