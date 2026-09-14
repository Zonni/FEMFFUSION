/**
 * @file   matrix_operators_free.cc
 * @brief  Implementation of TransportMatrix and FissionMAtrix classes to handle block matrices.
 */

#include <deal.II/dofs/dof_iterator_selector.h>

#include <deal.II/fe/fe_q.h>

#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/vector.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>

#include <deal.II/matrix_free/fe_evaluation.h>

#include <algorithm>
#include <vector>
#include <map>
#include <typeinfo>
#include <string>

#include <iostream>
#include <fstream>
#include <sstream>

#include "../../include/matrix_operators/matrix_operators_free.h"
#include "../../include/io/materials.h"
#include "../../include/femffusion.h"

using namespace dealii;

namespace
{
  /**
   * @brief Copy the locally owned part of a PETSc vector into a deal.II
   * distributed vector.
   *
   * Both objects store the same contiguous range of globally owned dofs in
   * ascending order, so their local arrays map one to one and the copy needs
   * no communication. This replaces a ReadWriteVector round trip that showed
   * up as the dominant cost of every matrix-free block product.
   */
  inline void copy_owned_from_petsc (ParallelVector &dst,
    const PETScWrappers::MPI::Vector &src)
  {
    AssertDimension(dst.locally_owned_size(), src.locally_owned_size());

    const PetscScalar *array;
    VecGetArrayRead(static_cast<const Vec&>(src), &array);
    const unsigned int n = dst.locally_owned_size();
    for (unsigned int i = 0; i < n; ++i)
      dst.local_element(i) = array[i];
    VecRestoreArrayRead(static_cast<const Vec&>(src), &array);
  }

  /**
   * @brief Copy a deal.II distributed vector back into the locally owned part
   * of a PETSc vector. Counterpart of copy_owned_from_petsc().
   */
  inline void copy_owned_to_petsc (PETScWrappers::MPI::Vector &dst,
    const ParallelVector &src)
  {
    AssertDimension(src.locally_owned_size(), dst.locally_owned_size());

    PetscScalar *array;
    VecGetArray(static_cast<const Vec&>(dst), &array);
    const unsigned int n = src.locally_owned_size();
    for (unsigned int i = 0; i < n; ++i)
      array[i] = src.local_element(i);
    VecRestoreArray(static_cast<const Vec&>(dst), &array);
  }
}

// -----------------------------------------------------------------------------------------------//
// Matrix Free Version of the Source Operators

/**
 * @brief Constructor: attach the operator to an existing MatrixFree object.
 */
template <int dim, int n_fe_degree, typename number>
  MassOperator<dim, n_fe_degree, number>::MassOperator (
    dealii::MatrixFree<dim, number> &_matfree_data) :
      matfree_data(_matfree_data)
  {
    // Dummy initialization
    materials = NULL;

    alpha = NULL;
    constraints = NULL;

    boundary_conditions = NULL;
    albedo_factors = NULL;
    bc_coeff = 0.0;

    zero_matrix = false;
    listen_to_material_id = false;
    boundary_req = false;

    apply_on_row_index = 0;

    MultithreadInfo::set_thread_limit(1);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  unsigned int MassOperator<dim, n_fe_degree, number>::size () const
  {
    return matfree_data.get_vector_partitioner()->size();
  }

/**
 * m()
 * @brief Return the number of rows in this matrix.
 */
template <int dim, int n_fe_degree, typename number>
  unsigned int MassOperator<dim, n_fe_degree, number>::m () const
  {
    return matfree_data.get_vector_partitioner()->size();
  }

/**
 * @brief Return the number of columns in this matrix.
 */
template <int dim, int n_fe_degree, typename number>
  unsigned int MassOperator<dim, n_fe_degree, number>::n () const
  {
    return matfree_data.get_vector_partitioner()->size();
  }

/**
 * @brief Release the material coefficients and the cached diagonal, leaving
 * the operator in the state it had before reinit().
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::clear ()
  {
    constraints = NULL;
    materials = NULL;
    alpha = NULL;
    boundary_conditions = NULL;
    albedo_factors = NULL;

    boundary_req = false;
    zero_matrix = false;
  }

/**
 * @brief Reinit and Assemble the Mass matrix.
 * This version differs from the previous one because it does not implement
 * boundary conditions.
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::reinit (
    const AffineConstraints<double> &_constraints,
    const std::vector<unsigned int> &_materials,
    const Vector<double> &_alpha,
    const bool _listen_to_material_id)
  {
    materials = &_materials;
    alpha = &_alpha;
    listen_to_material_id = _listen_to_material_id;

    // Easy access to problem structures
    constraints = &(_constraints);

    if (alpha->all_zero())
    {
      zero_matrix = true;
      return;
    }

  }

//
// reinit(
//
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::reinit (
    const AffineConstraints<double> &_contraints,
    const std::vector<unsigned int> &_materials,
    const Vector<double> &_alpha,
    const std::vector<unsigned int> &_boundary_conditions,
    const std::vector<double> &_albedo_factors,
    const double &_bc_coeff,
    const bool _listen_to_material_id)

  {
    materials = &_materials;
    alpha = &_alpha;
    listen_to_material_id = _listen_to_material_id;

    // Easy access to problem structures
    constraints = &_contraints;

    // Boundary
    boundary_conditions = &_boundary_conditions;
    albedo_factors = &_albedo_factors;
    bc_coeff = _bc_coeff;

    for (unsigned int bc = 0; bc < boundary_conditions->size(); bc++)
    {
      if ((*boundary_conditions)[bc] > 1)
      {
        boundary_req = true;

        // One factor per albedo boundary condition, indexed by its id minus
        // the three reserved values, as the assembled SPN/SDPN operators do.
        if ((*boundary_conditions)[bc] > 2)
          AssertRelease((*boundary_conditions)[bc] - 3 < albedo_factors->size(),
            "Not enough Albedo_Factors for the albedo boundary condition "
            + num_to_str((*boundary_conditions)[bc]));
      }
    }
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::cell_local_apply (
    const dealii::MatrixFree<dim, number> &matfree_data,
    ParallelVector &dst,
    const ParallelVector &src,
    const std::pair<unsigned int, unsigned int> &cell_range) const
  {
    VectorizedArray<double> alpha_va;
    // Only first two template parameters always required
    // <dimension, n_fe_degree, quad_degree, n_components, number_type>
    FEEvaluation<dim, n_fe_degree, n_fe_degree + 1, 1, number> fe_eval(
      matfree_data);

    // Loop over the cells range we are working in this kernel
    for (unsigned int cell = cell_range.first; cell < cell_range.second; ++cell)
    {
      alpha_va = 0;

      for (unsigned int v = 0; v < matfree_data.n_active_entries_per_cell_batch(cell);
          ++v)
      {
        typename DoFHandler<dim>::cell_iterator cell_it =
                                                          matfree_data.get_cell_iterator(
                                                            cell, v);
        if (listen_to_material_id)
        {

          alpha_va[v] = (*alpha)[cell_it->material_id()];
        }
        else
        {
          alpha_va[v] = (*alpha)[(*materials)[cell_it->user_index()]];
        }
      }

      // Reinit Values
      fe_eval.reinit(cell);

      // Read in the values of the source vector including the resolution constraints.
      // This stores u_cell.
      fe_eval.read_dof_values(src);

      // Compute only unit cell values  (not gradients or hessians)
      fe_eval.evaluate(EvaluationFlags::values);

      // Jacobi transformation:
      //  alpha * values(in real space) * JxW
      //AssertIndexRange(cell, materials->size());

      for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
        fe_eval.submit_value(alpha_va * fe_eval.get_value(q), q);

      // Summation over all quadrature points in the cell.
      // Only integrate the values, not the gradients
      fe_eval.integrate(EvaluationFlags::values);

      // Distribute the local values in the global vector
      fe_eval.distribute_local_to_global(dst);
    }
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::cell_local_apply_row (
    const dealii::MatrixFree<dim, number> &matfree_data,
    ParallelVector &dst,
    const ParallelVector &src,
    const std::pair<unsigned int, unsigned int> &cell_range) const
  {
    VectorizedArray<double> alpha_va;
    // Only first two template parameters always required
    // <dimension, n_fe_degree, quad_degree, n_components, number_type>
    FEEvaluation<dim, n_fe_degree, n_fe_degree + 1, 1, number> fe_eval(
      matfree_data);

    const unsigned int dofs_per_cell = fe_eval.dofs_per_cell;
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

    // Loop over the cells range we are working in this kernel
    for (unsigned int cell = cell_range.first; cell < cell_range.second; ++cell)
    {
      alpha_va = 0;

      for (unsigned int v = 0;
          v < matfree_data.n_active_entries_per_cell_batch(cell);
          ++v)
      {
        typename DoFHandler<dim>::cell_iterator cell_it = matfree_data.get_cell_iterator(
          cell, v);

        cell_it->get_dof_indices(local_dof_indices);

        // If row  is not local_dof_indices
        unsigned int idx = find_index(local_dof_indices, apply_on_row_index);
        if (idx == static_cast<unsigned int>(-1))
          return;

        //std::cout << "AQUÍ CELL  " << cell_it << "  index  " << apply_on_row_index
        //<< std::endl;
        //print_vector(local_dof_indices);

        // Get Material
        if (listen_to_material_id)
        {
          alpha_va[v] = (*alpha)[cell_it->material_id()];
        }
        else
        {
          alpha_va[v] = (*alpha)[(*materials)[cell_it->user_index()]];
        }

        // Reinit Values
        fe_eval.reinit(cell);

        // Read in the values of the source vector including the resolution constraints.
        // This stores u_cell.
        fe_eval.read_dof_values(src);

        // Compute only unit cell values  (not gradients or hessians)
        fe_eval.evaluate(EvaluationFlags::values);

        // Jacobi transformation:
        //  alpha * values(in real space) * JxW
        //AssertIndexRange(cell, materials->size());

        for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
          fe_eval.submit_value(alpha_va * fe_eval.get_value(q), q);

        // Summation over all quadrature points in the cell.
        // Only integrate the values, not the gradients
        fe_eval.integrate(EvaluationFlags::values);

        // Distribute the local values in the global vector
        fe_eval.distribute_local_to_global(dst);

      }
    }
  }
/**
 * @brief MatrixFree boundary-face kernel of the mass operator; it contributes
 *        nothing, since the mass matrix carries no boundary term.
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::cell_boundary_apply (
    const dealii::MatrixFree<dim, number> &matfree_data,
    ParallelVector &dst,
    const ParallelVector &src,
    const std::pair<unsigned int, unsigned int> &face_range) const
  {

    VectorizedArray<double> albedo_factor = 0;
    // Only first two template parameters always required
    // <dimension, n_fe_degree, quad_degree, n_components, number_type>
    FEFaceEvaluation<dim, n_fe_degree, n_fe_degree + 1, 1, number> face_eval(
      matfree_data);

    // Loop over the cells range we are working in this kernel
    for (unsigned int face = face_range.first; face < face_range.second;
        ++face)
    {
      types::boundary_id boundary_id = matfree_data.get_boundary_id(face);
      switch ((*boundary_conditions)[boundary_id])
      {
        case 0: // Zero Flux BC
          AssertRelease(false,
            "Zero Flux Bc not possible, fake it with albedo_factor=100.0");
          break;
        case 1: // Zero Current BC
          continue;
        case 2: // Vacuum BC
          albedo_factor = (bc_coeff);
          break;

        default: // Custom Albedo BC
          albedo_factor = (bc_coeff)
                          * (*albedo_factors)[(*boundary_conditions)[boundary_id]
                                              - 3];
          break;
      }

      // Reinit Values
      face_eval.reinit(face);

      // Compute only unit cell values not gradients
      face_eval.gather_evaluate(src, EvaluationFlags::values);

      // Jacobi transformation:
      //  alpha * values(in real space) * JxW
      //AssertIndexRange(cell, materials->size());

      for (unsigned int q = 0; q < face_eval.n_q_points; ++q)
        face_eval.submit_value(albedo_factor * face_eval.get_value(q), q);

      // Summation over all quadrature points in the cell.
      // Only integrate the values and gradients
      // and  Distribute the local values in the global vector
      face_eval.integrate_scatter(EvaluationFlags::values, dst);

    }
  }

/**
 * @brief MatrixFree inner-face kernel of the mass operator; unused, the
 *        operator is purely cell-local.
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::cell_face_apply (
    const dealii::MatrixFree<dim, number>&,
    ParallelVector&,
    const ParallelVector&,
    const std::pair<unsigned int, unsigned int>&) const
  {
    return;
  }

// ------------------------------------------------------------------ //
// ---------------------- ParallelVector operations ----------------- //
// ------------------------------------------------------------------ //
/**
 * @brief Vector Matrix multiplication. dst = Mat * src
 * The dst vector is deleted before the multiplication.
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::vmult (
    ParallelVector &dst,
    const ParallelVector &src) const
  {
    dst = 0;

    vmult_add(dst, src);
  }

/**
 * @brief Vector Matrix multiplication and addition of the previous results. dst += Mat * src
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::vmult_add (
    ParallelVector &dst,
    const ParallelVector &src) const
  {

    if (zero_matrix) // If zero matrix do not add anything
      return;

    if (boundary_req)
    {
      matfree_data.loop(&MassOperator::cell_local_apply,
        &MassOperator::cell_face_apply,
        &MassOperator::cell_boundary_apply, this, dst, src,
        /*zero_dst =*/false,
        MatrixFree<dim, number>::DataAccessOnFaces::none,
        MatrixFree<dim, number>::DataAccessOnFaces::none);
    }
    else
      matfree_data.cell_loop(&MassOperator::cell_local_apply, this, dst, src);

  }

/**
 * @brief Transpose product on deal.II distributed vectors: dst = A^T * src.
 *        The mass operator is symmetric, so this forwards to vmult().
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::Tvmult (
    ParallelVector &dst,
    const ParallelVector &src) const
  {
    dst = 0;
    vmult_add(dst, src);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::Tvmult_add (
    ParallelVector &dst,
    const ParallelVector &src) const
  {
    vmult_add(dst, src);
  }

// ------------------------------------------------------------------ //
// --------------- Now for PETScWrappers::MPI::Vector --------------- //
// ------------------------------------------------------------------ //
/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::vmult (
    PETScWrappers::MPI::Vector &dst,
    const PETScWrappers::MPI::Vector &src) const
  {
    dst = 0;

    vmult_add(dst, src);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::vmult_add (
    PETScWrappers::MPI::Vector &dst,
    const PETScWrappers::MPI::Vector &src) const
  {

    if (zero_matrix) // If zero matrix do not add anything
      return;

    // Reuse the scratch vectors: allocating and freeing two ghosted vectors
    // and a ReadWriteVector on every block product dominated this call.
    if (tmp_src.size() == 0)
    {
      matfree_data.initialize_dof_vector(tmp_dst);
      matfree_data.initialize_dof_vector(tmp_src);
    }
    ParallelVector &dst_vec = tmp_dst;
    ParallelVector &src_vec = tmp_src;

    copy_owned_from_petsc(src_vec, src);
    copy_owned_from_petsc(dst_vec, dst);

    if (boundary_req)
    {
      matfree_data.loop(&MassOperator::cell_local_apply,
        &MassOperator::cell_face_apply,
        &MassOperator::cell_boundary_apply, this, dst_vec, src_vec,
        /*zero_dst =*/false,
        MatrixFree<dim, number>::DataAccessOnFaces::values,
        MatrixFree<dim, number>::DataAccessOnFaces::values);
    }
    else
    {
      matfree_data.cell_loop(&MassOperator::cell_local_apply, this, dst_vec,
        src_vec);
    }

    copy_owned_to_petsc(dst, dst_vec);
  }

/**
 * @brief Accumulate only row @p row_dst of the product into the scalar @p dst.
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::vmult_add_row (
    double &dst,
    const PETScWrappers::MPI::Vector &src,
    unsigned int row_dst)
  {

    if (zero_matrix) // If zero matrix do not add anything
      return;

    ParallelVector dst_vec;
    ParallelVector src_vec;
    matfree_data.initialize_dof_vector(dst_vec);
    matfree_data.initialize_dof_vector(src_vec);

    LinearAlgebra::ReadWriteVector<double> rwv(src_vec.locally_owned_elements());
    rwv.import_elements(src, VectorOperation::insert);
    src_vec.import_elements(rwv, VectorOperation::insert);

    //rwv.import_elements(dst, VectorOperation::insert);
    //dst_vec.import_elements(rwv, VectorOperation::insert);
    apply_on_row_index = row_dst;

    if (boundary_req)
    {
      matfree_data.loop(&MassOperator::cell_local_apply,
        &MassOperator::cell_local_apply_row,
        &MassOperator::cell_boundary_apply, this, dst_vec, src_vec,
        /*zero_dst =*/false,
        MatrixFree<dim, number>::DataAccessOnFaces::values,
        MatrixFree<dim, number>::DataAccessOnFaces::values);
      // FIXME for apply_on_row
    }
    else
    {
      matfree_data.cell_loop(&MassOperator::cell_local_apply_row, this, dst_vec,
        src_vec);
    }
    dst = dst_vec[apply_on_row_index];

    std::cout << "DST : " << dst << std::endl;

  }

/**
 * @brief Transpose product on PETSc vectors: dst = A^T * src.
 *        The mass operator is symmetric, so this forwards to vmult().
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::Tvmult (
    PETScWrappers::MPI::Vector &dst,
    const PETScWrappers::MPI::Vector &src) const
  {
    dst = 0;
    vmult_add(dst, src);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::Tvmult_add (
    PETScWrappers::MPI::Vector &dst,
    const PETScWrappers::MPI::Vector &src) const
  {
    vmult_add(dst, src);
  }

// ------------------------------------------------------------------ //
// ----------------------- Now for (PETSc) Vec ---------------------- //
// ------------------------------------------------------------------ //
/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::vmult (
    Vec &dst,
    const Vec &src) const
  {
    // Vec is a pointer typedef: assigning to it would replace the handle
    // instead of zeroing the vector it refers to.
    VecSet(dst, 0);

    vmult_add(dst, src);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::vmult_add (
    Vec &dst,
    const Vec &src) const
  {

    if (zero_matrix) // If zero matrix do not add anything
      return;
    // Reuse the scratch vectors instead of allocating on every product.
    if (tmp_src.size() == 0)
    {
      matfree_data.initialize_dof_vector(tmp_src);
      matfree_data.initialize_dof_vector(tmp_dst);
    }
    ParallelVector &src_vec = tmp_src;
    ParallelVector &dst_vec = tmp_dst;

    copy_to_Vector(src_vec, src);
    copy_to_Vector(dst_vec, dst);

    if (boundary_req)
    {
      matfree_data.loop(&MassOperator::cell_local_apply,
        &MassOperator::cell_face_apply,
        &MassOperator::cell_boundary_apply, this, dst_vec, src_vec,
        /*zero_dst =*/false,
        MatrixFree<dim, number>::DataAccessOnFaces::none,
        MatrixFree<dim, number>::DataAccessOnFaces::none);
    }
    else
    {
      matfree_data.cell_loop(&MassOperator::cell_local_apply, this, dst_vec,
        src_vec);
    }
    copy_to_Vec(dst, dst_vec);
  }

/**
 * @brief Transpose product on raw PETSc Vec objects: dst = A^T * src.
 *        The mass operator is symmetric, so this forwards to vmult().
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::Tvmult (Vec &dst,
    const Vec &src) const
  {
    // Vec is a pointer typedef: assigning to it would replace the handle
    // instead of zeroing the vector it refers to.
    VecSet(dst, 0);
    vmult_add(dst, src);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void MassOperator<dim, n_fe_degree, number>::Tvmult_add (Vec &dst,
    const Vec &src) const
  {
    vmult_add(dst, src);
  }

// ----------- Explicit Instantations ----------- //
template class MassOperator<1, 1, double> ;
template class MassOperator<1, 2, double> ;
template class MassOperator<1, 3, double> ;
template class MassOperator<1, 4, double> ;
template class MassOperator<1, 5, double> ;

template class MassOperator<2, 1, double> ;
template class MassOperator<2, 2, double> ;
template class MassOperator<2, 3, double> ;
template class MassOperator<2, 4, double> ;
template class MassOperator<2, 5, double> ;

template class MassOperator<3, 1, double> ;
template class MassOperator<3, 2, double> ;
template class MassOperator<3, 3, double> ;
template class MassOperator<3, 4, double> ;
template class MassOperator<3, 5, double> ;

// -----------------------------------------------------------------------------------------------//
// -----------------------------------------------------------------------------------------------//
// -----------------------------------------------------------------------------------------------//
// -----------------------------------------------------------------------------------------------//

/**
 * @brief Constructor
 */
template <int dim, int n_fe_degree, typename number>
  PoissonOperator<dim, n_fe_degree, number>::PoissonOperator (
    dealii::MatrixFree<dim, number> &_matfree_data) :
      MatrixFreeOperators::Base<dim, ParallelVector>(),
      matfree_data(
        _matfree_data)
  {
    // Dummy initialization
    boundary_req = false;
    group = -1;

    constraints = NULL;

    materials = NULL;

    materials_vector = NULL;
    coef_val = NULL;
    coef_grad = NULL;

    boundary_conditions = NULL;
    albedo_factors = NULL;

    alpha_modes = false;
    bc_factor = 0.5;
    spn_albedo = false;

    inverse_diagonal = 0;
    apply_on_row_index = 0;
  }

/**
 * @brief Bytes held by the cached material coefficients and diagonal.
 */

template <int dim, int n_fe_degree, typename number>
  unsigned int PoissonOperator<dim, n_fe_degree, number>::size () const
  {
    return matfree_data.get_vector_partitioner()->size();
  }

/**
 * m()
 * @brief Return the number of rows in this matrix.
 */
template <int dim, int n_fe_degree, typename number>
  unsigned int PoissonOperator<dim, n_fe_degree, number>::m () const
  {
    return matfree_data.get_vector_partitioner()->size();
  }

/**
 * @brief Return the number of columns in this matrix.
 */
template <int dim, int n_fe_degree, typename number>
  unsigned int PoissonOperator<dim, n_fe_degree, number>::n () const
  {
    return matfree_data.get_vector_partitioner()->size();
  }

/**
 * @brief Release the material coefficients and the cached inverse diagonal.
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::clear ()
  {
    constraints = NULL;
    materials = NULL;
    materials_vector = NULL;
    coef_val = NULL;
    coef_grad = NULL;
    boundary_conditions = NULL;
    albedo_factors = NULL;

    boundary_req = false;

    // Release the cached inverse diagonal held by the deal.II base class.
    MatrixFreeOperators::Base<dim, ParallelVector>::clear();
  }

/**
 * @brief Cache the per-cell diffusion coefficient, removal cross section and
 *        boundary factors this operator needs, so that the MatrixFree kernels
 *        can read them without touching Materials again.
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::reinit (
    const unsigned int _group,
    const AffineConstraints<double> &_contraints,
    const Materials &_materials,
    const std::vector<unsigned int> &_materials_vec,
    const Vector<double> &_coef_val,
    const Vector<double> &_coef_grad,
    const std::vector<unsigned int> &_boundary_conditions,
    const std::vector<double> &_albedo_factors,
    const bool _alpha_modes,
    const double _bc_factor,
    const bool _spn_albedo)

  {
    // Easy access to problem structures
    group = _group;
    spn_albedo = _spn_albedo;

    constraints = &_contraints;

    materials = &_materials;
    materials_vector = &_materials_vec;
    coef_val = &_coef_val;
    coef_grad = &_coef_grad;
    boundary_conditions = &_boundary_conditions;
    albedo_factors = &_albedo_factors;
    bc_factor = _bc_factor;

    for (unsigned int bc = 0; bc < boundary_conditions->size(); bc++)
      if ((*boundary_conditions)[bc] > 1)
      {
        boundary_req = true;

        if ((*boundary_conditions)[bc] > 2)
          AssertRelease(albedo_index((*boundary_conditions)[bc])
                        < albedo_factors->size(),
            "Not enough Albedo_Factors for the albedo boundary condition "
            + num_to_str((*boundary_conditions)[bc]));
      }

    alpha_modes = _alpha_modes;
  }

/**
 * @brief Index of the factor of an albedo boundary condition inside
 *        Albedo_Factors, in whichever of the two conventions this block was
 *        reinit'ed with. See the reinit() declaration.
 */
template <int dim, int n_fe_degree, typename number>
  unsigned int PoissonOperator<dim, n_fe_degree, number>::albedo_index (
    const unsigned int boundary_condition) const
  {
    if (spn_albedo)
      return boundary_condition - 3;

    return (boundary_condition - 3) * materials->get_n_groups() + group;
  }

/**
 * @brief Weight of an albedo boundary face. The diffusion operators let the
 *        factor stand in for the 0.5 of a vacuum face, the SPN/SDPN ones let it
 *        scale the Marshak coefficient of the block, which is what their
 *        assembled counterparts do.
 */
template <int dim, int n_fe_degree, typename number>
  double PoissonOperator<dim, n_fe_degree, number>::albedo_weight (
    const unsigned int boundary_condition) const
  {
    const double factor = (*albedo_factors)[albedo_index(boundary_condition)];

    if (spn_albedo)
      return bc_factor * factor;

    return factor;
  }

template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::compute_diagonal ()
  {
    matfree_data.initialize_dof_vector(inverse_diagonal);

    unsigned int dummy = 0;
    this->matfree_data.cell_loop(&PoissonOperator::local_compute_diagonal, this,
      inverse_diagonal, dummy);

    IndexSet index_set(inverse_diagonal.locally_owned_elements());
    for (IndexSet::ElementIterator it = index_set.begin();
        it != index_set.end(); it++)
    {
      if (inverse_diagonal[*it] > 0 or inverse_diagonal[*it] < 0)
        inverse_diagonal[*it] = 1.0 / inverse_diagonal[*it];

    }

    inverse_diagonal.compress(VectorOperation::insert);
  }

template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::local_compute_diagonal (
    const MatrixFree<dim, number> &data,
    ParallelVector &dst,
    const unsigned int&,
    const std::pair<unsigned int, unsigned int> &cell_range) const
  {
    FEEvaluation<dim, n_fe_degree, n_fe_degree + 1, 1, number> fe_eval(data);
    AlignedVector<VectorizedArray<number> > diagonal(fe_eval.dofs_per_cell);
    VectorizedArray<double> sigma_va, D_va;
    for (unsigned int cell = cell_range.first; cell < cell_range.second;
        ++cell)
    {
      sigma_va = 0;
      D_va = 0;
      for (unsigned int v = 0; v < matfree_data.n_active_entries_per_cell_batch(cell);
          ++v)
      {
        typename DoFHandler<dim>::active_cell_iterator cell_it =
            matfree_data.get_cell_iterator(cell, v);

        // Composed geometries key the cross sections by material id; every
        // other geometry keys them by the cell user index.
        const unsigned int mat =
                                 materials->listen_to_material_id ?
                                     cell_it->material_id() :
                                     (*materials_vector)[cell_it->user_index()];

        D_va[v] = (*coef_grad)[mat];
        sigma_va[v] = (*coef_val)[mat];

      }

      fe_eval.reinit(cell);
      for (unsigned int i = 0; i < fe_eval.dofs_per_cell; ++i)
      {
        for (unsigned int j = 0; j < fe_eval.dofs_per_cell; ++j)
          fe_eval.submit_dof_value(VectorizedArray<number>(), j);
        fe_eval.submit_dof_value(make_vectorized_array<number>(1.), i);

        fe_eval.evaluate(EvaluationFlags::values | EvaluationFlags::gradients);
        for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
        {
          fe_eval.submit_value(sigma_va * fe_eval.get_value(q), q);
          fe_eval.submit_gradient(D_va * fe_eval.get_gradient(q), q);
        }
        fe_eval.integrate(EvaluationFlags::values | EvaluationFlags::gradients);
        diagonal[i] = fe_eval.get_dof_value(i);
      }
      for (unsigned int i = 0; i < fe_eval.dofs_per_cell; ++i)
        fe_eval.submit_dof_value(diagonal[i], i);
      fe_eval.distribute_local_to_global(dst);
    }
  }

/**
 * @brief MatrixFree cell kernel of the Poisson-like operator: apply
 *        D*grad(phi_i).grad(phi_j) + sigma_r*phi_i*phi_j over a cell range.
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::cell_local_apply (
    const dealii::MatrixFree<dim, number> &matfree_data,
    ParallelVector &dst,
    const ParallelVector &src,
    const std::pair<unsigned int, unsigned int> &cell_range) const
  {
    VectorizedArray<double> cell_va, gradient_va;
    // Only first two template parameters always required
    // <dimension, n_fe_degree, quad_degree, n_components, number_type>
    FEEvaluation<dim, n_fe_degree> fe_eval(matfree_data);

    // Loop over the cells range we are working in this kernel
    for (unsigned int cell = cell_range.first; cell < cell_range.second;
        ++cell)
    {
      cell_va = 0;
      gradient_va = 0;
      for (unsigned int v = 0; v < matfree_data.n_active_entries_per_cell_batch(cell);
          ++v)
      {
        typename DoFHandler<dim>::active_cell_iterator cell_it =
            matfree_data.get_cell_iterator(cell, v);

        const unsigned int mat =
                                 materials->listen_to_material_id ?
                                     cell_it->material_id() :
                                     (*materials_vector)[cell_it->user_index()];

        gradient_va[v] = (*coef_grad)[mat];
        cell_va[v] = (*coef_val)[mat];

      }

      // Reinit Values
      fe_eval.reinit(cell);

      // Read in the values of the source vector including the resolution constraints.
      // This stores u_cell.
      fe_eval.read_dof_values(src);

      // Compute only unit cell values and gradients (not hessians)
      fe_eval.evaluate(EvaluationFlags::values | EvaluationFlags::gradients);

      // Jacobi transformation:
      //  alpha * values(in real space) * JxW
      //AssertIndexRange(cell, materials->size());

      for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
        fe_eval.submit_value(cell_va * fe_eval.get_value(q), q);

      for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
        fe_eval.submit_gradient(gradient_va * fe_eval.get_gradient(q), q);

      // Summation over all quadrature points in the cell.
      // Only integrate the values and gradients
      fe_eval.integrate(EvaluationFlags::values | EvaluationFlags::gradients);

      // Distribute the local values in the global vector
      fe_eval.distribute_local_to_global(dst);
    }
  }

/**
 * @brief MatrixFree cell kernel that evaluates a single row of the operator
 * over @p cell_range, used by the vmult_add_row() path where only one
 * entry of the product is wanted.
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::cell_local_apply_row (
    const dealii::MatrixFree<dim, number> &matfree_data,
    ParallelVector &dst,
    const ParallelVector &src,
    const std::pair<unsigned int, unsigned int> &cell_range) const
  {
    VectorizedArray<double> cell_va, gradient_va;
    // Only first two template parameters always required
    // <dimension, n_fe_degree, quad_degree, n_components, number_type>
    FEEvaluation<dim, n_fe_degree> fe_eval(matfree_data);

    // Loop over the cells range we are working in this kernel
    for (unsigned int cell = cell_range.first; cell < cell_range.second;
        ++cell)
    {
      cell_va = 0;
      gradient_va = 0;
      for (unsigned int v = 0; v < matfree_data.n_active_entries_per_cell_batch(cell);
          ++v)
      {
        typename DoFHandler<dim>::active_cell_iterator cell_it =
            matfree_data.get_cell_iterator(cell, v);

        const unsigned int mat =
                                 materials->listen_to_material_id ?
                                     cell_it->material_id() :
                                     (*materials_vector)[cell_it->user_index()];

        gradient_va[v] = (*coef_grad)[mat];
        cell_va[v] = (*coef_val)[mat];

      }

      // Reinit Values
      fe_eval.reinit(cell);

      // Read in the values of the source vector including the resolution constraints.
      // This stores u_cell.
      fe_eval.read_dof_values(src);

      // Compute only unit cell values and gradients (not hessians)
      fe_eval.evaluate(EvaluationFlags::values | EvaluationFlags::gradients);

      // Jacobi transformation:
      //  alpha * values(in real space) * JxW
      //AssertIndexRange(cell, materials->size());

      for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
        fe_eval.submit_value(cell_va * fe_eval.get_value(q), q);

      for (unsigned int q = 0; q < fe_eval.n_q_points; ++q)
        fe_eval.submit_gradient(gradient_va * fe_eval.get_gradient(q), q);

      // Summation over all quadrature points in the cell.
      // Only integrate the values and gradients
      fe_eval.integrate(EvaluationFlags::values | EvaluationFlags::gradients);

      // Distribute the local values in the global vector
      fe_eval.distribute_local_to_global(dst);
    }
  }

/**
 * @brief MatrixFree boundary-face kernel: add the vacuum/albedo surface term.
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::cell_boundary_apply (
    const dealii::MatrixFree<dim, number> &matfree_data,
    ParallelVector &dst,
    const ParallelVector &src,
    const std::pair<unsigned int, unsigned int> &face_range) const
  {
    VectorizedArray<double> albedo_factor = 0;
    // Only first two template parameters always required
    // <dimension, n_fe_degree, quad_degree, n_components, number_type>
    FEFaceEvaluation<dim, n_fe_degree, n_fe_degree + 1, 1, number> face_eval(
      matfree_data);

    // Loop over the cells range we are working in this kernel
    for (unsigned int face = face_range.first; face < face_range.second;
        ++face)
    {
      types::boundary_id boundary_id = matfree_data.get_boundary_id(face);
      switch ((*boundary_conditions)[boundary_id])
      {
        case 0: // Zero Flux BC
          AssertRelease(false,
            "Zero Flux Bc not possible, fake it with albedo_factor=100.0");
          break;
        case 1: // Zero Current BC
          continue;
        case 2: // Vacuum BC
          albedo_factor = bc_factor;
          break;

        default: // Custom Albedo BC
          albedo_factor = albedo_weight(
            (*boundary_conditions)[boundary_id]);
          break;
      }

      // Reinit Values
      face_eval.reinit(face);

      // Compute only unit cell values not gradients
      face_eval.gather_evaluate(src, EvaluationFlags::values);

      // Jacobi transformation:
      //  alpha * values(in real space) * JxW
      //AssertIndexRange(cell, materials->size());

      for (unsigned int q = 0; q < face_eval.n_q_points; ++q)
        face_eval.submit_value(albedo_factor * face_eval.get_value(q), q);

      // Summation over all quadrature points in the cell.
      // Only integrate the values and gradients
      // and  Distribute the local values in the global vector
      face_eval.integrate_scatter(EvaluationFlags::values, dst);

    }
  }

/**
 * @brief MatrixFree inner-face kernel; unused, the operator couples cells only
 *        through the gradient term handled in the cell kernel.
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::cell_face_apply (
    const dealii::MatrixFree<dim, number>&,
    ParallelVector&,
    const ParallelVector&,
    const std::pair<unsigned int, unsigned int>&) const
  {
    return;
  }

// ------------------------------------------------------------------ //
// ---------------------- ParallelVector operations ----------------- //
// ------------------------------------------------------------------ //
/**
 * @brief Apply and accumulate, dst += A * src. Overrides
 *        MatrixFreeOperators::Base::apply_add(), which is how deal.II routes
 *        vmult() into this operator.
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::apply_add (ParallelVector &dst,
    const ParallelVector &src) const
  {
    vmult_add(dst, src);
  }

/**
 * @brief Vector Matrix multiplication. dst = Mat * src
 * The dst vector is deleted before the multiplication.
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::vmult (ParallelVector &dst,
    const ParallelVector &src) const
  {
    dst = 0;

    vmult_add(dst, src);
  }

/**
 * @brief Vector Matrix multiplication and addition of the previous results. dst += Mat * src
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::vmult_add (ParallelVector &dst,
    const ParallelVector &src) const
  {

    if (boundary_req)
    {
      matfree_data.loop(&PoissonOperator::cell_local_apply,
        &PoissonOperator::cell_face_apply,
        &PoissonOperator::cell_boundary_apply, this, dst, src,
        /*zero_dst =*/false,
        MatrixFree<dim, number>::DataAccessOnFaces::none,
        MatrixFree<dim, number>::DataAccessOnFaces::none);
    }
    else
      matfree_data.cell_loop(&PoissonOperator::cell_local_apply, this, dst,
        src);

  }

/**
 * @brief Transpose product on deal.II distributed vectors: dst = A^T * src.
 *        The operator is symmetric, so this forwards to vmult().
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::Tvmult (
    ParallelVector &dst,
    const ParallelVector &src) const
  {
    dst = 0;
    vmult_add(dst, src);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::Tvmult_add (
    ParallelVector &dst,
    const ParallelVector &src) const
  {
    vmult_add(dst, src);
  }

// ------------------------------------------------------------------ //
// --------------- Now for PETScWrappers::MPI::Vector --------------- //
// ------------------------------------------------------------------ //

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::vmult (
    PETScWrappers::MPI::Vector &dst,
    const PETScWrappers::MPI::Vector &src) const
  {
    dst = 0;

    vmult_add(dst, src);
  }

/**
 * @brief Vector Matrix multiplication only 1 row
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::vmult_add_row (
    double &dst,
    const PETScWrappers::MPI::Vector &src,
    unsigned int row_dst)
  {
    apply_on_row_index = row_dst;

    ParallelVector dst_vec;
    ParallelVector src_vec;
    matfree_data.initialize_dof_vector(dst_vec);
    matfree_data.initialize_dof_vector(src_vec);

    // src_vec = src
    LinearAlgebra::ReadWriteVector<double> rwv(src_vec.locally_owned_elements());
    rwv.import_elements(src, VectorOperation::insert);
    src_vec.import_elements(rwv, VectorOperation::insert);
    // dst_vec = dst
    // rwv.import_elements(dst, VectorOperation::insert);
    dst_vec.import_elements(rwv, VectorOperation::insert);

    if (boundary_req)
    {
      matfree_data.loop(&PoissonOperator::cell_local_apply_row,
        &PoissonOperator::cell_face_apply,
        &PoissonOperator::cell_boundary_apply, this, dst_vec, src_vec,
        /*zero_dst =*/false,
        MatrixFree<dim, number>::DataAccessOnFaces::none,
        MatrixFree<dim, number>::DataAccessOnFaces::none);
    }
    else
    {
      matfree_data.cell_loop(&PoissonOperator::cell_local_apply_row, this,
        dst_vec, src_vec);
    }

    // TODO
    dst = 0;
  }

/**
 * @brief Accumulate on PETSc vectors: dst += A * src.
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::vmult_add (
    PETScWrappers::MPI::Vector &dst,
    const PETScWrappers::MPI::Vector &src) const
  {

    // Reuse the scratch vectors instead of allocating on every product.
    if (tmp_src.size() == 0)
    {
      matfree_data.initialize_dof_vector(tmp_dst);
      matfree_data.initialize_dof_vector(tmp_src);
    }
    ParallelVector &dst_vec = tmp_dst;
    ParallelVector &src_vec = tmp_src;

    copy_owned_from_petsc(src_vec, src);
    copy_owned_from_petsc(dst_vec, dst);

    if (boundary_req)
    {
      matfree_data.loop(&PoissonOperator::cell_local_apply,
        &PoissonOperator::cell_face_apply,
        &PoissonOperator::cell_boundary_apply, this, dst_vec, src_vec,
        /*zero_dst =*/false,
        MatrixFree<dim, number>::DataAccessOnFaces::none,
        MatrixFree<dim, number>::DataAccessOnFaces::none);
    }
    else
    {
      matfree_data.cell_loop(&PoissonOperator::cell_local_apply, this,
        dst_vec, src_vec);
    }
    copy_owned_to_petsc(dst, dst_vec);

  }

/**
 * @brief Transpose product on PETSc vectors: dst = A^T * src.
 *        The operator is symmetric, so this forwards to vmult().
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::Tvmult (
    PETScWrappers::MPI::Vector &dst,
    const PETScWrappers::MPI::Vector &src) const
  {
    dst = 0;
    vmult_add(dst, src);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::Tvmult_add (
    PETScWrappers::MPI::Vector &dst,
    const PETScWrappers::MPI::Vector &src) const
  {
    vmult_add(dst, src);
  }

// ------------------------------------------------------------------ //
// ----------------------- Now for (PETSc) Vec ---------------------- //
// ------------------------------------------------------------------ //
/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::vmult (Vec &dst,
    const Vec &src) const
  {
    VecSet(dst, 0);
    vmult_add(dst, src);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::vmult_add (
    Vec &dst,
    const Vec &src) const
  {

    // Reuse the scratch vectors instead of allocating on every product.
    if (tmp_src.size() == 0)
    {
      matfree_data.initialize_dof_vector(tmp_src);
      matfree_data.initialize_dof_vector(tmp_dst);
    }
    ParallelVector &src_vec = tmp_src;
    ParallelVector &dst_vec = tmp_dst;

    copy_to_Vector(src_vec, src);
    copy_to_Vector(dst_vec, dst);

    if (boundary_req)
    {
      matfree_data.loop(&PoissonOperator::cell_local_apply,
        &PoissonOperator::cell_face_apply,
        &PoissonOperator::cell_boundary_apply, this, dst_vec, src_vec,
        /*zero_dst =*/false,
        MatrixFree<dim, number>::DataAccessOnFaces::none,
        MatrixFree<dim, number>::DataAccessOnFaces::none);
    }
    else
    {
      matfree_data.cell_loop(&PoissonOperator::cell_local_apply, this,
        dst_vec, src_vec);
    }
    copy_to_Vec(dst, dst_vec);

  }

/**
 * @brief Transpose product on raw PETSc Vec objects: dst = A^T * src.
 *        The operator is symmetric, so this forwards to vmult().
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::Tvmult (
    Vec &dst,
    const Vec &src) const
  {
    // Vec is a pointer typedef: assigning to it would replace the handle
    // instead of zeroing the vector it refers to.
    VecSet(dst, 0);
    vmult_add(dst, src);
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree, typename number>
  void PoissonOperator<dim, n_fe_degree, number>::Tvmult_add (
    Vec &dst,
    const Vec &src) const
  {
    vmult_add(dst, src);
  }

// ----------- Explicit Instantations ----------- //
template class PoissonOperator<1, 1, double> ;
template class PoissonOperator<1, 2, double> ;
template class PoissonOperator<1, 3, double> ;
template class PoissonOperator<1, 4, double> ;
template class PoissonOperator<1, 5, double> ;

template class PoissonOperator<2, 1, double> ;
template class PoissonOperator<2, 2, double> ;
template class PoissonOperator<2, 3, double> ;
template class PoissonOperator<2, 4, double> ;
template class PoissonOperator<2, 5, double> ;

template class PoissonOperator<3, 1, double> ;
template class PoissonOperator<3, 2, double> ;
template class PoissonOperator<3, 3, double> ;
template class PoissonOperator<3, 4, double> ;
template class PoissonOperator<3, 5, double> ;

