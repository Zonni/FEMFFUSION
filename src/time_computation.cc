/**
 * @file   time_computation.cc
 * @brief
 */

#include <deal.II/base/logstream.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/function.h>
#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/utilities.h>
#include <deal.II/base/timer.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/conditional_ostream.h>

#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_accessor.h>
#include <deal.II/grid/tria_iterator.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_refinement.h>
#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/grid/intergrid_map.h>
#include <deal.II/grid/grid_tools.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_accessor.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/dofs/dof_renumbering.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/numerics/vector_tools.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/error_estimator.h>

#include <deal.II/lac/vector.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/petsc_block_vector.h>
#include <deal.II/lac/petsc_precondition.h>
#include <deal.II/lac/petsc_matrix_base.h>
#include <deal.II/lac/petsc_solver.h>
#include <deal.II/lac/slepc_solver.h>

#include <fstream>
#include <iostream>

#include <petscksp.h>
#include <petscis.h>
#include <petscmat.h>

#include <string>
#include <math.h>

#include "../include/time_computation.h"
#include "../include/time_scheme.h"
#include "../include/utils.h"
#include "../include/io/printing.h"
#include "../include/io/materials.h"
#include "../include/io/perturbation.h"
#include "../include/eps_solvers/eps_solver.h"
#include "../include/matrix_operators/matrix_operators_petsc_time.h"
#include "../include/static_diffusion.h"

using namespace dealii;

/**
 * @brief
 */
template <int dim, int n_fe_degree>
  TimeNeutronDiffusion<dim, n_fe_degree>::TimeNeutronDiffusion (
    ParameterHandler &prm,
    StaticDiffusion<dim, n_fe_degree> &static_problem,
    const bool verbose,
    const bool silent,
    const bool to_run) :
      comm(MPI_COMM_WORLD),
      n_mpi_processes(Utilities::MPI::n_mpi_processes(comm)),
      this_mpi_process(Utilities::MPI::this_mpi_process(comm)),
      n_local_cells(numbers::invalid_unsigned_int),
      verbose_cout(std::cout, verbose and this_mpi_process == 0),
      cout(std::cout, !silent and this_mpi_process == 0),
      n_groups(static_problem.n_groups),
      n_dofs(static_problem.n_dofs),
      dof_handler(static_problem.dof_handler),
      constraints(static_problem.constraints),
      boundary_conditions(static_problem.boundary_conditions),
      n_assemblies(static_problem.n_assemblies),
      materials(static_problem.materials),
      perturbation(static_problem.perturbation),
      Rfree(comm, dof_handler, constraints),
      Mfree(comm, dof_handler, constraints),
      Tfree(comm, dof_handler, constraints),
      BMfree(comm, dof_handler, constraints),
      preconditioner(comm, verbose, Tfree, dof_handler, materials),
      assem_per_dim(materials.assem_per_dim)
  {

    locally_owned_dofs = dof_handler.locally_owned_dofs();
    local_dofs_vector.resize(n_groups);
    for (unsigned int g = 0; g < n_groups; ++g)
      local_dofs_vector[g] = locally_owned_dofs;

    DoFTools::extract_locally_relevant_dofs(dof_handler, locally_relevant_dofs);

    // Out parameters
    out_file = static_problem.out_file;
    out_flag = static_problem.out_flag;
    out_interval = prm.get_integer("Out_Interval");
    n_out_ref = static_problem.n_out_ref;
    print_rhs = false;

    std::string geo_type = prm.get("Geometry_Type");
    listen_to_material_id = (geo_type == "Composed");

    matrixfree_type_time = non_diagonal;
    matrixfree_type = static_problem.matrixfree_type;

    // Material parameters
    albedo_factors = static_problem.albedo_factors;
    prec_flag = prm.get_bool("Precursors_Flag");
    n_prec = materials.get_n_precursors();

    // 	Time parameters
    type_perturbation = prm.get("Type_Perturbation");
    t_end = prm.get_double("Time_End");
    //	rod_cusping = prm.get("Rod_Cusping_Method");
    time_scheme = prm.get("Distributed_Time_Scheme");
    lower_case(time_scheme);
    print_timefile = prm.get_bool("Print_Time_Dependent_Data");

    // Solver parameters
    init_delta_t = prm.get_double("Time_Delta");
    tol_ksp = static_problem.tol_ksp;
    // Same rule as the eigenvalue solvers: left at its declared default,
    // KSP_Tolerance yields a derived working value; any value set in the input
    // (or with -tol_ksp) is used exactly as given. 1e-6 moves the total power
    // of the 60 s Langenbuch transient by 1.4e-7 and saves a third of the run.
    if (tol_ksp == 1e-9)
      tol_ksp = 1e-6;

    type_preconditioner = prm.get("Type_Time_Preconditioner");
    initial_preconditioner = prm.get("Initial_Time_Preconditioner");

    // Adaptive timestep
    adaptive_timestep = false;

    step = 0;
    print_step = 1;
    delta_t.push_back(init_delta_t);
    sim_time = 0.0;
    power_total = 0.0;
    its = 0;
    old_its = 0;
    totalits = 0;
    reinit_step = 0;

    save_time = prm.get_bool("Save_Time");
    load_time = prm.get_bool("Load_Time");
    reinit_file = prm.get("Reinit_File");

    get_parameters_from_command_line();

    if (prec_flag == false)
    {
      n_prec = 0;
      materials.remove_precursors();
    }

    // Initialization
    delta_t.reserve(t_end / init_delta_t);
    time_vect.reserve(t_end / init_delta_t);
    power_vector.reserve(t_end / init_delta_t);

    // Initialize solver values
    pc = NULL;
    ksp = NULL;
    shell_T = NULL;

    // Initialize phi
    phi.reinit(local_dofs_vector, comm);
    static_problem.phi[0].compress(VectorOperation::insert);
    phi = static_problem.phi[0];
    phi_critic = static_problem.phi[0];

    verbose_cout << "Initialize the perturbation class" << std::endl;
    perturbation.init_transient();

    n_matsvecs = 0;

    if (to_run)
      this->run();
  }
// Here begins the important class EigenvalueProblem that defines all the problemlayed_fractions, delayed_decay_constants;
/**
 * @brief
 * It sets  up the precursors density function and make some other calculations
 * to perform the time integration.
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::init_time_computation ()
  {
    // Precursors coefficients calculations
    // a_hat, a_k,

    if (print_timefile)
    {
      std::string noi_file = out_file + ".nos";
      std::ofstream out3(noi_file.c_str(), std::ios::out);
    }

    E.reinit(local_dofs_vector, comm);
    shell_src.reinit(local_dofs_vector, comm);
    shell_dst.reinit(local_dofs_vector, comm);

    PCk.resize(n_prec);
    for (unsigned k = 0; k < n_prec; ++k)
      PCk[k].reinit(locally_owned_dofs, comm);

    phi.compress(VectorOperation::insert);

    // --------------------------------------------------------------------------

    if (is_implicit_precursor_scheme(time_scheme))
    {
      if (n_prec > 0)
        BMfree.reinit(materials, full_matrixfree);

      for (unsigned int k = 0; k < n_prec; ++k)
      {
        for (unsigned int ng = 0; ng < n_groups; ++ng)
          BMfree.vmult_add(ng, k, PCk[k], phi.block(ng));
        // Initial concentration of precursors Ck
        PCk[k] *= (1.0 / materials.get_delayed_decay_constant(0, k));
      }
    }
    else if (time_scheme == "semi-implicit-exponential")
    {

      // for semi-implicit-exponential
      BMfree.reinit(materials, full_matrixfree);
      assemble_spectrum_matrices();
      assemble_small_mass_matrix();

      Ck.resize(n_prec);
      for (unsigned np = 0; np < n_prec; ++np)
        Ck[np].reinit(locally_owned_dofs, comm);

      for (unsigned int k = 0; k < n_prec; ++k)
      {
        for (unsigned int ng = 0; ng < n_groups; ++ng)
          BMfree.vmult_add(ng, k, PCk[k], phi.block(ng));
        // Initial concentration of precursors Ck
        PCk[k] *= (1.0 / materials.get_delayed_decay_constant(0, k));

      }
    }
    else if (time_scheme == "semi-implicit-euler") // Here begins the important class EigenvalueProblem that defines all the problemlayed_fractions, delayed_decay_constants;
    {

      // for semi-implicit-euler
      BMfree.reinit(materials, full_matrixfree, listen_to_material_id);

      assemble_spectrum_matrices();
      assemble_small_mass_matrix();
      assemble_small_decay_matrix();
      assemble_small_time_decay_matrix();

      Ck.resize(n_prec);
      for (unsigned np = 0; np < n_prec; ++np)
        Ck[np].reinit(locally_owned_dofs, comm);

      for (unsigned int np = 0; np < n_prec; ++np)
      {
        for (unsigned int ng = 0; ng < n_groups; ++ng)
          BMfree.vmult_add(ng, np, PCk[np], phi.block(ng));

        KSPSolve(kspL[np], PCk[np], Ck[np]);
      }

    }

  }

/**
 * @brief It uses PETSc interface to get parameters from the command line options.
 * These parameters have always the highest priority.
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::get_parameters_from_command_line ()
  {

    // Booleans
    get_bool_from_options("-out_flag", out_flag);
    get_bool_from_options("-prec_flag", prec_flag);
    get_bool_from_options("-print_timefile", print_timefile);
    get_bool_from_options("-print_rhs", print_rhs);
    get_bool_from_options("-adaptive_timestep", adaptive_timestep);

    // Integers
    get_uint_from_options("-n_out_ref", n_out_ref);
    get_uint_from_options("-out_interval", out_interval);

    // Reals
    get_double_from_options("-init_delta_t", init_delta_t);
    get_double_from_options("-t_end", t_end);
    get_double_from_options("-tol_ksp", tol_ksp);

    // String
    get_string_from_options("-out_file", out_file);
    get_string_from_options("-time_scheme", time_scheme);
    get_string_from_options("-type_prec", type_preconditioner);
    get_string_from_options("-init_prec", initial_preconditioner);

    get_enum_from_options("-matrixfree_type_time", matrixfree_type_time);
  }


/*
 * @brief Assemble Time System
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::assemble_matrices ()
  {

    // Assemble the mass matrix
    // It is necessary to assemble all matrices even if the operators
    // do not change because the number of material (in rods) can be changed
    verbose_cout << "Rfree..." << std::endl;
    Rfree.reinit(materials, full_matrixfree, listen_to_material_id);

    verbose_cout << "Delayed fission matrices..." << std::endl;
    if (n_prec > 0)
      BMfree.reinit(materials, full_matrixfree, listen_to_material_id);

    if (n_prec > 0 and time_scheme == "semi-implicit-euler")
    {
      assemble_small_time_decay_matrix();

    }

    verbose_cout << "Tfree..." << std::endl;
    Tfree.reinit(materials, boundary_conditions, albedo_factors, delta_t[step],
      time_scheme, matrixfree_type_time, listen_to_material_id);

    if (shell_T == NULL)
    {
      MatCreateShell(comm, n_groups * locally_owned_dofs.n_elements(),
        n_groups * locally_owned_dofs.n_elements(), n_groups * n_dofs,
        n_groups * n_dofs, this, &shell_T);

      MatShellSetOperation(shell_T, MATOP_MULT,
        (void (*) ()) shell_time_matrix<dim, n_fe_degree>);
    }
    if (step == 0)
      cout << "  Memory consumption of the matrix: "
      << Tfree.memory_consumption() * 1e-6
      << " MB" << std::endl;

    print_matrices();
  }

/*
 * Assemble M matrix
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::assemble_small_time_decay_matrix ()
  {
    // Sparsity pattern, matrices and solvers are built once; each call only
    // refills the values, since the decay constants of a mixed material can
    // change under a moving rod. PETSc refactorises the ICC preconditioners
    // by itself when it sees the operator values change.
    const bool first_call = LP.empty();
    if (first_call)
    {
      LP.resize(n_prec);
      kspLP.resize(n_prec);

      DynamicSparsityPattern csp8(locally_relevant_dofs);
      DoFTools::make_sparsity_pattern(dof_handler, csp8, constraints, true);

      SparsityTools::distribute_sparsity_pattern(csp8,
        Utilities::MPI::all_gather(comm, dof_handler.n_locally_owned_dofs()),
        comm,
        locally_relevant_dofs);
      sp8.copy_from(csp8);

      for (unsigned int np = 0; np < n_prec; np++)
      {
        LP[np] = new PETScWrappers::MPI::SparseMatrix;
        LP[np]->reinit(locally_owned_dofs, locally_owned_dofs, sp8, comm);
      }
    }
    else
      for (unsigned int np = 0; np < n_prec; np++)
        *(LP[np]) = 0.0;

    // ---------------------------------------------------------------------

    // Set up the KSP solver
    std::vector<PC> pcLP(n_prec);

    QGauss<dim> quadrature_formula(n_fe_degree + 1);

    FEValues<dim> fe_values(dof_handler.get_fe(), quadrature_formula,
      update_values | update_gradients | update_quadrature_points
      | update_JxW_values);

    const unsigned int dofs_per_cell = dof_handler.get_fe().dofs_per_cell;
    const unsigned int n_q_points = quadrature_formula.size();

    FullMatrix<double> cell_LP(dofs_per_cell, dofs_per_cell);
    FullMatrix<double> cell_val(dofs_per_cell, dofs_per_cell);

    std::vector<unsigned int> local_dof_indices(dofs_per_cell);

    typename DoFHandler<dim>::active_cell_iterator cell =
                                                          dof_handler.begin_active(),
        endc = dof_handler.end();
    for (; cell != endc; ++cell)
      if (cell->is_locally_owned())
      {
        fe_values.reinit(cell);

        cell_val = 0.0;

//			unsigned int mat = materials.get_material_id(cell->user_index());
        // Get the material coefficients:
        const unsigned int mat = materials.get_material_id<dim>(cell);

        for (unsigned int q_pnt = 0; q_pnt < n_q_points; ++q_pnt)
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
            {

              cell_val(i, j) += fe_values.shape_value(i, q_pnt)
                                * fe_values.shape_value(j, q_pnt)
                                * fe_values.JxW(q_pnt);

            }

        cell->get_dof_indices(local_dof_indices);

        for (unsigned np = 0; np < n_prec; np++)
        {
          double coeff = (1.0 / delta_t[step]
                          + materials.get_delayed_decay_constant(mat, np));
          cell_LP.equ(coeff, cell_val);
          constraints.distribute_local_to_global(cell_LP,
            local_dof_indices, *(LP[np]));
        }

      }

    for (unsigned np = 0; np < n_prec; np++)
    {
      LP[np]->compress(VectorOperation::add);
      if (!first_call)
        continue;

      KSP *subksp;
      PC subpc;
      PetscInt n_local, i;

      KSPCreate(comm, &kspLP[np]);
      KSPGetPC(kspLP[np], &pcLP[np]);
      KSPSetTolerances(kspLP[np], tol_ksp, 0.0, PETSC_DEFAULT, 200);
      KSPSetType(kspLP[np], KSPCG);
      PCSetType(pcLP[np], PCBJACOBI);
      PCFactorSetShiftType(pcLP[np], MAT_SHIFT_NONZERO);
      PCFactorSetMatOrderingType(pcLP[np], MATORDERINGRCM);
      KSPSetInitialGuessNonzero(kspLP[np], PETSC_TRUE);
      KSPSetFromOptions(kspLP[np]);
      KSPSetNormType(kspLP[np], KSP_NORM_UNPRECONDITIONED);
      KSPSetOperators(kspLP[np], *LP[np], *LP[np]);
      KSPSetUp(kspLP[np]);

      PCBJacobiGetSubKSP(pcLP[np], &n_local, NULL, &subksp);
      for (i = 0; i < n_local; i++)
      {
        KSPSetType(subksp[i], KSPPREONLY);
        KSPGetPC(subksp[i], &subpc);
        PCSetType(subpc, PCICC);
        PCFactorSetShiftType(subpc, MAT_SHIFT_NONZERO);
        PCFactorSetMatOrderingType(subpc, MATORDERINGRCM);
      }
    }

  }

/*
 * Assemble M matrix
 */
// TODO pass to matrixfree
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::assemble_spectrum_matrices ()
  {

    if (X.size() < 1)
    {

      X.resize(n_prec,
        std::vector<PETScWrappers::MPI::SparseMatrix*>(n_groups));
      // Making and allocating matrices
      DynamicSparsityPattern csp6(locally_relevant_dofs);
      DoFTools::make_sparsity_pattern(dof_handler, csp6, constraints, true);

      SparsityTools::distribute_sparsity_pattern(csp6,
        Utilities::MPI::all_gather(comm, dof_handler.n_locally_owned_dofs()),
        comm,
        locally_relevant_dofs);
      sp6.copy_from(csp6);

//		sp6.compress();

      for (unsigned int np = 0; np < n_prec; np++)
        for (unsigned int ng = 0; ng < n_groups; ng++)
        {
          X[np][ng] = new PETScWrappers::MPI::SparseMatrix;
          X[np][ng]->reinit(locally_owned_dofs, locally_owned_dofs, sp6,
            comm);
          ;
        }

    }
    else
    {
      for (unsigned int np = 0; np < n_prec; np++)
        for (unsigned int ng = 0; ng < n_groups; ng++)
          *X[np][ng] = 0.0;
    }

    // ---------------------------------------------------------------------

    QGauss<dim> quadrature_formula(n_fe_degree + 1);

    FEValues<dim> fe_values(dof_handler.get_fe(), quadrature_formula,
      update_values | update_gradients | update_quadrature_points
      | update_JxW_values);

    const unsigned int dofs_per_cell = dof_handler.get_fe().dofs_per_cell;
    const unsigned int n_q_points = quadrature_formula.size();

    FullMatrix<double> cell_X(dofs_per_cell, dofs_per_cell);
    FullMatrix<double> cell_val(dofs_per_cell, dofs_per_cell);

    std::vector<unsigned int> local_dof_indices(dofs_per_cell);

    std::vector<unsigned int> matvec = materials.get_materials_vector();

    typename DoFHandler<dim>::active_cell_iterator cell =
                                                          dof_handler.begin_active(),
        endc = dof_handler.end();
    for (; cell != endc; ++cell)
      if (cell->is_locally_owned())
      {
        fe_values.reinit(cell);

        cell_val = 0.0;

//			unsigned int mat = materials.get_material_id(cell->user_index());

        // Get the material coefficients:
        const unsigned int mat = materials.get_material_id<dim>(cell);
//
//			std::cout<<"cell: "<<cell<<std::endl;
//			std::cout<<"cell: "<<cell->user_index()<<std::endl;
//			std::cout<<"mat: "<<mat<<std::endl;
//			std::cout<<": "<<matvec[cell->user_index()]<<std::endl;
//        verbose_cout << "Cell index " << cell->user_index() << " with  mat "
//        << mat + 1
//        << std::endl;

        for (unsigned int q_pnt = 0; q_pnt < n_q_points; ++q_pnt)
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
            {

              cell_val(i, j) += fe_values.shape_value(i, q_pnt)
                                * fe_values.shape_value(j, q_pnt)
                                * fe_values.JxW(q_pnt);

            }

        cell->get_dof_indices(local_dof_indices);

        for (unsigned np = 0; np < n_prec; np++)
          for (unsigned ng = 0; ng < n_groups; ng++)
          {
            double coeff = materials.get_delayed_decay_constant(mat, np)
                           * materials.get_delayed_spectra(mat, np, ng);

            cell_X.equ(coeff, cell_val);
            constraints.distribute_local_to_global(cell_X,
              local_dof_indices, *(X[np][ng]));
          }

      }

    for (unsigned np = 0; np < n_prec; np++)
      for (unsigned ng = 0; ng < n_groups; ng++)
      {
        X[np][ng]->compress(VectorOperation::add);
      }

  }

/*
 * Assemble M matrix
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::assemble_small_mass_matrix ()
  {

    if (P.n() < 1)
    {

      // Making and allocating matrices
      DynamicSparsityPattern csp7(locally_relevant_dofs);
      DoFTools::make_sparsity_pattern(dof_handler, csp7, constraints, true);

      SparsityTools::distribute_sparsity_pattern(csp7,
        Utilities::MPI::all_gather(comm, dof_handler.n_locally_owned_dofs()),
        comm,
        locally_relevant_dofs);
      sp7.copy_from(csp7);

      P.reinit(locally_owned_dofs, locally_owned_dofs, sp7, comm);
    }
    else
    {
      P = 0.0;
    }

    // ---------------------------------------------------------------------

    QGauss<dim> quadrature_formula(n_fe_degree + 1);

    FEValues<dim> fe_values(dof_handler.get_fe(), quadrature_formula,
      update_values | update_gradients | update_quadrature_points
      | update_JxW_values);

    const unsigned int dofs_per_cell = dof_handler.get_fe().dofs_per_cell;
    const unsigned int n_q_points = quadrature_formula.size();

    FullMatrix<double> cell_P(dofs_per_cell, dofs_per_cell);

    std::vector<unsigned int> local_dof_indices(dofs_per_cell);

    typename DoFHandler<dim>::active_cell_iterator cell =
                                                          dof_handler.begin_active(),
        endc = dof_handler.end();
    for (; cell != endc; ++cell)
      if (cell->is_locally_owned())
      {
        fe_values.reinit(cell);

        cell_P = 0.0;

        for (unsigned int q_pnt = 0; q_pnt < n_q_points; ++q_pnt)
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
            {

              cell_P(i, j) += fe_values.shape_value(i, q_pnt)
                              * fe_values.shape_value(j, q_pnt)
                              * fe_values.JxW(q_pnt);

            }

        cell->get_dof_indices(local_dof_indices);

        constraints.distribute_local_to_global(cell_P, local_dof_indices,
          P);

      }

    P.compress(VectorOperation::add);

    // Set up the KSP solver
    PC pcP;
    KSP *subksp;
    PC subpc;
    PetscInt n_local, i;

    KSPCreate(comm, &kspP);
    KSPGetPC(kspP, &pcP);
    KSPSetTolerances(kspP, tol_ksp, 0.0, PETSC_DEFAULT, 200);
    KSPSetType(kspP, KSPCG);
    PCSetType(pcP, PCBJACOBI);
    PCFactorSetShiftType(pcP, MAT_SHIFT_NONZERO);
    PCFactorSetMatOrderingType(pcP, MATORDERINGRCM);
    KSPSetInitialGuessNonzero(kspP, PETSC_TRUE);
    KSPSetFromOptions(kspP);
    KSPSetNormType(kspP, KSP_NORM_UNPRECONDITIONED);
    KSPSetOperators(kspP, P, P);
    KSPSetUp(kspP);

    PCBJacobiGetSubKSP(pcP, &n_local, NULL, &subksp);
    for (i = 0; i < n_local; i++)
    {
      KSPSetType(subksp[i], KSPPREONLY);
      KSPGetPC(subksp[i], &subpc);
      PCSetType(subpc, PCICC);
      PCFactorSetShiftType(subpc, MAT_SHIFT_NONZERO);
      PCFactorSetMatOrderingType(subpc, MATORDERINGRCM);
    }

  }

/*
 * Assemble M matrix
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::assemble_small_decay_matrix ()
  {

    if (L.size() < 1)
    {

      L.resize(n_prec);
      kspL.resize(n_prec);

      // Making and allocating matrices
      DynamicSparsityPattern csp9(locally_relevant_dofs);
      DoFTools::make_sparsity_pattern(dof_handler, csp9, constraints, true);

      SparsityTools::distribute_sparsity_pattern(csp9,
        Utilities::MPI::all_gather(comm, dof_handler.n_locally_owned_dofs()),
        comm,
        locally_relevant_dofs);
      sp9.copy_from(csp9);

      for (unsigned int np = 0; np < n_prec; np++)
      {
        L[np] = new PETScWrappers::MPI::SparseMatrix;
        L[np]->reinit(locally_owned_dofs, locally_owned_dofs, sp9, comm);
        ;
      }

    }
    else
    {
      for (unsigned int np = 0; np < n_prec; np++)
        *L[np] = 0.0;
    }

    // ---------------------------------------------------------------------

    // Set up the KSP solver
    std::vector<PC> pcL(n_prec);

    QGauss<dim> quadrature_formula(n_fe_degree + 1);

    FEValues<dim> fe_values(dof_handler.get_fe(), quadrature_formula,
      update_values | update_gradients | update_quadrature_points
      | update_JxW_values);

    const unsigned int dofs_per_cell = dof_handler.get_fe().dofs_per_cell;
    const unsigned int n_q_points = quadrature_formula.size();

    FullMatrix<double> cell_L(dofs_per_cell, dofs_per_cell);
    FullMatrix<double> cell_val(dofs_per_cell, dofs_per_cell);

    std::vector<unsigned int> local_dof_indices(dofs_per_cell);

    typename DoFHandler<dim>::active_cell_iterator cell =
                                                          dof_handler.begin_active(),
        endc = dof_handler.end();
    for (; cell != endc; ++cell)
      if (cell->is_locally_owned())
      {
        fe_values.reinit(cell);

        cell_val = 0.0;

//			unsigned int mat = materials.get_material_id(cell->user_index());
        // Get the material coefficients:
        const unsigned int mat = materials.get_material_id<dim>(cell);

        for (unsigned int q_pnt = 0; q_pnt < n_q_points; ++q_pnt)
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
            {

              cell_val(i, j) += fe_values.shape_value(i, q_pnt)
                                * fe_values.shape_value(j, q_pnt)
                                * fe_values.JxW(q_pnt);

            }

        cell->get_dof_indices(local_dof_indices);

        for (unsigned np = 0; np < n_prec; np++)
        {
          double coeff = materials.get_delayed_decay_constant(mat, np);
          cell_L.equ(coeff, cell_val);
          constraints.distribute_local_to_global(cell_L,
            local_dof_indices, *(L[np]));
        }

      }

    for (unsigned np = 0; np < n_prec; np++)
    {
      L[np]->compress(VectorOperation::add);

      KSP *subksp;
      PC subpc;
      PetscInt n_local, i;

      KSPCreate(comm, &kspL[np]);
      KSPGetPC(kspL[np], &pcL[np]);
      KSPSetTolerances(kspL[np], tol_ksp, 0.0, PETSC_DEFAULT, 200);
      KSPSetType(kspL[np], KSPCG);
      PCSetType(pcL[np], PCBJACOBI);
      PCFactorSetShiftType(pcL[np], MAT_SHIFT_NONZERO);
      PCFactorSetMatOrderingType(pcL[np], MATORDERINGRCM);
      KSPSetInitialGuessNonzero(kspL[np], PETSC_TRUE);
      KSPSetFromOptions(kspL[np]);
      KSPSetNormType(kspL[np], KSP_NORM_UNPRECONDITIONED);
      KSPSetOperators(kspL[np], *L[np], *L[np]);
      KSPSetUp(kspL[np]);

      PCBJacobiGetSubKSP(pcL[np], &n_local, NULL, &subksp);
      for (i = 0; i < n_local; i++)
      {
        KSPSetType(subksp[i], KSPPREONLY);
        KSPGetPC(subksp[i], &subpc);
        PCSetType(subpc, PCICC);
        PCFactorSetShiftType(subpc, MAT_SHIFT_NONZERO);
        PCFactorSetMatOrderingType(subpc, MATORDERINGRCM);
      }

    }

  }

/*
 * @brief Compute the RHS called E
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::print_matrices ()
  {

    std::string print_time_matrices_matlab;

    get_string_from_options("-print_time_matrices_matlab",
      print_time_matrices_matlab);

    if (!print_time_matrices_matlab.empty())
    {

      AssertRelease(matrixfree_type_time == full_allocated,
        "The matrices must be allocated to print");

//		std::string name_file;
//		name_file.append(print_time_matrices_matlab.begin(),print_time_matrices_matlab.end()-2);
//		name_file.append("_" + std::to_string(step)+".m");
//		out_matlab.open(name_file.c_str(), std::ios::out);

      for (unsigned int g1 = 0; g1 < n_groups; g1++)
        for (unsigned int g2 = 0; g2 < n_groups; g2++)
        {

          std::string name_file;
          name_file.append(print_time_matrices_matlab.begin(),
            print_time_matrices_matlab.end() - 2);
          name_file.append(
            "_s" + std::to_string(step) + "_b"
            + std::to_string(g1 + 1)
            + std::to_string(g2 + 1) + ".m");
          out_matlab.open(name_file.c_str(), std::ios::out);

          std::string name = "T" + std::to_string(g1 + 1)
                             + std::to_string(g2 + 1);
          print_matrix_in_matlab(Tfree.block(g1, g2), name, out_matlab,
            12);

          out_matlab.close();
        }

//		out_matlab << "T{" + std::to_string(step+1) + "}= [";
//		for (unsigned int g1 = 0; g1 < n_groups; g1++) {
//			for (unsigned int g2 = 0; g2 < n_groups; g2++) {
//				out_matlab << "T" + num_to_str(g1 + 1) + num_to_str(g2 + 1) << " ";
//			}
//			out_matlab << ";" << std::endl;
//		}
//		out_matlab << "];"<<std::endl;
//
//		for (unsigned int g1 = 0; g1 < n_groups; g1++)
//			for (unsigned int g2 = 0; g2 < n_groups; g2++) {
//				out_matlab<< "clear T" + std::to_string(g1 + 1)
//								+ std::to_string(g2 + 1)<< ";"<< std::endl;
//			}

    }

    std::string print_time_matrices_python;

    get_string_from_options("-print_time_matrices_python",
      print_time_matrices_python);

    if (!print_time_matrices_python.empty())
    {

//		std::string name_file;
//		name_file.append(print_time_matrices_python.begin(),print_time_matrices_python.end()-3);
//		name_file.append("_" + std::to_string(step)+".py");
//
//		AssertRelease(matrixfree_type==full_allocated,"The matrices must be allocated to print");
//
//		out_matlab.open(name_file.c_str(), std::ios::out);
//
//		out_matlab<<"import numpy as np"<<std::endl;
//		out_matlab<<"import scipy.sparse as sp"<<std::endl;
//		out_matlab<<"from scipy.sparse import csr_matrix"<<std::endl;

      for (unsigned int g1 = 0; g1 < n_groups; g1++)
        for (unsigned int g2 = 0; g2 < n_groups; g2++)
        {
          std::string name_file;
          name_file.append(print_time_matrices_python.begin(),
            print_time_matrices_python.end() - 3);
          name_file.append(
            "_" + std::to_string(step) + std::to_string(g1)
            + std::to_string(g2)
            + ".py");

          out_matlab.open(name_file.c_str(), std::ios::out);
          out_matlab << "import numpy as np" << std::endl;
          out_matlab << "import scipy.sparse as sp" << std::endl;
          out_matlab << "from scipy.sparse import csr_matrix"
                     << std::endl;

          std::string name = "T" + std::to_string(g1)
                             + std::to_string(g2);
          print_matrix_in_python(Tfree.block(g1, g2), name, out_matlab,
            12);

          out_matlab.close();
        }

//		for (unsigned int g1 = 0; g1 < n_groups; g1++) {
//			out_matlab << "r"<<num_to_str(g1)<<"= T" + num_to_str(g1) + num_to_str(0)<<std::endl;
//
//			for (unsigned int g2 = 1; g2 < n_groups; g2++) {
//				out_matlab << "r"<<num_to_str(g1)<<"=sp.hstack(( r"<<num_to_str(g1)<<
//						","<< "T" + num_to_str(g1) + num_to_str(g2)<<"), format='csr');" <<std::endl;
//			}
//
//			if (g1==0)
//				out_matlab << "T=r0;"<<std::endl;
//			else
//			out_matlab << "T=sp.vstack((T,"<<"r" + num_to_str(g1)<<"),format='csr');"<<std::endl;
//
//		}

//		for (unsigned int g1 = 0; g1 < n_groups; g1++)
//			for (unsigned int g2 = 0; g2 < n_groups; g2++) {
//				out_matlab<< "del T" + std::to_string(g1)
//								+ std::to_string(g2)<< ";"<< std::endl;
//			}

    }

  }

/*
 * @brief Compute the RHS called E
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::compute_RHS ()
  {
    double exp_factor;

    // E =R*phi_old
    Rfree.vmult(E, phi);
    E *= 1 / delta_t[step];

    if (is_implicit_precursor_scheme(time_scheme))
    {
      // Precursors term
      std::vector<PETScWrappers::MPI::BlockVector> XCk(n_prec);
      for (unsigned int np = 0; np < n_prec; np++)
      {
        XCk[np].reinit(local_dofs_vector, comm);

        for (unsigned int ng = 0; ng < n_groups; ng++)
          XCk[np].block(ng).equ(materials.get_delayed_spectra(0, np, ng),
            PCk[np]);
      }

      for (unsigned int p = 0; p < n_prec; ++p)
      {
        exp_factor = materials.get_delayed_decay_constant(0, p)
                     * precursor_decay_factor(time_scheme,
                       materials.get_delayed_decay_constant(0, p), delta_t[step]);
        E.add(exp_factor, XCk[p]);
      }
    }
    else if (time_scheme == "semi-implicit-exponential"
             or time_scheme == "semi-implicit-euler")
    {

      PETScWrappers::MPI::BlockVector XCp;
      XCp.reinit(local_dofs_vector, comm);

      // Obtain Ck
      if (time_scheme == "semi-implicit-exponential")
        for (unsigned int p = 0; p < n_prec; p++)
          KSPSolve(kspP, PCk[p], Ck[p]);

      // Precursors term
      for (unsigned int p = 0; p < n_prec; ++p)
      {
        XCp *= 0.0;
        for (unsigned int g = 0; g < n_groups; ++g)
        {
          X[p][g]->vmult_add(XCp.block(g), Ck[p]);
        }
        E.add(1.0, XCp);
      }
    }
    else
    {
      AssertRelease(false, "Time scheme not available");
    }

    if (print_rhs)
    {

      std::string print_time_matrices_matlab;
      get_string_from_options("-print_time_matrices_matlab",
        print_time_matrices_matlab);

      if (!print_time_matrices_matlab.empty())
      {

        std::string name_file;
        name_file.append(print_time_matrices_matlab.begin(),
          print_time_matrices_matlab.end() - 2);
        name_file.append("_s" + std::to_string(step) + "_e.m");
        out_matlab.open(name_file.c_str(), std::ios::out);

        print_block_vector_in_matlab(E, name_file, out_matlab, 12);

        out_matlab.close();
      }

      std::string print_time_matrices_python;
      get_string_from_options("-print_time_matrices_python",
        print_time_matrices_python);

      if (!print_time_matrices_python.empty())
      {

        for (unsigned int g1 = 0; g1 < n_groups; g1++)
        {
          std::string name = "E" + std::to_string(g1);
          print_vector_in_python(E.block(g1), name, out_matlab, 12);
        }

        out_matlab << "E=[];" << std::endl;
        out_matlab << "E=np.array(E);" << std::endl;
        for (unsigned int g1 = 0; g1 < n_groups; g1++)
          out_matlab << "E=np.append(E,E" + std::to_string(g1) + ");";

        for (unsigned int g1 = 0; g1 < n_groups; g1++)
          out_matlab << "del E" + std::to_string(g1) + ";";

        out_matlab.close();
      }
    }

  }

/*
 * @brief solve_LHS
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::solve_LHS ()
  {

    PETScWrappers::MPI::Vector phivec(comm, n_groups * n_dofs,
      n_groups * locally_owned_dofs.n_elements());
    PETScWrappers::MPI::Vector Evec(comm, n_groups * n_dofs,
      n_groups * locally_owned_dofs.n_elements());

    if (type_perturbation != "Step_Change_Material" or step < 2 or reinit_step < 2)
    {

      // Setup the preconditioner
      verbose_cout << "   setup_preconditioner... " << std::flush;
      setup_preconditioner();
      verbose_cout << "   Done!!: " << std::endl;
    }

    // The operator object and the shell matrix persist across steps (their
    // coefficients are refreshed in place by assemble_matrices), so the
    // Krylov solver is created once and keeps its workspace.
    if (ksp == NULL)
    {
      KSPCreate(comm, &ksp);
      KSPGetPC(ksp, &pc);
      KSPSetTolerances(ksp, tol_ksp, 0.0, PETSC_DEFAULT, 3000);
      // FGMRES tolerates an inexact, varying preconditioner, which is what
      // the loose inner block solves make it; -time_ksp_type gmres restores
      // the old outer solver.
      std::string ksp_type = "fgmres";
      get_string_from_options("-time_ksp_type", ksp_type);
      KSPSetType(ksp, (ksp_type == "gmres") ? KSPGMRES : KSPFGMRES);
      PCSetType(pc, PCSHELL);
      PCShellSetApply(pc, apply_preconditioner<dim, n_fe_degree>);
      PCShellSetContext(pc, this);
      KSPSetNormType(ksp, KSP_NORM_UNPRECONDITIONED);
      KSPSetInitialGuessNonzero(ksp, PETSC_TRUE);
      KSPSetFromOptions(ksp);

      KSPSetOperators(ksp, shell_T, shell_T);
      KSPSetUp(ksp);
    }

    copy_to_Vec(Evec, E);
    copy_to_Vec(phivec, phi);

    KSPSolve(ksp, Evec, phivec);
    copy_to_BlockVector(phi, phivec);

    old_its = its;
    its = 0;
    KSPGetIterationNumber(ksp, &its);

    // Nothing used to check this, so a preconditioner bad enough to exhaust
    // the iteration cap would let the transient march on with an unconverged
    // step and no warning at all.
    KSPConvergedReason reason;
    KSPGetConvergedReason(ksp, &reason);
    AssertRelease(reason > 0,
      "The time step linear solver did not converge at step " + num_to_str(step)
        + " (PETSc reason " + num_to_str(static_cast<int>(reason))
        + ", " + num_to_str(its) + " of at most 3000 iterations). "
          "Try a different Initial_Time_Preconditioner or "
          "Type_Time_Preconditioner.");
    solver_its.push_back(its);
    cpu_time.push_back(timer.wall_time());
    totalits += its;

    if (step % out_interval == 0)
      verbose_cout << "   its: " << its << std::endl;

    solve_precursors();

    phivec.clear();
    Evec.clear();
  }

/*
 * @brief solve_LHS
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::solve_precursors ()
  {

    double expFactor, ak;
    PETScWrappers::MPI::Vector Mxphi(locally_owned_dofs, comm);

    if (is_implicit_precursor_scheme(time_scheme)
        or time_scheme == "semi-implicit-exponential")
    {
      // Computation of XC_k
      for (unsigned int k = 0; k < n_prec; ++k)
      {
        Mxphi = 0.0;
        for (unsigned int ng = 0; ng < n_groups; ++ng)
          BMfree.vmult_add(ng, k, Mxphi, phi.block(ng));

        // In Ck_update it is accumulated the produced precursors
        const double lambda = materials.get_delayed_decay_constant(0, k);
        expFactor = precursor_decay_factor(time_scheme, lambda, delta_t[step]);
        ak = precursor_production_factor(time_scheme, lambda, delta_t[step]);
        //Computes Ck = expFactor *  Ck[k] + ak* Mxphi;
        PCk[k].sadd(expFactor, ak, Mxphi);

      }

      Mxphi.clear();

    }
    else if (time_scheme == "semi-implicit-euler")
    {

      for (unsigned int p = 0; p < n_prec; p++)
      {
        PCk[p] *= 0.0;
        P.vmult(PCk[p], Ck[p]);
        PCk[p] /= delta_t[step];
      }

      PETScWrappers::MPI::Vector Mxphi(locally_owned_dofs, comm);

      // Computation of XC_k
      for (unsigned int np = 0; np < n_prec; ++np)
      {
        Mxphi *= 0.0;

        for (unsigned int ng = 0; ng < n_groups; ++ng)
          BMfree.vmult_add(ng, np, Mxphi, phi.block(ng));

        PCk[np].add(1.0, Mxphi);

        KSPSolve(kspLP[np], PCk[np], Ck[np]);

      }

      Mxphi.clear();

    }
    else
    {
      AssertRelease(false, "Invalid type of time scheme.");
    }
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::setup_preconditioner ()
  {

    /*
     * Setup the initial preconditioners
     */
    preconditioner.reinit();
    if (initial_preconditioner == "gs-cgilu")
    {
      AssertRelease(matrixfree_type_time != full_matrixfree,
        "The gs-gcilu preconditioner is not compatible with full_matrixfree format");
      if (step == 0 or reinit_step == 0 or its > 100)
      {
        if (reinit_step != 0)
          preconditioner.ksp_destroy();
        preconditioner.pc_gs_setup();
      }
    }
    else if (initial_preconditioner == "diagonal")
    {
      // Built once, like the Gauss-Seidel setup above: these were rebuilt on
      // every step, which is both wasteful and not comparable with gs-cgilu.
      if (step == 0 or reinit_step == 0)
        preconditioner.pc_diagonal_setup();
    }
    else if (initial_preconditioner == "multilevel")
    {
      if (step == 0 or reinit_step == 0)
        preconditioner.pc_multilevel_setup();
    }
    else if (initial_preconditioner == "chebyshev")
    {
      if (step == 0 or reinit_step == 0)
        preconditioner.pc_chebyshev_setup();
    }
    else
      AssertRelease(false,
        "Not a valid Initial_Time_Preconditioner: " + initial_preconditioner
          + "\n Valid options are gs-cgilu (default), diagonal, multilevel "
            "and chebyshev.");

    /*
     * Setup the type of preconditioners
     */
    preconditioner.initial_preconditioner = initial_preconditioner;

    if (type_preconditioner == "good-broyden")
    {
      if (its > 0)
        preconditioner.good_broyden_destroy();
      // Save the previous solutions to update the preconditioner
      verbose_cout << "Save previous solutions.." << std::endl;
      save_previous_sols();
      verbose_cout << "Done!" << std::endl;
      // Setup the good_broyden preconditioner
      verbose_cout << "Setup good broyden preconditioner.." << std::endl;
      preconditioner.pc_good_broyden_setup(vectors_sols);
      verbose_cout << "Done" << std::endl;
    }
    else if (type_preconditioner == "bad-broyden")
    {
      if (its > 0)
        preconditioner.bad_broyden_destroy();
      // Save the previous solutions to update the preconditioner
      verbose_cout << "Save previous solutions.." << std::endl;
      save_previous_sols();
      verbose_cout << "Done!" << std::endl;
      // Setup the good_broyden preconditioner
      verbose_cout << "Setup bad broyden preconditioner.." << std::endl;
      preconditioner.pc_bad_broyden_setup(vectors_sols);
      verbose_cout << "Done" << std::endl;
    }

  }
/**
 * @brief postprocess_time_step
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::save_previous_sols ()
  {
    const unsigned int dim_subs = preconditioner.dim_subs;
    if (reinit_step == 0)
    {
      vectors_sols.resize(1);
      vectors_sols[reinit_step].reinit(phi);
      vectors_sols[reinit_step] = phi;
    }
    else if (reinit_step < dim_subs + 1)
    {
      vectors_sols.resize(reinit_step);
      vectors_sols[reinit_step - 1].reinit(phi);
      vectors_sols[reinit_step - 1] = phi;
    }
    else
    {
      for (unsigned int s = 0; s < vectors_sols.size() - 1; s++)
        vectors_sols[s] = vectors_sols[s + 1];
      vectors_sols[vectors_sols.size() - 1] = phi;
    }
  }

/**
 * @brief postprocess_time_step
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::postprocess_time_step ()
  {

    BlockVector<double> phi_serial;

    phi_serial.reinit(n_groups, n_dofs);
    for (unsigned int g = 0; g < n_groups; g++)
      phi_serial.block(g) = phi.block(g);



    if (this_mpi_process == 0)
    {

      // Initialize all that  is needed to iterate over dofs and cells
      QGauss<dim> quadrature_formula(n_fe_degree + 1);

      FEValues<dim> fe_values(dof_handler.get_fe(), quadrature_formula,
        update_values | update_volume_elements | update_JxW_values);

      unsigned int n_q_points = quadrature_formula.size();
      unsigned int n_cells_out = n_assemblies;
      double power_cell = 0;
      double phi_cell;
      double sigma_f;

      // Initialize and resize the vectors where it is stored the solution
      power_per_assembly.resize(1, std::vector<double>(n_cells_out, 0.0));
      std::vector<double> volume_per_assembly(n_cells_out, 0.0);
      std::vector<double> local_phi(n_q_points);
      std::vector<double> radial_power;

      // Initialize Values
      volume_per_assembly.assign(n_cells_out, 0.0);

      double volume = 0.0;
      double norm = 0.0;
      unsigned int mat_id;

      // Iterate over every cell
      typename DoFHandler<dim>::active_cell_iterator cell =
                                                            dof_handler.begin_active(),
          endc = dof_handler.end();
      for (; cell != endc; ++cell)
      {

        fe_values.reinit(cell);
        power_cell = 0;
        mat_id = materials.get_material_id<dim>(cell);

        for (unsigned int g = 0; g < n_groups; ++g)
        {
          sigma_f = materials.get_sigma_f(g, mat_id);

          fe_values.get_function_values(phi_serial.block(g), local_phi);

          phi_cell = 0.0;
          for (unsigned int q = 0; q < n_q_points; q++)
            phi_cell += local_phi[q] * fe_values.JxW(q);

          power_cell += sigma_f * phi_cell;
        }

        volume_per_assembly[cell->user_index()] += cell->measure();
        power_per_assembly[0][cell->user_index()] += power_cell;
        volume += cell->measure();
        norm += std::abs(power_cell);

      }

      power_total = norm / volume;
      norm /= volume;

      // Normalize the values of the power and fluxes per cell
      normalize_vector(power_per_assembly[0], norm);

//
//      for (unsigned int i=0; i<power_per_assembly[0].size(); i++)
//      power_per_assembly[0][i]/=volume;

      if (print_timefile and (step % print_step == 0))
      {

        std::ofstream out(filename_time.c_str(), std::ios::app);
        out.precision(9);
        out << "Time in step: " << " \n" << step << " " << sim_time
            << " \n";
        out.close();

        print_time_vect.push_back(sim_time);

        print_vector_in_file(power_per_assembly[0],
          filename_time,
          "Power per assembly \n",
          true);
      }

      // TODO DOCUMENT ME
      if (dim == 3 and print_timefile)
      {

        // Calculate the axial power distribution
        std::vector<double> power_axial;
        std::vector<std::vector<double> > phi_axial;
        unsigned int n_planes = materials.assem_per_dim[2];

        unsigned int n_assemblies_per_plane = n_assemblies / n_planes;
        Assert(n_assemblies_per_plane > 0,
          ExcMessage("n_assemblies cannot be 0"));
        radial_power.resize(n_assemblies_per_plane);
        std::vector<double> volume_per_axial(n_assemblies_per_plane);

        for (unsigned int i = 0; i < n_assemblies_per_plane; i++)
        {
          double sum = 0.0;
          for (unsigned int pl = 0; pl < n_planes; pl++)
          {
            if (std::abs(power_per_assembly[0][n_assemblies_per_plane * pl + i]) > 1e-5)
            {
              sum += power_per_assembly[0][n_assemblies_per_plane * pl + i]
                     * volume_per_assembly[n_assemblies_per_plane * pl + i];
              volume_per_axial[i] += volume_per_assembly[n_assemblies_per_plane * pl + i];
            }
          }
          if (std::abs(sum) > 0.0)
            radial_power[i] = sum / n_assemblies_per_plane / volume_per_axial[i];
        }

        print_vector_in_file(radial_power,
          filename_time,
          "Radial power " + Utilities::int_to_string(step) + "\n",
          true);
      }

      if (dim == 3)
      {

        // Normalize the values of the power and flows per cell
        //      normalize_vector(power_per_assembly[0], norm);

        // Calculate the axial power distribution
        std::vector<double> power_axial;
        std::vector<std::vector<double> > phi_axial;
        unsigned int n_planes = materials.assem_per_dim[2];

        unsigned int n_assemblies_per_plane = n_assemblies / n_planes;
        Assert(n_assemblies_per_plane > 0,
          ExcMessage("n_assemblies cannot be 0"));
        radial_power.resize(n_assemblies_per_plane);
        std::vector<double> volume_per_axial(n_assemblies_per_plane);

        for (unsigned int i = 0; i < n_assemblies_per_plane; i++)
        {
          double sum = 0.0;
          for (unsigned int plane = 0; plane < n_planes; plane++)
          {
            if (std::abs(
                  power_per_assembly[0][n_assemblies_per_plane * plane
                                        + i])
                > 1e-5)
            {
              sum += power_per_assembly[0][n_assemblies_per_plane
                                           * plane
                                           + i]
                     * volume_per_assembly[n_assemblies_per_plane
                                           * plane
                                           + i];
              volume_per_axial[i] +=
                                     volume_per_assembly[n_assemblies_per_plane
                                                         * plane
                                                         + i];
            }

          }
          if (std::abs(sum) > 0.0)
            radial_power[i] = sum / n_assemblies_per_plane
                              / volume_per_axial[i];
        }

        if (print_timefile)
          print_vector_in_file(radial_power,
            filename_time,
            "Radial power " + Utilities::int_to_string(step) + "\n",
            true);

      }

      // These vectors are necessary to make the approximate
      // flux weighting method
      if (dim == 3 and perturbation.rod_cusping_treat == "fluxwei")
      {
        volume_per_plane.resize(assem_per_dim[2], 0.0);
        unsigned int plane;
        power_axial.resize(assem_per_dim[2], 0.0);

        for (unsigned int i = 0; i < power_per_assembly[0].size(); i++)
        {
          plane = materials.plane(i);
          if (power_per_assembly[0][i] > 1e-5)
          {
            power_axial[plane] += power_per_assembly[0][i];
          }
          volume_per_plane[plane] += volume_per_assembly[i];
        }

        perturbation.power_axial = power_axial;
        perturbation.volume_per_plane = volume_per_plane;

      }

    }

    MPI_Bcast(&power_total, 1, MPIU_REAL, 0, comm);

    phi_norm.reinit(phi);

    phi_norm = phi;
    phi_norm *= 1.0 / power_total;

  }

/**
 * @brief
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::postprocess_noise ()
  {
    PETScWrappers::MPI::BlockVector noise = phi;
    noise -= phi_critic;

    BlockVector<double> noise_serial;

    noise_serial.reinit(n_groups, n_dofs);
    for (unsigned int g = 0; g < n_groups; g++)
      noise_serial.block(g) = noise.block(g);

    if (this_mpi_process == 0)
    {

      // Initialize all that  is needed to iterate over dofs and cells
      QGauss<dim> quadrature_formula(n_fe_degree + 1);
      FEValues<dim> fe_values(dof_handler.get_fe(), quadrature_formula,
        update_values | update_volume_elements | update_JxW_values);

      const unsigned int n_q_points = quadrature_formula.size();
      const unsigned int n_cells_out = n_assemblies;
      double noise_cell;

      // Initialize and resize the vectors where it is stored the solution
      std::vector<std::vector<double> > noise_per_assembly(n_groups,
        std::vector<double>(n_cells_out, 0.0));
      std::vector<double> local_noise(n_q_points);
      std::vector<double> volume(n_cells_out, 0.0);

      // Iterate over every cell
      typename DoFHandler<dim>::active_cell_iterator cell =
                                                            dof_handler.begin_active(),
          endc = dof_handler.end();
      for (; cell != endc; ++cell)
      {
        fe_values.reinit(cell);
        for (unsigned int g = 0; g < n_groups; ++g)
        {
          fe_values.get_function_values(noise_serial.block(g), local_noise);

          noise_cell = 0.0;
          for (unsigned int q = 0; q < n_q_points; q++)
            noise_cell += local_noise[q] * fe_values.JxW(q);

          noise_per_assembly[g][cell->user_index()] += noise_cell;
        }
        volume[cell->user_index()] += cell->measure();
      }

      for (unsigned int c = 0; c < n_cells_out; c++)
        for (unsigned int g = 0; g < n_groups; ++g)
          noise_per_assembly[g][c] /= volume[c];

      std::string noi_file = out_file + ".nos";

      for (unsigned int g = 0; g < n_groups; ++g)
      {

        print_cell_distribution_in_file(dim,
          noise_per_assembly[g],
          assem_per_dim,
          noi_file,
          materials,
          "Noise of group " + num_to_str(g + 1) + " time step " + num_to_str(step)
          + "\n", false, 14);

      }
      // Add Some blank lines
      std::ofstream out3(noi_file.c_str(), std::ios::app);
      out3 << "\n\n";
      out3.close();
    }

    for (unsigned int g = 0; g < n_groups; g++)
      noise.block(g).clear();
  }

/**
 * @brief Output results
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::output_results ()
  {

    // Create folder if needed
//    std::size_t found = out_file.find_last_of("/\\");
//    std::string path = out_file.substr(0, found);
//    mkdir(path.c_str(), 0777);

    PETScWrappers::MPI::BlockVector noise = phi;
    noise -= phi_critic;

    BlockVector<double> noise_serial;
    BlockVector<double> phi_serial;
    BlockVector<double> phi_norm_serial;

    noise_serial.reinit(n_groups, n_dofs);
    phi_serial.reinit(n_groups, n_dofs);
    phi_norm_serial.reinit(n_groups, n_dofs);

    for (unsigned int g = 0; g < n_groups; g++)
    {
      noise_serial.block(g) = noise.block(g);
      phi_serial.block(g) = phi.block(g);
      phi_norm_serial.block(g) = phi_norm.block(g);
    }

    if (this_mpi_process == 0)
    {

      std::vector<DataComponentInterpretation::DataComponentInterpretation> dci;
      dci.push_back(DataComponentInterpretation::component_is_scalar);

      DataOut<dim> data_out;

      data_out.attach_dof_handler(dof_handler);
      data_out.add_data_vector(phi_serial.block(0), "Fast_Flux",
        DataOut<dim>::type_dof_data, dci);

      if (n_groups > 1)
      {
        data_out.add_data_vector(phi_serial.block(1), "Thermal_Flux",
          DataOut<dim>::type_dof_data, dci);
        data_out.add_data_vector(phi_norm_serial.block(1),
          "Thermal_Flux_norm", DataOut<dim>::type_dof_data, dci);
        data_out.add_data_vector(noise_serial.block(1), "Thermal_Noise",
          DataOut<dim>::type_dof_data, dci);
      }

      data_out.add_data_vector(noise_serial.block(0), "Fast_Noise",
        DataOut<dim>::type_dof_data, dci);

      data_out.build_patches(n_out_ref);

      std::string filename = out_file + Utilities::int_to_string(step) + ".vtk";
      std::ofstream output(filename.c_str());
      data_out.write_vtk(output);
    }

    for (unsigned int g = 0; g < n_groups; g++)
      noise.block(g).clear();
  }

/**
 * @brief Restore a transient from the state written by
 *        save_time_calculation(), so a run can be continued (Load_Time).
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::load_time_calculation (
    std::string &file)
  {

    if (!fexists(file))
      return;

    cout << "   Reinit file read: " << std::endl;
    std::ifstream input(file.c_str(), std::ios::in);
    std::string keyword;
    std::vector<double> phi_critic;
    unsigned int n_dofs_total;
    unsigned int n_blocks;

    // for every line
    for (std::string line; getline(input, line);)
    {
      std::istringstream iss(line);
      keyword.clear();
      iss >> keyword;

      if (is_commentary(keyword))
        continue;
      // First definition Material and XSecs:
      else if (keyword == "step")
      {
        get_new_valid_line(input, line);
        std::istringstream iss(line);
        cout << "     step: " << std::flush;
        iss >> step;
        AssertRelease(!iss.fail(), "step must be defined in Reinit file!");
        cout << step << std::endl;
      }
      else if (keyword == "sim_time")
      {
        get_new_valid_line(input, line);
        std::istringstream iss(line);
        cout << "     sim_time: " << std::flush;
        iss >> sim_time;
        AssertRelease(!iss.fail(), "sim_time must be defined in Reinit file!");
        cout << sim_time << std::endl;
      }
      else if (keyword == "delta_t")
      {
        iss >> n_dofs_total;
        AssertRelease(!iss.fail(),
          "The size of the vector delta_t must be after delta_t in Reinit file!");
        get_new_valid_line(input, line); // Next line
        delta_t.clear();
        parse_vector(line, delta_t, n_dofs_total);
      }
      else if (keyword == "phi")
      {
        iss >> n_blocks;
        iss >> n_dofs_total;
        AssertRelease(!iss.fail(),
          "The size of the vector phi must be after phi in Reinit file!");

        get_new_valid_line(input, line); // Next line
        parse_vector(line, phi, n_blocks, n_dofs_total);

        cout << "     phi: " << phi[0] << " ... "
             << phi[n_dofs_total * n_blocks - 1]
             << std::endl;
        phi.compress(VectorOperation::insert);

      }
      else if (keyword == "Ck")
      {
        iss >> n_prec;
        iss >> n_dofs_total;
        AssertRelease(!iss.fail(),
          "The size of the vector phi must be after phi in Reinit file!");
        for (unsigned int p = 0; p < n_prec; p++)
        {
          get_new_valid_line(input, line); // Next line
          parse_vector(line, Ck[p], n_dofs_total);
          cout << "     Ck[" << p << "]>" << Ck[p][0] << " ... "
               << Ck[p][n_dofs_total - 1]
               << std::endl;
          Ck[p].compress(VectorOperation::insert);
        }

      }
      else if (keyword == "PCk")
      {
        iss >> n_prec;
        iss >> n_dofs_total;
        AssertRelease(!iss.fail(),
          "The size of the vector phi must be after phi in Reinit file!");
        for (unsigned int p = 0; p < n_prec; p++)
        {
          get_new_valid_line(input, line); // Next line
          parse_vector(line, PCk[p], n_dofs_total);
          cout << "     PCk[" << p << "]>" << PCk[p][0] << " ... "
               << PCk[p][n_dofs_total - 1]
               << std::endl;
          PCk[p].compress(VectorOperation::insert);
        }
      }
    }
  }

/**
 * @brief Write the current transient state (fluxes and precursor
 *        concentrations) to @p file, as requested by Save_Time.
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::save_time_calculation (
    std::string &file)
  {
    // Erase the content of output file
    std::ofstream out(file.c_str(), std::ios::out);

    const unsigned int precision = 18;

    print_in_file(step, out, "step\n", precision);
    print_in_file(sim_time, out, "sim_time\n", precision);

    print_vector_in_file(delta_t, out,
      "delta_t " + num_to_str(static_cast<unsigned int>(delta_t.size())) + "\n", true,
      precision);

    print_vector_in_file(phi, out,
      "phi " + num_to_str(n_groups) + "  " + num_to_str(n_dofs) + "\n", true, precision);

    if (!Ck.empty())
    {
      print_in_file(n_dofs, out, "Ck " + num_to_str(n_prec) + "  ", 9);
      for (unsigned int p = 0; p < Ck.size(); p++)
      {
        print_vector_in_file(Ck[p], out, "", true, precision);
      }
    }

    if (!PCk.empty())
    {
      print_in_file(n_dofs, out, "PCk " + num_to_str(n_prec) + "  ", 9);
      for (unsigned int p = 0; p < PCk.size(); p++)
      {
        print_vector_in_file(PCk[p], out, "", true, precision);
      }
    }

    out.close();
  }

/**
 * @brief
 */
template <int dim, int n_fe_degree>
  void TimeNeutronDiffusion<dim, n_fe_degree>::run ()
  {
    cout << "------------ START OF THE TIME LOOP ------------------"
         << std::endl;

    cout << "Type of distributed scheme: " << time_scheme << std::endl;

    cout << "Type of perturbation: " << type_perturbation << std::endl
         << std::endl;

    verbose_cout << std::fixed
                 << "   Init time computation...                CPU Time = "
                 << timer.wall_time() << " s." << std::endl;
    init_time_computation();

    verbose_cout << "   Post process first time step...         CPU Time = "
                 << timer.wall_time()
                 << " s." << std::endl;
    MPI_Barrier(comm);
    postprocess_time_step();
    MPI_Barrier(comm);

    if (print_timefile and this_mpi_process == 0)
    {
      filename_time = out_file + ".time";
      std::ofstream out(filename_time.c_str(), std::ios::out);
    }

    if (load_time)
    {
      cout << "   Load time step...    "
           << std::flush;
      load_time_calculation(reinit_file);
      cout << "   Done  "
           << std::endl;
    }

    while (t_end - sim_time > -1e-12) // while not over
    {

      // ------------------------------------------------------------------------
      // Calculations for the next step:
      verbose_cout << "   Update the cross-section...    " << std::endl;
      if (type_perturbation != "Step_Change_Material" or step < 2)
        perturbation.update_xsec(sim_time);
      //materials.remove_precursors();
      verbose_cout << "                                          CPU Time = "
                   << timer.wall_time()
                   << " s" << std::endl;

      verbose_cout << "   Assembling the time system...  " << std::endl;
      double t_phase = timer.wall_time();
      if (type_perturbation != "Step_Change_Material" or step < 2)
        assemble_matrices();
      time_assembly.push_back(timer.wall_time() - t_phase);
      verbose_cout << "                                          CPU Time = "
                   << timer.wall_time()
                   << " s" << std::endl;

      verbose_cout << "   Computing the RHS...           " << std::flush;
      compute_RHS();
      verbose_cout << "        CPU Time = " << timer.wall_time() << " s"
                   << std::endl;

      verbose_cout << "   Solving the LHS...             " << std::flush;
      t_phase = timer.wall_time();
      solve_LHS();
      time_solve.push_back(timer.wall_time() - t_phase);
      verbose_cout << "        CPU Time = " << timer.wall_time() << " s"
                   << std::endl;

      if (type_perturbation == "Mechanical_Vibration")
        perturbation.restore_indices(); // TODO CHECK IT

      MPI_Barrier(comm);
      verbose_cout << "   Post-processing time_step...   " << std::flush;
      postprocess_time_step();
      verbose_cout << "        CPU Time = " << timer.wall_time() << " s"
                   << std::endl;

      if (print_timefile)
      {
        verbose_cout << "      postprocess_noise..." << std::flush;
        postprocess_noise();
      }

      // ------------------------------------------------------------------------
      if (step % out_interval == 0)
      {
        cout << std::defaultfloat << std::setfill(' ');
        cout << " Step " << std::setw(5) << step;
        cout << std::fixed << std::setprecision(4) << std::setfill('0');
        cout << " at t=" << std::setw(5) << sim_time << std::flush;
        cout << std::fixed << std::setprecision(4) << std::setfill('0');
        cout << "   Total Power " << std::setw(6) << power_total;
        cout << std::fixed << std::setprecision(3) << std::setfill('0');
        cout << "   CPU Time = " << std::setw(5);
        cout << timer.wall_time() << std::endl;

        verbose_cout << "   Step Done." << " Time = " << timer.wall_time()
                     << " s."
                     << std::endl;
      }

      // ------------------------------------------------------------------------

      if (out_flag and step % out_interval == 0)
      {
        MPI_Barrier(comm);
        verbose_cout << " Done!" << std::endl;
        output_results();
        MPI_Barrier(comm);
      }

      if (verbose_cout.is_active())
      {
        PetscMemorySetGetMaximumUsage();
        PetscLogDouble memory;
        PetscMemoryGetMaximumUsage(&memory);
        verbose_cout << "   Max Memory " << memory * 1e-6 << " MB" << std::endl;
      }

      verbose_cout << "---------------------------------------------------"
                   << std::endl;

      // Out things in the future will be a function
      time_vect.push_back(sim_time);
      power_vector.push_back(power_total);
      delta_t.push_back(init_delta_t);

      reinit_step++;
      step++;

      if (step % out_interval == 0)
        verbose_cout << "   Update the time step...    " << delta_t[step] << std::endl;

      sim_time += delta_t[step];

      MPI_Barrier(comm);

      if (save_time)
      {
        cout << "   Save time step...    " << std::flush;
        save_time_calculation(reinit_file);
        cout << "   Done  " << std::endl;
      }

    }

    Tfree.clear();
    Rfree.clear();
    if (n_prec > 0)
      BMfree.clear();
    MatDestroy(&shell_T);
    KSPDestroy(&ksp);
    for (unsigned int np = 0; np < kspLP.size(); np++)
    {
      KSPDestroy(&kspLP[np]);
      LP[np]->clear();
      delete LP[np];
    }
    LP.clear();
    kspLP.clear();

    if (this_mpi_process == 0)
    {
      // Print Total power evolution in time
      print_vector_in_file(time_vect, out_file, "Time vector\n", true, 10);
      print_vector_in_file(power_vector, out_file, "Total Power vector\n", true, 10);
      print_vector_in_file(error_estimated, out_file, "Error estimation\n", true, 10);
      print_vector_in_file(delta_t, out_file, "Delta t\n", true, 10);
      print_vector_in_file(cpu_time, out_file, "Wall Time\n", true, 10);
      print_vector_in_file(solver_its, out_file, "Solver Its\n", true, 10);
    print_in_file(tol_ksp, out_file, "Time KSP Tolerance used: ", 3);
      print_vector_in_file(time_assembly, out_file, "Assembly Time per Step\n", true, 10);
      print_vector_in_file(time_solve, out_file, "Solve Time per Step\n", true, 10);

      if (print_timefile)
        print_vector_in_file(print_time_vect, filename_time, "Time\n", true, 10);
    }

    if (out_matlab.is_open())
      out_matlab.close();

    verbose_cout << "Total its: " << totalits << ", mean by it: "
                 << double(totalits) / step
                 << std::endl;

    if (initial_preconditioner == "multilevel")
      cout << "Total its coarse level: " << preconditioner.total_its_coarse
      << ", mean by it (coarse level):"
      << double(preconditioner.total_its_coarse)
         / preconditioner.n_applications_coarse
      << std::endl;

    verbose_cout << "            Number of mat-vec products: " << n_matsvecs << std::endl;

    cout << "            Finished in " << timer.wall_time() << " s." << std::endl;
  }

template class TimeNeutronDiffusion<1, 1> ;
template class TimeNeutronDiffusion<1, 2> ;
template class TimeNeutronDiffusion<1, 3> ;
template class TimeNeutronDiffusion<1, 4> ;
template class TimeNeutronDiffusion<1, 5> ;

template class TimeNeutronDiffusion<2, 1> ;
template class TimeNeutronDiffusion<2, 2> ;
template class TimeNeutronDiffusion<2, 3> ;
template class TimeNeutronDiffusion<2, 4> ;
template class TimeNeutronDiffusion<2, 5> ;

template class TimeNeutronDiffusion<3, 1> ;
template class TimeNeutronDiffusion<3, 2> ;
template class TimeNeutronDiffusion<3, 3> ;
template class TimeNeutronDiffusion<3, 4> ;
template class TimeNeutronDiffusion<3, 5> ;

/**
 * @brief Function defined that multiplies the shell matrix L by a vector.
 */
template <int dim, int n_fe_degree>
  void shell_time_matrix (Mat shell_mat,
    Vec src_,
    Vec dst_)
  {

    // The context of the shell matrix is a pointer to the EPSKrylovSchur object
    // so we can access the data of the problem.
    void *ctx;
    MatShellGetContext(shell_mat, &ctx);
    TimeNeutronDiffusion<dim, n_fe_degree> *TSobject = (TimeNeutronDiffusion<
        dim, n_fe_degree>*) ctx;

    // Multiplication through the persistent work vectors
    copy_to_BlockVector(TSobject->shell_src, src_);
    TSobject->Tfree.vmult(TSobject->shell_dst, TSobject->shell_src);
    TSobject->n_matsvecs++;
    copy_to_Vec(dst_, TSobject->shell_dst);

    return;
  }

/**
 * @brief Application of the Gauss Seidel Preconditoner.
 */
template <int dim, int n_fe_degree>
  PetscErrorCode apply_preconditioner (PC pc,
    Vec src_,
    Vec dst_)
  {

    // The context of the shell matrix is a pointer to the EPSGeneralizedDavidson object
    // so we can access the data of the problem.
    void *ctx;
    PCShellGetContext(pc, &ctx);

    TimeNeutronDiffusion<dim, n_fe_degree> *EPSobject = (TimeNeutronDiffusion<
        dim, n_fe_degree>*) ctx;

    if (EPSobject->type_preconditioner == "fixed")
      (EPSobject->preconditioner).apply_fixed_preconditioner(src_, dst_);
    else if (EPSobject->type_preconditioner == "good-broyden")
      (EPSobject->preconditioner).apply_good_broyden(src_, dst_);
    else if (EPSobject->type_preconditioner == "bad-broyden")
      (EPSobject->preconditioner).apply_bad_broyden(src_, dst_);
    else
      AssertRelease(false,
        "Invalid type of preconditioner for the time computation");

    return 0;
  }
