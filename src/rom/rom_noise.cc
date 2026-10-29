/*
 * @file   rom_noise.cc
 * @brief  Reduced-basis model of the frequency-domain noise problem,
 *         parametrised by the frequency, by the fuel assembly the perturbation
 *         sits in, or by both.
 */
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/utilities.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_values.h>

#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/lapack_templates.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>

#include "../../include/rom/rom_noise.h"
#include "../../include/matrix_operators/matrix_operators_spn.h"
#include "../../include/utils.h"
#include "../../include/io/printing.h"

using namespace dealii;

namespace
{
  /**
   * C = op(A) op(B), column-major, through BLAS.
   */
  void dense_gemm (const char transa,
    const char transb,
    const unsigned int m,
    const unsigned int n,
    const unsigned int k,
    const double *A,
    const unsigned int lda,
    const double *B,
    const unsigned int ldb,
    double *C,
    const unsigned int ldc)
  {
    const types::blas_int mm = m, nn = n, kk = k, la = lda, lb = ldb, lc = ldc;
    const double one = 1.0, zero = 0.0;
    gemm(&transa, &transb, &mm, &nn, &kk, &one, A, &la, B, &lb, &zero, C, &lc);
  }

  /**
   * "(row, col)" of a 0-based map position, written 1-based as the input does.
   */
  std::string str_assembly_name (const unsigned int row, const unsigned int col)
  {
    return "(" + num_to_str(row + 1) + ", " + num_to_str(col + 1) + ")";
  }

  /**
   * Indices of the @p b largest entries of @p v, largest first.
   */
  std::vector<unsigned int> largest (const std::vector<double> &v,
    const unsigned int b)
  {
    std::vector<unsigned int> idx(v.size());
    std::iota(idx.begin(), idx.end(), 0);
    const unsigned int n = std::min<std::size_t>(b, v.size());
    std::partial_sort(idx.begin(), idx.begin() + n, idx.end(),
      [&v] (const unsigned int p, const unsigned int q) { return v[p] > v[q]; });
    idx.resize(n);
    return idx;
  }

  /**
   * Mean and maximum of a vector.
   */
  void mean_max (const std::vector<double> &v, double &mean, double &max)
  {
    mean = 0.0;
    max = 0.0;
    for (const double x : v)
    {
      mean += x / v.size();
      max = std::max(max, x);
    }
  }
}

/**
 * @brief Reduced model of the diffusion noise problem.
 */
template <int dim, int n_fe_degree>
  ROMNoise<dim, n_fe_degree>::ROMNoise (
    ParameterHandler &prm,
    StaticDiffusion<dim, n_fe_degree> &static_problem,
    const bool verbose,
    const bool silent) :
      cout(std::cout, !silent)
  {
    noise_diff = std::make_unique<NoiseDiffusion<dim, n_fe_degree> >(prm,
      static_problem, verbose, silent, false);
    NoiseDiffusion<dim, n_fe_degree> &noise = *noise_diff;
    materials = &noise.materials;
    pert = &noise.pert;
    comm = noise.comm;
    dof_handler = &noise.dof_handler_block;
    n_groups = noise.n_groups;
    n_moments = 1;
    n_blocks = noise.n_blocks;
    n_dofs = noise.n_dofs;
    n_total = n_blocks * n_dofs;
    out_file = noise.out_file;
    tol_ksp_noise = noise.tol_ksp_noise;
    transport = "Diffusion";
    phi_coeff.assign(1, 1.0);

    read_parameters(prm);
    run();
  }

/**
 * @brief Reduced model of the SPN noise problem.
 */
template <int dim, int n_fe_degree>
  ROMNoise<dim, n_fe_degree>::ROMNoise (
    ParameterHandler &prm,
    StaticSPN<dim, n_fe_degree> &static_problem,
    const bool verbose,
    const bool silent) :
      cout(std::cout, !silent)
  {
    noise_spn = std::make_unique<NoiseSPN<dim, n_fe_degree> >(prm,
      static_problem, verbose, silent, false);
    NoiseSPN<dim, n_fe_degree> &noise = *noise_spn;
    materials = &noise.materials;
    pert = &noise.pert;
    comm = noise.comm;
    dof_handler = &noise.dof_handler_block;
    n_groups = noise.n_groups;
    n_moments = noise.n_moments;
    n_blocks = noise.n_blocks;
    n_dofs = noise.n_dofs;
    n_total = n_blocks * n_dofs;
    out_file = noise.out_file;
    tol_ksp_noise = noise.tol_ksp_noise;
    transport = "SP" + num_to_str(2 * n_moments - 1);
    phi_coeff.resize(n_moments);
    for (unsigned int m = 0; m < n_moments; m++)
      phi_coeff[m] = u_to_phi_coeff[0][m];

    read_parameters(prm);
    AssertRelease(parameter == "frequency" and perturbed_assembly.empty(),
      "ROM_Noise_Parameter = location and joint, and ROM_Perturbed_Assembly,"
      " are implemented for Diffusion only");
    run();
  }

/**
 * @brief Read the study parameters.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::read_parameters (ParameterHandler &prm)
  {
    get_enum_from_options("-matrixfree_type_A", matrixfree_type_A);

    parameter = prm.get("ROM_Noise_Parameter");
    get_string_from_options("-rom_noise_parameter", parameter);
    AssertRelease(parameter == "frequency" or parameter == "location"
                  or parameter == "joint",
      "Unknown ROM_Noise_Parameter '" + parameter
      + "': it is frequency, location or joint");

    std::string str_assembly = prm.get("ROM_Perturbed_Assembly");
    get_string_from_options("-rom_perturbed_assembly", str_assembly);
    parse_vector(str_assembly, perturbed_assembly);
    AssertRelease(perturbed_assembly.empty() or perturbed_assembly.size() == 2,
      "ROM_Perturbed_Assembly is 'row col', 1-based on the Geometry_Matrix");
    AssertRelease(perturbed_assembly.empty() or parameter == "frequency",
      "ROM_Perturbed_Assembly only applies to ROM_Noise_Parameter = frequency;"
      " location and joint run over every fissile assembly");

    std::string str_loc = prm.get("ROM_Noise_Location_K_List");
    get_string_from_options("-rom_noise_location_k_list", str_loc);
    parse_vector(str_loc, loc_k_list);
    AssertRelease(parameter == "frequency" or !loc_k_list.empty(),
      "ROM_Noise_Location_K_List is empty");
    std::string str_loc_rules = prm.get("ROM_Noise_Location_Sampling");
    get_string_from_options("-rom_noise_location_sampling", str_loc_rules);
    parse_vector(str_loc_rules, loc_rules);
    AssertRelease(parameter == "frequency" or !loc_rules.empty(),
      "ROM_Noise_Location_Sampling is empty");
    for (const auto &rule : loc_rules)
      AssertRelease(rule == "lhs" or rule == "greedy" or rule == "uniform",
        "Unknown ROM_Noise_Location_Sampling rule '" + rule
        + "': the rules are lhs, greedy and uniform");
    greedy_batch = prm.get_integer("ROM_Noise_Greedy_Batch");
    get_uint_from_options("-rom_noise_greedy_batch", greedy_batch);
    AssertRelease(greedy_batch >= 1, "ROM_Noise_Greedy_Batch must be at least 1");
    n_test_loc = prm.get_integer("ROM_Noise_N_Test_Locations");
    get_uint_from_options("-rom_noise_n_test_locations", n_test_loc);
    joint_k_freq = prm.get_integer("ROM_Noise_Joint_K_Freq");
    get_uint_from_options("-rom_noise_joint_k_freq", joint_k_freq);
    AssertRelease(joint_k_freq >= 1, "ROM_Noise_Joint_K_Freq must be at least 1");

    std::string str_rules = prm.get("ROM_Noise_Sampling");
    get_string_from_options("-rom_noise_sampling", str_rules);
    parse_vector(str_rules, rules);
    AssertRelease(!rules.empty(), "ROM_Noise_Sampling is empty");
    for (const auto &rule : rules)
      AssertRelease(rule == "log" or rule == "chebyshev" or rule == "greedy",
        "Unknown ROM_Noise_Sampling rule '" + rule
        + "': the rules are log, chebyshev and greedy");

    std::string str_k = prm.get("ROM_Noise_K_List");
    get_string_from_options("-rom_noise_k_list", str_k);
    parse_vector(str_k, k_list);
    k_show = prm.get_integer("ROM_Noise_K_Show");
    get_uint_from_options("-rom_noise_k_show", k_show);
    k_list.push_back(k_show);
    std::sort(k_list.begin(), k_list.end());
    k_list.erase(std::unique(k_list.begin(), k_list.end()), k_list.end());
    AssertRelease(k_list.front() >= 1,
      "ROM_Noise_K_List counts snapshot frequencies and must be at least 1");
    for (const auto &rule : rules)
      AssertRelease(parameter != "frequency" or rule != "log"
                    or k_list.front() >= 2,
        "A log grid needs at least 2 snapshot frequencies");

    n_test = prm.get_integer("N_Test");
    get_uint_from_options("-n_test", n_test);
    n_train = prm.get_integer("ROM_Noise_N_Train");
    get_uint_from_options("-rom_noise_n_train", n_train);
    freq_min = prm.get_double("ROM_Noise_Frequency_Min");
    freq_max = prm.get_double("ROM_Noise_Frequency_Max");
    get_double_from_options("-freq_min", freq_min);
    get_double_from_options("-freq_max", freq_max);
    AssertRelease(freq_min > 0 and freq_max > freq_min,
      "The ROM frequency range needs 0 < ROM_Noise_Frequency_Min < ROM_Noise_Frequency_Max");
    AssertRelease(parameter == "location" or n_test >= 2,
      "N_Test must be at least 2");

    // Epsilon_M is the relative singular value below which a basis direction
    // is dropped; 0, its declared default, stands for 1e-12
    epsilon_sv = prm.get_double("Epsilon_M");
    get_double_from_options("-epsilon_M", epsilon_sv);
    if (epsilon_sv == 0.0)
      epsilon_sv = 1e-12;

  }

/**
 * @brief Run the study chosen by ROM_Noise_Parameter and append its tables to
 * the .out file.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::run ()
  {
    timer.start();
    cout << std::endl;
    cout << "   ---------------------------" << std::endl;
    if (parameter == "frequency")
      cout << "     ROM NOISE OVER FREQUENCY  " << std::endl;
    else if (parameter == "location")
      cout << "     ROM NOISE OVER LOCATION  " << std::endl;
    else
      cout << "     ROM NOISE OVER LOCATION AND FREQUENCY  " << std::endl;
    cout << "   ---------------------------" << std::endl << std::endl;

    build_sources();

    // ----- Affine decomposition -----
    const unsigned int n_prec = materials->get_n_precursors();
    n_terms = 2 + n_prec;
    lambda.assign(n_prec, -1.0);
    for (unsigned int p = 0; p < n_prec; p++)
      for (unsigned int mat = 0; mat < materials->get_n_mats(); mat++)
      {
        if (materials->get_delayed_fraction(mat, p) == 0.0)
          continue;
        const double l = materials->get_delayed_decay_constant(mat, p);
        if (lambda[p] < 0)
          lambda[p] = l;
        AssertRelease(std::abs(l - lambda[p]) <= 1e-12 * lambda[p],
          "ROM_Noise needs every decay constant to be the same in all the"
          " materials with delayed neutrons; precursor group "
          + num_to_str(p + 1) + " differs");
      }
    for (unsigned int p = 0; p < n_prec; p++)
      if (lambda[p] < 0)
        lambda[p] = 1.0; // No material has this family: its term is zero

    assemble_mass_matrix();

    cout << "   Source directions: " << sources.size() << ", affine terms: "
         << n_terms << ", DoFs: " << n_total << std::endl;

    if (parameter == "frequency")
      run_frequency();
    else if (parameter == "location")
      run_location();
    else
      run_joint();

    cout << std::endl << "   ROM noise study finished in " << timer.wall_time()
         << " s." << std::endl;
  }

/**
 * @brief The source directions of the study.
 *
 * Frequency: one direction per energy group with a nonzero source, taken from
 * the whole .dxs perturbation or from the part of it in ROM_Perturbed_Assembly.
 * Location and joint: one direction per fissile assembly.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::build_sources ()
  {
    BlockVector *system_rhs;
    if (noise_diff)
    {
      noise_diff->system_rhs.reinit(n_blocks, comm, n_dofs, n_dofs);
      noise_diff->assemble_rhs();
      system_rhs = &noise_diff->system_rhs;
    }
    else
    {
      noise_spn->system_rhs.reinit(n_blocks, comm, n_dofs, n_dofs);
      noise_spn->assemble_rhs();
      system_rhs = &noise_spn->system_rhs;
    }

    for (unsigned int m = 0; m < pert->get_n_mats(); m++)
      for (unsigned int g = 0; g < n_groups; g++)
        AssertRelease(std::abs(pert->get_delta_sigma_f(g, m)) == 0.0,
          "ROM_Noise needs a perturbation that leaves nuSigma_f alone: its"
          " source then depends on the frequency through the delayed neutrons,"
          " which the reduced model does not decompose.");

    BlockVector whole(*system_rhs);
    if (parameter != "frequency" or !perturbed_assembly.empty())
    {
      AssertRelease(noise_diff != nullptr,
        "Sources per assembly are implemented for Diffusion only");
      map_assemblies();
      std::map<unsigned int, BlockVector> src_assembly;
      assemble_assembly_sources(src_assembly);

      // The assembly sources must add up to the source of the whole .dxs,
      // which the noise solver builds by an independent path
      BlockVector sum(whole);
      sum = 0.0;
      for (const auto &s : src_assembly)
        sum += s.second;
      sum -= whole;
      source_check = sum.l2_norm() / whole.l2_norm();
      cout << "   Assembly sources against the whole source: " << source_check
           << std::endl;
      AssertRelease(source_check < 1e-10,
        "The sources of the single assemblies do not add up to the source of"
        " the whole perturbation: " + num_to_str(source_check));

      // Candidate locations: the assemblies with a source, column-major
      loc_assembly.clear();
      for (const auto &s : src_assembly)
        if (s.second.l2_norm() > 0.0)
          loc_assembly.push_back(s.first);
      std::sort(loc_assembly.begin(), loc_assembly.end(),
        [this] (const unsigned int p, const unsigned int q)
        {
          return std::make_pair(assembly_col[p], assembly_row[p])
                 < std::make_pair(assembly_col[q], assembly_row[q]);
        });
      loc_centre.clear();
      for (const unsigned int a : loc_assembly)
        loc_centre.push_back(assembly_centre[a]);
      cout << "   Assemblies: " << assembly_row.size()
           << ", perturbed by the .dxs: " << loc_assembly.size() << std::endl;
      AssertRelease(!loc_assembly.empty(), "The .dxs perturbs no assembly");

      if (parameter == "frequency")
      {
        const unsigned int row = perturbed_assembly[0] - 1;
        const unsigned int col = perturbed_assembly[1] - 1;
        unsigned int a = assembly_row.size();
        for (unsigned int i = 0; i < assembly_row.size(); i++)
          if (assembly_row[i] == row and assembly_col[i] == col)
            a = i;
        AssertRelease(a < assembly_row.size(),
          "ROM_Perturbed_Assembly " + str_assembly_name(row, col)
          + " is not an assembly of the mesh");
        AssertRelease(std::find(loc_assembly.begin(), loc_assembly.end(), a)
                      != loc_assembly.end(),
          "The .dxs does not perturb ROM_Perturbed_Assembly "
          + str_assembly_name(row, col));
        whole = src_assembly[a];
        cout << "   Source restricted to assembly "
             << str_assembly_name(row, col) << std::endl;
      }
      else
      {
        for (const unsigned int a : loc_assembly)
          sources.push_back(src_assembly[a]);
        return;
      }
    }

    for (unsigned int g = 0; g < n_groups; g++)
    {
      // Every moment of the group: the source of one group is one direction
      BlockVector s(n_blocks, comm, n_dofs, n_dofs);
      for (unsigned int m = 0; m < n_moments; m++)
      {
        const unsigned int b = 2 * (g * n_moments + m);
        s.block(b) = whole.block(b);
        s.block(b + 1) = whole.block(b + 1);
      }
      if (s.l2_norm() > 0.0)
      {
        src_groups.push_back(g);
        sources.push_back(s);
      }
    }
    AssertRelease(!sources.empty(), "The noise source is zero");
  }

/**
 * @brief Map position and centre of every assembly.
 *
 * The cell user index is the assembly: the coarse cell of a Rectangular map,
 * or the pin of a Composed lattice (set in prob_geom.cc). Its centre is the
 * volume-weighted centroid of its cells, and its map position is the rank of
 * that centre among the distinct centre coordinates: columns along x, rows
 * along y, both from the low end. That needs no Geometry_Matrix, so it serves
 * every geometry whose assemblies sit on a lattice.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::map_assemblies ()
  {
    AssertRelease(dim <= 2, "Sources per assembly are implemented in 1D and 2D");

    unsigned int n_asm = 0;
    for (const auto &cell : dof_handler->active_cell_iterators())
      n_asm = std::max(n_asm, cell->user_index() + 1);

    std::vector<double> volume(n_asm, 0.0);
    assembly_centre.assign(n_asm, std::vector<double>(dim, 0.0));
    core_min.assign(dim, std::numeric_limits<double>::max());
    std::vector<double> core_max(dim, std::numeric_limits<double>::lowest());
    for (const auto &cell : dof_handler->active_cell_iterators())
    {
      const unsigned int a = cell->user_index();
      const double v = cell->measure();
      const Point<dim> c = cell->center();
      volume[a] += v;
      for (unsigned int d = 0; d < dim; d++)
        assembly_centre[a][d] += v * c[d];
      for (unsigned int i = 0; i < GeometryInfo<dim>::vertices_per_cell; i++)
        for (unsigned int d = 0; d < dim; d++)
        {
          core_min[d] = std::min(core_min[d], cell->vertex(i)[d]);
          core_max[d] = std::max(core_max[d], cell->vertex(i)[d]);
        }
    }
    core_size.resize(dim);
    for (unsigned int d = 0; d < dim; d++)
      core_size[d] = core_max[d] - core_min[d];
    for (unsigned int a = 0; a < n_asm; a++)
    {
      AssertRelease(volume[a] > 0.0,
        "User index " + num_to_str(a) + " has no cells: the cell user indices"
        " do not number the assemblies");
      for (unsigned int d = 0; d < dim; d++)
        assembly_centre[a][d] /= volume[a];
    }

    // Rank of every centre coordinate among the distinct ones
    auto ranks = [&] (const unsigned int d)
      {
        const double tol = 1e-6 * core_size[d];
        std::vector<double> x(n_asm);
        for (unsigned int a = 0; a < n_asm; a++)
          x[a] = assembly_centre[a][d];
        std::vector<double> distinct(x);
        std::sort(distinct.begin(), distinct.end());
        distinct.erase(std::unique(distinct.begin(), distinct.end(),
          [tol] (const double p, const double q) { return q - p < tol; }),
          distinct.end());
        std::vector<unsigned int> r(n_asm);
        for (unsigned int a = 0; a < n_asm; a++)
          r[a] = std::lower_bound(distinct.begin(), distinct.end(), x[a] - tol)
                 - distinct.begin();
        return r;
      };
    assembly_col = ranks(0);
    assembly_row = (dim >= 2) ? ranks(1) : std::vector<unsigned int>(n_asm, 0);

    // Two assemblies at one map position would make the map ambiguous
    std::vector<std::pair<unsigned int, unsigned int> > pos(n_asm);
    for (unsigned int a = 0; a < n_asm; a++)
      pos[a] = { assembly_row[a], assembly_col[a] };
    std::sort(pos.begin(), pos.end());
    AssertRelease(std::adjacent_find(pos.begin(), pos.end()) == pos.end(),
      "Two assemblies share a map position: their centres do not lie on a"
      " lattice");
  }

/**
 * @brief The noise source of every assembly the .dxs perturbs: B * phi_0
 * with the integrals restricted to the cells of that assembly. Accumulators
 * are only allocated for assemblies that receive something, which on a pin
 * lattice is a small part of them.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::assemble_assembly_sources (
    std::map<unsigned int, BlockVector> &src_assembly)
  {
    const AffineConstraints<double> &constraints = noise_diff->constraints;
    NoiseBMatrix<dim, n_fe_degree> B(comm, *dof_handler, constraints);
    std::vector<std::vector<complex> > B_factor(n_groups,
      std::vector<complex>(n_groups));

    std::vector<double> phi(n_total);
    to_array(noise_diff->phi_crit, phi.data());

    std::map<unsigned int, std::vector<Vector<double> > > acc;

    QGauss<dim> quadrature(n_fe_degree + 1);
    FEValues<dim> fe_values(dof_handler->get_fe(), quadrature,
      update_values | update_JxW_values);
    const unsigned int dofs_per_cell = dof_handler->get_fe().dofs_per_cell;
    FullMatrix<double> cell_mass(dofs_per_cell, dofs_per_cell);
    Vector<double> phi_loc(dofs_per_cell), m_phi(dofs_per_cell),
        cell_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

    typename DoFHandler<dim>::active_cell_iterator cell =
        dof_handler->begin_active();
    for (; cell != dof_handler->end(); ++cell)
    {
      const unsigned int mat = materials->get_material_id<dim>(cell);
      B.calculate_B_factor(mat, mat, *materials, *pert, B_factor);
      bool any = false;
      for (const auto &row : B_factor)
        for (const complex &b : row)
          any = any or b != 0.0;
      if (!any)
        continue;

      fe_values.reinit(cell);
      cell_mass = 0;
      for (unsigned int q = 0; q < quadrature.size(); q++)
        for (unsigned int i = 0; i < dofs_per_cell; i++)
          for (unsigned int j = 0; j < dofs_per_cell; j++)
            cell_mass(i, j) += fe_values.shape_value(i, q)
                               * fe_values.shape_value(j, q)
                               * fe_values.JxW(q);
      cell->get_dof_indices(local_dof_indices);

      std::vector<Vector<double> > &acc_a = acc[cell->user_index()];
      if (acc_a.empty())
        acc_a.assign(n_blocks, Vector<double>(n_dofs));

      for (unsigned int gj = 0; gj < n_groups; gj++)
      {
        for (unsigned int i = 0; i < dofs_per_cell; i++)
          phi_loc[i] = phi[2 * gj * n_dofs + local_dof_indices[i]];
        cell_mass.vmult(m_phi, phi_loc);
        for (unsigned int gi = 0; gi < n_groups; gi++)
          for (unsigned int part = 0; part < 2; part++)
          {
            const double f = (part == 0) ? B_factor[gi][gj].real() :
                                           B_factor[gi][gj].imag();
            if (f == 0.0)
              continue;
            cell_rhs.equ(f, m_phi);
            constraints.distribute_local_to_global(cell_rhs, local_dof_indices,
              acc_a[2 * gi + part]);
          }
      }
    }

    src_assembly.clear();
    std::vector<double> x(n_total);
    for (auto it = acc.begin(); it != acc.end(); it = acc.erase(it))
    {
      for (unsigned int b = 0; b < n_blocks; b++)
        std::copy(it->second[b].begin(), it->second[b].end(),
          x.begin() + b * n_dofs);
      from_array(x.data(), src_assembly[it->first]);
    }
  }

/**
 * @brief k candidate locations evenly spaced over the list, as
 * round(linspace(1, n, k)); 0 or k >= n takes all of them.
 */
template <int dim, int n_fe_degree>
  std::vector<unsigned int> ROMNoise<dim, n_fe_degree>::training_locations (
    const unsigned int k) const
  {
    const unsigned int n = sources.size();
    std::vector<unsigned int> idx;
    if (k == 0 or k >= n)
    {
      idx.resize(n);
      std::iota(idx.begin(), idx.end(), 0);
      return idx;
    }
    if (k == 1)
      return std::vector<unsigned int>(1, n - 1);
    for (unsigned int l = 0; l < k; l++)
      idx.push_back(std::lround(double(l) * (n - 1) / (k - 1)));
    idx.erase(std::unique(idx.begin(), idx.end()), idx.end());
    return idx;
  }

/**
 * @brief k candidate locations from a Latin hypercube, as in the MATLAB
 * location study: k points stratified in every coordinate of the core box,
 * each moved to the nearest location not taken yet. Seeded, so a design is
 * the same run after run; 0 or k >= n takes all of them.
 */
template <int dim, int n_fe_degree>
  std::vector<unsigned int> ROMNoise<dim, n_fe_degree>::lhs_locations (
    const unsigned int k) const
  {
    const unsigned int n = sources.size();
    if (k == 0 or k >= n)
      return training_locations(k);

    std::mt19937 gen(1);
    std::uniform_real_distribution<double> unif(0.0, 1.0);
    std::vector<std::vector<double> > points(k, std::vector<double>(dim));
    for (unsigned int d = 0; d < dim; d++)
    {
      std::vector<unsigned int> strata(k);
      std::iota(strata.begin(), strata.end(), 0);
      std::shuffle(strata.begin(), strata.end(), gen);
      for (unsigned int i = 0; i < k; i++)
        points[i][d] = core_min[d] + (strata[i] + unif(gen)) / k * core_size[d];
    }

    std::vector<bool> used(n, false);
    std::vector<unsigned int> idx;
    for (const auto &x : points)
    {
      unsigned int best = n;
      double best_d = 0.0;
      for (unsigned int l = 0; l < n; l++)
      {
        if (used[l])
          continue;
        double d2 = 0.0;
        for (unsigned int d = 0; d < dim; d++)
          d2 += (loc_centre[l][d] - x[d]) * (loc_centre[l][d] - x[d]);
        if (best == n or d2 < best_d)
        {
          best = l;
          best_d = d2;
        }
      }
      used[best] = true;
      idx.push_back(best);
    }
    std::sort(idx.begin(), idx.end());
    return idx;
  }

/**
 * @brief The location nearest the centre of the core, where the greedy starts.
 */
template <int dim, int n_fe_degree>
  unsigned int ROMNoise<dim, n_fe_degree>::central_location () const
  {
    unsigned int best = 0;
    double best_d = -1.0;
    for (unsigned int l = 0; l < loc_centre.size(); l++)
    {
      double d2 = 0.0;
      for (unsigned int d = 0; d < dim; d++)
        d2 += std::pow(loc_centre[l][d] - core_min[d] - 0.5 * core_size[d], 2);
      if (best_d < 0.0 or d2 < best_d - 1e-12)
      {
        best = l;
        best_d = d2;
      }
    }
    return best;
  }

/**
 * @brief ROM_Noise_Location_K_List as numbers of locations: 0 and anything
 * above the number of candidates stand for all of them. Sorted, no repeats.
 */
template <int dim, int n_fe_degree>
  std::vector<unsigned int> ROMNoise<dim, n_fe_degree>::location_k_targets () const
  {
    const unsigned int n = sources.size();
    std::vector<unsigned int> k;
    for (const unsigned int x : loc_k_list)
      k.push_back((x == 0 or x > n) ? n : x);
    std::sort(k.begin(), k.end());
    k.erase(std::unique(k.begin(), k.end()), k.end());
    return k;
  }

/**
 * @brief Relative residual ||S_a - A(freq) V y_a|| / ||S_a|| of the reduced
 * solution of every location not in @p skip: the greedy indicator, which needs
 * no full-order solve at the locations it judges.
 */
template <int dim, int n_fe_degree>
  std::vector<double> ROMNoise<dim, n_fe_degree>::location_residuals (
    const ReducedModel &model,
    const double freq,
    const std::vector<bool> &skip)
  {
    const unsigned int n = n_total, m = model.m, n_src = sources.size();
    std::vector<Vector<double> > y;
    rom_solve(model, freq, y);
    std::vector<double> Y(std::size_t(m) * n_src), X(std::size_t(n) * n_src);
    for (unsigned int i = 0; i < n_src; i++)
      std::copy(y[i].begin(), y[i].end(), Y.begin() + std::size_t(m) * i);
    dense_gemm('N', 'N', n, n_src, m, model.V.data(), n, Y.data(), m, X.data(),
      n);

    TransportMatrixComplexBase<dim, n_fe_degree> &A = assemble_A(freq);
    std::vector<double> res(n_src, 0.0);
    BlockVector u, r(sources[0]);
    for (unsigned int i = 0; i < n_src; i++)
    {
      if (skip[i])
        continue;
      from_array(&X[std::size_t(n) * i], u);
      A.vmult(r, u);
      r.sadd(-1.0, 1.0, sources[i]);
      res[i] = r.l2_norm() / sources[i].l2_norm();
    }
    clear_A();
    return res;
  }

/**
 * @brief The frequency study: snapshot frequencies chosen by every rule, the
 * reduced model measured against N_Test log-spaced full-order solves.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::run_frequency ()
  {
    const unsigned int n_src = sources.size();

    // ----- Full-order test set -----
    test_freqs = log_grid(n_test);
    u_test.resize(n_test);
    norm_test.assign(n_test, std::vector<double>(n_src));
    norm_test_total.resize(n_test);
    for (unsigned int t = 0; t < n_test; t++)
    {
      fom_solutions(test_freqs[t], u_test[t]);
      BlockVector total(sources[0]);
      total = 0.0;
      for (unsigned int i = 0; i < n_src; i++)
      {
        norm_test[t][i] = norm_M(u_test[t][i]);
        total += u_test[t][i];
      }
      norm_test_total[t] = norm_M(total);
      cout << "   FOM test " << t + 1 << "/" << n_test << "  f = "
           << test_freqs[t] << " Hz  (" << timer.wall_time() << " s)" << std::endl;
    }
    const double time_fom_per_solve = time_fom_solve / n_fom_solves;
    const double its_per_solve = double(n_fom_its) / n_fom_solves;

    // ----- Rules -----
    const unsigned int k_max = k_list.back();
    std::ofstream out(out_file.c_str(), std::ios::app);
    out << "\n ----- ROM NOISE OVER FREQUENCY -----\n\n";
    out << "Transport: " << transport << "\n";
    if (!perturbed_assembly.empty())
      out << "Perturbed assembly (row col): " << perturbed_assembly[0] << " "
          << perturbed_assembly[1] << "\n";
    out << "Frequency range (Hz): " << freq_min << " " << freq_max << "\n";
    out << "N_Test: " << n_test << "\n";
    out << "N_Source_Directions: " << n_src << "\n";
    out << "N_Affine_Terms: " << n_terms << "\n";
    out << "Singular value cutoff: " << epsilon_sv << "\n";
    out << "KSP_Noise_Tolerance: " << tol_ksp_noise
        << " (the ROM error cannot be resolved below it)\n";
    out << "DoFs: " << n_total << "\n";
    out << "FOM time per solve (s): " << time_fom_per_solve << "\n";
    out << "FOM outer iterations per solve: " << its_per_solve << "\n\n";
    print_vector_in_file(test_freqs, out, "Test frequencies (Hz):\n", true, 6);
    print_vector_in_file(k_list, out, "K list:\n", true);

    bool affine_checked = false;
    for (const auto &rule : rules)
    {
      cout << std::endl << "   Rule: " << rule << std::endl;
      std::vector<unsigned int> dims;
      std::vector<double> mean_err, max_err, max_err_snap, time_online,
          time_query;

      std::vector<BlockVector> snaps;
      std::vector<double> freqs;
      std::vector<double> train;
      std::vector<bool> used;
      if (rule == "greedy")
      {
        train = log_grid(n_train);
        used.assign(n_train, false);
        used[0] = true;
        freqs.push_back(train[0]);
        std::vector<BlockVector> u;
        snapshots_at(train[0], u);
        snaps.insert(snaps.end(), u.begin(), u.end());
      }

      for (unsigned int k = 1; k <= k_max; k++)
      {
        const bool in_list = std::find(k_list.begin(), k_list.end(), k)
                             != k_list.end();
        if (rule != "greedy")
        {
          if (!in_list)
            continue;
          freqs = (rule == "log") ? log_grid(k) : chebyshev_grid(k);
          snaps.clear();
          for (const double f : freqs)
          {
            std::vector<BlockVector> u;
            snapshots_at(f, u);
            snaps.insert(snaps.end(), u.begin(), u.end());
          }
        }

        const bool need_model = in_list or rule == "greedy";
        if (!need_model)
          continue;

        ReducedModel model;
        std::vector<const BlockVector*> snap_ptrs;
        for (const auto &s : snaps)
          snap_ptrs.push_back(&s);
        build_basis(snap_ptrs, model);
        project_affine_terms(model);

        if (in_list)
        {
          if (!affine_checked and k == k_max)
          {
            affine_check = std::max({ check_affine(model, freq_min),
                check_affine(model, std::sqrt(freq_min * freq_max)),
                check_affine(model, freq_max) });
            affine_checked = true;
            cout << "      Affine check (rel. Frobenius): " << affine_check << std::endl;
            AssertRelease(affine_check < 1e-10,
              "The affine reduced operator does not match the projection of"
              " A(omega): " + num_to_str(affine_check));
          }

          // Errors at the test frequencies
          std::vector<std::vector<double> > err;
          std::vector<double> err_total;
          double t_online = 0.0, t_query = 0.0;
          double mean = 0.0, max = 0.0;
          test_errors(model, err, err_total, t_online, t_query);
          for (unsigned int t = 0; t < n_test; t++)
            for (unsigned int i = 0; i < n_src; i++)
            {
              mean += err[t][i] / (n_test * n_src);
              max = std::max(max, err[t][i]);
            }

          // And at the snapshot frequencies, which it should reproduce
          double max_snap = 0.0;
          for (unsigned int s = 0; s < freqs.size(); s++)
          {
            std::vector<Vector<double> > y;
            rom_solve(model, freqs[s], y);
            for (unsigned int i = 0; i < n_src; i++)
            {
              BlockVector u;
              lift(model, y[i], u);
              u -= snaps[s * n_src + i];
              max_snap = std::max(max_snap,
                norm_M(u) / norm_M(snaps[s * n_src + i]));
            }
          }

          dims.push_back(model.m);
          mean_err.push_back(mean);
          max_err.push_back(max);
          max_err_snap.push_back(max_snap);
          time_online.push_back(t_online);
          time_query.push_back(t_query);
          mean_rel_error = mean;
          max_rel_error = max;
          cout << "      K = " << k << "  dim = " << model.m
               << "  mean err = " << mean << "  max err = " << max
               << "  (" << timer.wall_time() << " s)" << std::endl;

          if (k == k_show)
          {
            std::vector<double> err_f(n_test, 0.0);
            for (unsigned int t = 0; t < n_test; t++)
              for (unsigned int i = 0; i < n_src; i++)
                err_f[t] = std::max(err_f[t], err[t][i]);
            print_vector_in_file(err_f, out,
              "Max Rel Error vs f (" + rule + ", K=" + num_to_str(k) + "):\n",
              true, 4);
            print_vector_in_file(err_total, out,
              "Rel Error vs f, total source (" + rule + ", K="
              + num_to_str(k) + "):\n",
              true, 4);
          }
          if (k == k_max)
          {
            std::vector<double> sorted_freqs(freqs);
            std::sort(sorted_freqs.begin(), sorted_freqs.end());
            print_vector_in_file(sorted_freqs, out,
              "Snapshot frequencies (" + rule + ", K=" + num_to_str(k) + "):\n",
              true, 6);
            print_vector_in_file(model.singular_values, out,
              "Singular values (" + rule + ", K=" + num_to_str(k) + "):\n",
              true, 4);
          }
        }

        // Greedy: add the training frequency with the largest residual
        if (rule == "greedy" and k < k_max)
        {
          double worst = -1.0;
          unsigned int arg = 0;
          for (unsigned int c = 0; c < n_train; c++)
          {
            if (used[c])
              continue;
            const double ind = greedy_indicator(model, train[c]);
            if (ind > worst)
            {
              worst = ind;
              arg = c;
            }
          }
          used[arg] = true;
          freqs.push_back(train[arg]);
          std::vector<BlockVector> u;
          snapshots_at(train[arg], u);
          snaps.insert(snaps.end(), u.begin(), u.end());
          cout << "      greedy picks f = " << train[arg] << " Hz (residual "
               << worst << ")" << std::endl;
        }
      }

      print_vector_in_file(dims, out, "ROM dim (" + rule + "):\n", true);
      print_vector_in_file(mean_err, out, "Mean Rel Error (" + rule + "):\n", true, 4);
      print_vector_in_file(max_err, out, "Max Rel Error (" + rule + "):\n", true, 4);
      print_vector_in_file(max_err_snap, out,
        "Max Rel Error at snapshot frequencies (" + rule + "):\n", true, 4);
      print_vector_in_file(time_online, out,
        "ROM online time per frequency (" + rule + ") (s):\n", true, 4);
      print_vector_in_file(time_query, out,
        "ROM time per query (" + rule + ") (s):\n", true, 4);
    }

    out << "Affine check (rel. Frobenius): " << affine_check << "\n";
    out << "FOM time per frequency, all source directions (s): "
        << time_fom_per_solve * n_src << "\n";
    out << "FOM solves: " << n_fom_solves << "\n";
    out << "ROM Noise Wall Time (s): " << timer.wall_time() << "\n";
    out.close();
  }

/**
 * @brief The location study: the frequency of DYN_Filename, the parameter is
 * which fissile assembly carries the perturbation.
 *
 * The full-order noise of every assembly is the reference. For every rule of
 * ROM_Noise_Location_Sampling and every number of training assemblies K, the
 * snapshots are those of the K assemblies the rule picks, taken from the
 * reference, and the reduced model is measured at every assembly. The greedy
 * starts at the central assembly and adds, one at a time, the assembly whose
 * reduced solution has the largest residual.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::run_location ()
  {
    const double f0 = pert->get_frequency();
    const unsigned int n_loc = sources.size();
    const std::vector<unsigned int> k_targets = location_k_targets();

    cout << "   Full-order noise of the " << n_loc << " assemblies at " << f0
         << " Hz" << std::endl;
    std::vector<BlockVector> u_ref;
    fom_solutions(f0, u_ref);
    const double time_fom_per_solve = time_fom_solve / n_fom_solves;
    const double its_per_solve = double(n_fom_its) / n_fom_solves;
    cout << "   FOM: " << n_fom_solves << " solves, " << time_fom_per_solve
         << " s and " << its_per_solve << " iterations per solve ("
         << timer.wall_time() << " s)" << std::endl;

    std::ofstream out(out_file.c_str(), std::ios::app);
    out << "\n ----- ROM NOISE OVER LOCATION -----\n\n";
    out << "Transport: " << transport << "\n";
    out << "Frequency (Hz): " << f0 << "\n";
    out << "N_Locations: " << n_loc << "\n";
    out << "N_Affine_Terms: " << n_terms << "\n";
    out << "Singular value cutoff: " << epsilon_sv << "\n";
    out << "KSP_Noise_Tolerance: " << tol_ksp_noise
        << " (the ROM error cannot be resolved below it)\n";
    out << "DoFs: " << n_total << "\n";
    out << "Source check (sum of the assembly sources): " << source_check
        << "\n";
    out << "FOM time per solve (s): " << time_fom_per_solve << "\n";
    out << "FOM outer iterations per solve: " << its_per_solve << "\n\n";
    std::vector<unsigned int> rows, cols;
    for (const unsigned int a : loc_assembly)
    {
      rows.push_back(assembly_row[a] + 1);
      cols.push_back(assembly_col[a] + 1);
    }
    print_vector_in_file(rows, out, "Location rows:\n", true);
    print_vector_in_file(cols, out, "Location cols:\n", true);
    print_vector_in_file(k_targets, out, "K list:\n", true);

    bool affine_checked = false;
    for (const auto &rule : loc_rules)
    {
      cout << std::endl << "   Rule: " << rule << std::endl;
      std::vector<unsigned int> dims;
      std::vector<double> mean_err, max_err, mean_unt, max_unt, mean_best,
          max_trained, time_query, time_offline;
      Timer t_rule;
      t_rule.start();

      // Measure the model of the training set idx; records one K
      auto measure = [&] (const std::vector<unsigned int> &idx,
                          ReducedModel &model)
        {
          std::vector<bool> trained(n_loc, false);
          for (const unsigned int l : idx)
            trained[l] = true;
          std::vector<Vector<double> > y;
          double t_query = 0.0;
          rom_solve(model, f0, y, &t_query);
          const std::vector<double> err = rel_errors(model, y, u_ref);
          const std::vector<double> best = best_errors(model, u_ref);

          std::vector<double> e_unt, e_tr;
          for (unsigned int l = 0; l < n_loc; l++)
            (trained[l] ? e_tr : e_unt).push_back(err[l]);
          double mean, max, mean_u = 0.0, max_u = 0.0, mean_b, max_b, mean_t,
              max_t;
          mean_max(err, mean, max);
          if (!e_unt.empty())
            mean_max(e_unt, mean_u, max_u);
          mean_max(best, mean_b, max_b);
          mean_max(e_tr, mean_t, max_t);

          dims.push_back(model.m);
          mean_err.push_back(mean);
          max_err.push_back(max);
          mean_unt.push_back(mean_u);
          max_unt.push_back(max_u);
          mean_best.push_back(mean_b);
          max_trained.push_back(max_t);
          time_query.push_back(t_query);
          time_offline.push_back(model.time_offline);
          mean_rel_error = mean;
          max_rel_error = max;
          max_rel_error_trained = std::max(max_rel_error_trained, max_t);

          cout << "      K = " << idx.size() << "  dim = " << model.m
               << "  mean err = " << mean << "  max err = " << max
               << "  untrained mean = " << mean_u << "  best = " << mean_b
               << "  at training = " << max_t << "  (" << timer.wall_time()
               << " s)" << std::endl;
          print_vector_in_file(err, out,
            "Rel Error per location (" + rule + ", K="
            + num_to_str(static_cast<unsigned int>(idx.size())) + "):\n",
            true, 4);
          std::vector<unsigned int> picked(idx);
          for (auto &l : picked)
            l += 1;
          print_vector_in_file(picked, out,
            "Training locations (" + rule + ", K="
            + num_to_str(static_cast<unsigned int>(idx.size())) + "):\n",
            true);

          if (!affine_checked and idx.size() == k_targets.back())
          {
            affine_check = check_affine(model, f0);
            affine_checked = true;
            cout << "      Affine check (rel. Frobenius): " << affine_check
                 << std::endl;
            AssertRelease(affine_check < 1e-10,
              "The affine reduced operator does not match the projection of"
              " A(omega): " + num_to_str(affine_check));
          }
          if (idx.size() == k_targets.back())
            print_vector_in_file(model.singular_values, out,
              "Singular values (" + rule + ", K="
              + num_to_str(static_cast<unsigned int>(idx.size())) + "):\n",
              true, 4);
        };

      auto build = [&] (const std::vector<unsigned int> &idx,
                        ReducedModel &model)
        {
          std::vector<const BlockVector*> snaps;
          for (const unsigned int l : idx)
            snaps.push_back(&u_ref[l]);
          build_basis(snaps, model);
          project_affine_terms(model);
        };

      if (rule == "greedy")
      {
        std::vector<unsigned int> idx(1, central_location());
        std::vector<bool> taken(n_loc, false);
        taken[idx[0]] = true;
        while (true)
        {
          ReducedModel model;
          build(idx, model);
          // The greedy pays for every model on its way, and for the snapshots
          model.time_offline = t_rule.wall_time()
                               + idx.size() * time_fom_per_solve;
          if (std::binary_search(k_targets.begin(), k_targets.end(),
            idx.size()))
          {
            std::vector<unsigned int> sorted(idx);
            std::sort(sorted.begin(), sorted.end());
            measure(sorted, model);
          }
          if (idx.size() >= k_targets.back())
            break;
          const std::vector<double> res = location_residuals(model, f0, taken);
          double res_min = -1.0;
          for (unsigned int l = 0; l < n_loc; l++)
            if (!taken[l] and (res_min < 0.0 or res[l] < res_min))
              res_min = res[l];
          // Up to ROM_Noise_Greedy_Batch at once, never past the next K
          const unsigned int next_k = *std::upper_bound(k_targets.begin(),
            k_targets.end(), idx.size());
          for (const unsigned int next : largest(res,
            std::min<std::size_t>(greedy_batch, next_k - idx.size())))
          {
            cout << "      greedy picks " << str_assembly_name(
                      assembly_row[loc_assembly[next]],
                      assembly_col[loc_assembly[next]])
                 << " (residual " << res[next] << ", smallest " << res_min
                 << ")" << std::endl;
            taken[next] = true;
            idx.push_back(next);
          }
        }
      }
      else
        for (const unsigned int k : k_targets)
        {
          const std::vector<unsigned int> idx =
              (rule == "lhs") ? lhs_locations(k) : training_locations(k);
          ReducedModel model;
          Timer t_off;
          t_off.start();
          build(idx, model);
          model.time_offline = t_off.wall_time() + idx.size() * time_fom_per_solve;
          measure(idx, model);
        }

      print_vector_in_file(dims, out, "ROM dim (" + rule + "):\n", true);
      print_vector_in_file(mean_err, out, "Mean Rel Error (" + rule + "):\n",
        true, 4);
      print_vector_in_file(max_err, out, "Max Rel Error (" + rule + "):\n",
        true, 4);
      print_vector_in_file(mean_unt, out,
        "Mean Rel Error, untrained locations (" + rule + "):\n", true, 4);
      print_vector_in_file(max_unt, out,
        "Max Rel Error, untrained locations (" + rule + "):\n", true, 4);
      print_vector_in_file(mean_best, out,
        "Mean Rel Error of the best approximation in span(V) (" + rule
        + "):\n", true, 4);
      print_vector_in_file(max_trained, out,
        "Max Rel Error at training locations (" + rule + "):\n", true, 4);
      print_vector_in_file(time_query, out,
        "ROM time per query (" + rule + ") (s):\n", true, 4);
      print_vector_in_file(time_offline, out,
        "ROM offline time (" + rule + ") (s):\n", true, 4);
    }

    out << "Affine check (rel. Frobenius): " << affine_check << "\n";
    out << "FOM solves: " << n_fom_solves << "\n";
    out << "ROM Noise Wall Time (s): " << timer.wall_time() << "\n";
    out.close();
  }

/**
 * @brief The joint study: the parameter is the assembly and the frequency.
 *
 * A training assembly is solved at ROM_Noise_Joint_K_Freq log-spaced
 * frequencies, the first time a rule asks for it; the solutions are cached, so
 * the rules and the sizes share them. For every rule of
 * ROM_Noise_Location_Sampling and every K, a basis takes the K assemblies the
 * rule picks at all of those frequencies. The greedy adds the assemblies whose
 * largest residual over the training frequencies is the largest,
 * ROM_Noise_Greedy_Batch of them per step.
 *
 * The test set is ROM_Noise_N_Test_Locations assemblies (a seeded sample, or
 * all of them) at N_Test log-spaced frequencies. It is solved once, before any
 * basis, and every basis is measured on it right after it is built and then
 * freed, so only one reduced model is held at a time.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::run_joint ()
  {
    const unsigned int n_loc = sources.size();
    const std::vector<unsigned int> k_targets = location_k_targets();
    const std::vector<double> train_freqs = log_grid(joint_k_freq);
    test_freqs = log_grid(n_test);

    // ----- Test set: sampled assemblies at every test frequency -----
    std::vector<unsigned int> test_locs(n_loc);
    std::iota(test_locs.begin(), test_locs.end(), 0);
    if (n_test_loc > 0 and n_test_loc < n_loc)
    {
      std::mt19937 gen(1);
      std::shuffle(test_locs.begin(), test_locs.end(), gen);
      test_locs.resize(n_test_loc);
      std::sort(test_locs.begin(), test_locs.end());
    }
    const unsigned int n_tl = test_locs.size();
    // u_test[t][j]: test frequency t, test location test_locs[j]
    std::vector<std::vector<BlockVector> > u_testset(n_test,
      std::vector<BlockVector>(n_tl));
    for (unsigned int t = 0; t < n_test; t++)
    {
      for (unsigned int j = 0; j < n_tl; j++)
        fom_solution(test_freqs[t], test_locs[j], u_testset[t][j]);
      cout << "   FOM test " << t + 1 << "/" << n_test << "  f = "
           << test_freqs[t] << " Hz  (" << timer.wall_time() << " s)"
           << std::endl;
    }

    // ----- Training snapshots, solved on first use -----
    std::map<unsigned int, std::vector<BlockVector> > train_cache;
    auto training = [&] (const unsigned int l) -> const std::vector<BlockVector>&
      {
        auto it = train_cache.find(l);
        if (it != train_cache.end())
          return it->second;
        std::vector<BlockVector> &u = train_cache[l];
        u.resize(joint_k_freq);
        const auto j = std::lower_bound(test_locs.begin(), test_locs.end(), l);
        for (unsigned int kf = 0; kf < joint_k_freq; kf++)
        {
          // A test point at the same frequency is the same solve
          bool reused = false;
          if (j != test_locs.end() and *j == l)
            for (unsigned int t = 0; t < n_test and !reused; t++)
              if (std::abs(test_freqs[t] - train_freqs[kf])
                  <= 1e-12 * train_freqs[kf])
              {
                u[kf] = u_testset[t][j - test_locs.begin()];
                reused = true;
              }
          if (!reused)
            fom_solution(train_freqs[kf], l, u[kf]);
        }
        if (train_cache.size() % 16 == 0)
          cout << "      " << train_cache.size()
               << " training assemblies solved  (" << timer.wall_time()
               << " s)" << std::endl;
        return u;
      };
    // Basis and projection of the training set idx; returns their time,
    // without the full-order solves of any assembly not cached yet
    auto build = [&] (const std::vector<unsigned int> &idx, ReducedModel &model)
      {
        std::vector<const BlockVector*> snaps;
        for (const unsigned int l : idx)
          training(l);
        Timer t;
        t.start();
        for (unsigned int kf = 0; kf < joint_k_freq; kf++)
          for (const unsigned int l : idx)
            snaps.push_back(&train_cache[l][kf]);
        build_basis(snaps, model);
        project_affine_terms(model);
        return t.wall_time();
      };
    // Offline cost of a basis: its reduced work plus its snapshots at the
    // mean full-order time per solve
    auto offline = [&] (const double reduced_time, const unsigned int k)
      {
        return reduced_time + k * joint_k_freq * time_fom_solve / n_fom_solves;
      };

    std::vector<bool> trained_f(n_test, false);
    for (unsigned int t = 0; t < n_test; t++)
      for (const double f : train_freqs)
        if (std::abs(test_freqs[t] - f) <= 1e-12 * f)
          trained_f[t] = true;

    std::ofstream out(out_file.c_str(), std::ios::app);
    out << "\n ----- ROM NOISE OVER LOCATION AND FREQUENCY -----\n\n";
    out << "Transport: " << transport << "\n";
    out << "Frequency range (Hz): " << freq_min << " " << freq_max << "\n";
    out << "N_Locations: " << n_loc << "\n";
    out << "N_Test_Locations: " << n_tl << "\n";
    out << "N_Train_Frequencies: " << joint_k_freq << "\n";
    out << "N_Test: " << n_test << "\n";
    out << "Greedy batch: " << greedy_batch << "\n";
    out << "N_Affine_Terms: " << n_terms << "\n";
    out << "Singular value cutoff: " << epsilon_sv << "\n";
    out << "KSP_Noise_Tolerance: " << tol_ksp_noise
        << " (the ROM error cannot be resolved below it)\n";
    out << "DoFs: " << n_total << "\n";
    out << "Source check (sum of the assembly sources): " << source_check
        << "\n\n";
    std::vector<unsigned int> rows, cols, tl1;
    for (const unsigned int a : loc_assembly)
    {
      rows.push_back(assembly_row[a] + 1);
      cols.push_back(assembly_col[a] + 1);
    }
    for (const unsigned int l : test_locs)
      tl1.push_back(l + 1);
    print_vector_in_file(rows, out, "Location rows:\n", true);
    print_vector_in_file(cols, out, "Location cols:\n", true);
    print_vector_in_file(tl1, out, "Test locations:\n", true);
    print_vector_in_file(train_freqs, out, "Training frequencies (Hz):\n", true,
      6);
    print_vector_in_file(test_freqs, out, "Test frequencies (Hz):\n", true, 6);
    print_vector_in_file(k_targets, out, "K list:\n", true);

    bool affine_checked = false;
    for (const auto &rule : loc_rules)
    {
      cout << std::endl << "   Rule: " << rule << std::endl;
      std::vector<unsigned int> dims;
      std::vector<double> mean_err, max_err, mean_tr_loc, mean_unt_loc,
          mean_tr_f, mean_unt_f, max_trained, time_query, time_offline;
      std::vector<std::vector<double> > err_vs_f;
      std::vector<std::vector<unsigned int> > picked;
      std::vector<double> singular_values;

      // Measure the model of the training set idx on the test set and on its
      // own training points; records one K
      auto measure = [&] (std::vector<unsigned int> idx, ReducedModel &model)
        {
          std::sort(idx.begin(), idx.end());
          std::vector<bool> trained(n_loc, false);
          for (const unsigned int l : idx)
            trained[l] = true;

          if (!affine_checked)
          {
            affine_check = std::max({ check_affine(model, freq_min),
                check_affine(model, std::sqrt(freq_min * freq_max)),
                check_affine(model, freq_max) });
            affine_checked = true;
            cout << "      Affine check (rel. Frobenius): " << affine_check
                 << std::endl;
            AssertRelease(affine_check < 1e-10,
              "The affine reduced operator does not match the projection of"
              " A(omega): " + num_to_str(affine_check));
          }

          std::vector<double> all, tl, ul, tf, uf, e_f(n_test, 0.0);
          double t_query_mean = 0.0;
          for (unsigned int t = 0; t < n_test; t++)
          {
            std::vector<Vector<double> > y;
            double t_query = 0.0;
            rom_solve(model, test_freqs[t], y, &t_query, &test_locs);
            t_query_mean += t_query / n_test;
            const std::vector<double> e = rel_errors(model, y, u_testset[t]);
            for (unsigned int j = 0; j < n_tl; j++)
            {
              all.push_back(e[j]);
              (trained[test_locs[j]] ? tl : ul).push_back(e[j]);
              (trained_f[t] ? tf : uf).push_back(e[j]);
              e_f[t] += e[j] / n_tl;
            }
          }
          double max_tr = 0.0;
          for (unsigned int kf = 0; kf < joint_k_freq; kf++)
          {
            std::vector<Vector<double> > y;
            rom_solve(model, train_freqs[kf], y, nullptr, &idx);
            std::vector<BlockVector> u;
            for (const unsigned int l : idx)
              u.push_back(train_cache[l][kf]);
            for (const double e : rel_errors(model, y, u))
              max_tr = std::max(max_tr, e);
          }

          double mean, max, dummy, m_tl = 0.0, m_ul = 0.0, m_tf = 0.0,
              m_uf = 0.0;
          mean_max(all, mean, max);
          if (!tl.empty())
            mean_max(tl, m_tl, dummy);
          if (!ul.empty())
            mean_max(ul, m_ul, dummy);
          if (!tf.empty())
            mean_max(tf, m_tf, dummy);
          if (!uf.empty())
            mean_max(uf, m_uf, dummy);
          dims.push_back(model.m);
          mean_err.push_back(mean);
          max_err.push_back(max);
          mean_tr_loc.push_back(m_tl);
          mean_unt_loc.push_back(m_ul);
          mean_tr_f.push_back(m_tf);
          mean_unt_f.push_back(m_uf);
          max_trained.push_back(max_tr);
          time_query.push_back(t_query_mean);
          time_offline.push_back(model.time_offline);
          err_vs_f.push_back(e_f);
          picked.push_back(idx);
          singular_values = model.singular_values;
          mean_rel_error = mean;
          max_rel_error = max;
          max_rel_error_trained = std::max(max_rel_error_trained, max_tr);
          cout << "   " << rule << "  K = " << idx.size() << "  dim = "
               << model.m << "  mean err = " << mean << "  max err = " << max
               << "  untrained loc. = " << m_ul << "  at training = " << max_tr
               << "  (" << timer.wall_time() << " s)" << std::endl;
        };

      if (rule == "greedy")
      {
        std::vector<unsigned int> idx(1, central_location());
        std::vector<bool> taken(n_loc, false);
        taken[idx[0]] = true;
        // The greedy pays for every model on its way and for its residuals
        double reduced_time = 0.0;
        while (true)
        {
          ReducedModel model;
          reduced_time += build(idx, model);
          model.time_offline = offline(reduced_time, idx.size());
          const bool last = idx.size() >= k_targets.back();
          std::vector<double> worst;
          Timer t_res;
          t_res.start();
          if (!last)
          {
            worst.assign(n_loc, 0.0);
            for (unsigned int kf = 0; kf < joint_k_freq; kf++)
            {
              const std::vector<double> res = location_residuals(model,
                train_freqs[kf], taken);
              for (unsigned int l = 0; l < n_loc; l++)
                worst[l] = std::max(worst[l], res[l]);
            }
          }
          reduced_time += t_res.wall_time();
          if (std::binary_search(k_targets.begin(), k_targets.end(),
            idx.size()))
            measure(idx, model);
          if (last)
            break;
          double res_min = -1.0;
          for (unsigned int l = 0; l < n_loc; l++)
            if (!taken[l] and (res_min < 0.0 or worst[l] < res_min))
              res_min = worst[l];
          const unsigned int next_k = *std::upper_bound(k_targets.begin(),
            k_targets.end(), idx.size());
          const std::vector<unsigned int> next = largest(worst,
            std::min<std::size_t>(greedy_batch, next_k - idx.size()));
          for (const unsigned int l : next)
          {
            cout << "      greedy picks " << str_assembly_name(
                      assembly_row[loc_assembly[l]],
                      assembly_col[loc_assembly[l]])
                 << " (residual " << worst[l] << ", smallest " << res_min
                 << ")" << std::endl;
            taken[l] = true;
            idx.push_back(l);
          }
        }
      }
      else
        for (const unsigned int k : k_targets)
        {
          const std::vector<unsigned int> idx =
              (rule == "lhs") ? lhs_locations(k) : training_locations(k);
          ReducedModel model;
          model.time_offline = offline(build(idx, model), idx.size());
          measure(idx, model);
        }

      print_vector_in_file(dims, out, "ROM dim (" + rule + "):\n", true);
      print_vector_in_file(mean_err, out, "Mean Rel Error (" + rule + "):\n",
        true, 4);
      print_vector_in_file(max_err, out, "Max Rel Error (" + rule + "):\n",
        true, 4);
      print_vector_in_file(mean_tr_loc, out,
        "Mean Rel Error, trained locations (" + rule + "):\n", true, 4);
      print_vector_in_file(mean_unt_loc, out,
        "Mean Rel Error, untrained locations (" + rule + "):\n", true, 4);
      print_vector_in_file(mean_tr_f, out,
        "Mean Rel Error, training frequencies (" + rule + "):\n", true, 4);
      print_vector_in_file(mean_unt_f, out,
        "Mean Rel Error, other frequencies (" + rule + "):\n", true, 4);
      print_vector_in_file(max_trained, out,
        "Max Rel Error at training points (" + rule + "):\n", true, 4);
      print_vector_in_file(time_query, out,
        "ROM time per query (" + rule + ") (s):\n", true, 4);
      print_vector_in_file(time_offline, out,
        "ROM offline time (" + rule + ") (s):\n", true, 4);
      for (unsigned int b = 0; b < k_targets.size(); b++)
      {
        print_vector_in_file(err_vs_f[b], out,
          "Mean Rel Error vs f (" + rule + ", K=" + num_to_str(k_targets[b])
          + "):\n", true, 4);
        std::vector<unsigned int> p(picked[b]);
        for (auto &l : p)
          l += 1;
        print_vector_in_file(p, out, "Training locations (" + rule + ", K="
          + num_to_str(k_targets[b]) + "):\n", true);
      }
      print_vector_in_file(singular_values, out,
        "Singular values (" + rule + ", K=" + num_to_str(k_targets.back())
        + "):\n", true, 4);
    }

    const double time_fom = time_fom_solve / n_fom_solves;
    out << "FOM time per solve (s): " << time_fom << "\n";
    out << "FOM outer iterations per solve: "
        << double(n_fom_its) / n_fom_solves << "\n";
    out << "Training assemblies solved: " << train_cache.size() << "\n";
    out << "Affine check (rel. Frobenius): " << affine_check << "\n";
    out << "FOM solves: " << n_fom_solves << "\n";
    out << "ROM Noise Wall Time (s): " << timer.wall_time() << "\n";
    out.close();
  }

/**
 * @brief Full-order solutions at @p freq, one per source direction.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::fom_solutions (const double freq,
    std::vector<BlockVector> &u)
  {
    u.resize(sources.size());
    for (unsigned int i = 0; i < sources.size(); i++)
      fom_solution(freq, i, u[i]);
  }

/**
 * @brief Full-order solution at @p freq for source direction @p i, timed.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::fom_solution (const double freq,
    const unsigned int i,
    BlockVector &u)
  {
    Timer t;
    t.start();
    n_fom_its += solve_fom(freq, sources[i], u);
    time_fom_solve += t.wall_time();
    n_fom_solves++;
  }

/**
 * @brief Snapshots at @p freq, taken from the test set when the frequency is
 * one of its points.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::snapshots_at (const double freq,
    std::vector<BlockVector> &u)
  {
    for (unsigned int t = 0; t < u_test.size(); t++)
      if (std::abs(test_freqs[t] - freq) <= 1e-12 * freq)
      {
        u = u_test[t];
        return;
      }
    fom_solutions(freq, u);
  }

/**
 * @brief Orthonormal basis of the snapshots and i times the snapshots.
 *
 * Householder QR of the snapshot matrix, and the SVD of the small R gives the
 * POD of the snapshot matrix without forming its Gram matrix, which would lose
 * the digits below about 1e-8 that the cutoff is meant to resolve. Each
 * snapshot is normalised first so the basis does not favour the parameters
 * with the largest response.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::build_basis (
    const std::vector<const BlockVector*> &snaps,
    ReducedModel &model)
  {
    const unsigned int n = n_total;
    std::vector<double> X(std::size_t(n) * 2 * snaps.size());
    unsigned int n_cols = 0;
    for (const BlockVector *s : snaps)
    {
      const double nrm = s->l2_norm();
      if (nrm == 0.0)
        continue;
      double *c = &X[std::size_t(n) * n_cols];
      to_array(*s, c);
      for (unsigned int i = 0; i < n; i++)
        c[i] /= nrm;
      std::copy(c, c + n, c + n);
      apply_J(c + n);
      n_cols += 2;
    }
    AssertRelease(n_cols > 0, "Every snapshot is zero");
    X.resize(std::size_t(n) * n_cols);

    // X = Q R
    const types::blas_int mm = n, nn = n_cols, kk = std::min(n, n_cols);
    types::blas_int info = 0, lwork = -1;
    std::vector<double> tau(kk);
    double work_size;
    geqrf(&mm, &nn, X.data(), &mm, tau.data(), &work_size, &lwork, &info);
    lwork = static_cast<types::blas_int>(work_size);
    std::vector<double> work(std::max<types::blas_int>(lwork, 1));
    geqrf(&mm, &nn, X.data(), &mm, tau.data(), work.data(), &lwork, &info);
    AssertRelease(info == 0, "geqrf failed: " + num_to_str(info));

    std::vector<double> R(std::size_t(kk) * nn, 0.0);
    for (types::blas_int j = 0; j < nn; j++)
      for (types::blas_int i = 0; i <= std::min<types::blas_int>(j, kk - 1); i++)
        R[i + std::size_t(j) * kk] = X[i + std::size_t(j) * mm];

    lwork = -1;
    orgqr(&mm, &kk, &kk, X.data(), &mm, tau.data(), &work_size, &lwork, &info);
    lwork = static_cast<types::blas_int>(work_size);
    work.resize(std::max<types::blas_int>(lwork, 1));
    orgqr(&mm, &kk, &kk, X.data(), &mm, tau.data(), work.data(), &lwork, &info);
    AssertRelease(info == 0, "orgqr failed: " + num_to_str(info));

    // R = U S W^T
    const char jobz = 'S';
    std::vector<double> sv(kk), U(std::size_t(kk) * kk), WT(std::size_t(kk) * nn);
    std::vector<types::blas_int> iwork(8 * kk);
    lwork = -1;
    gesdd(&jobz, &kk, &nn, R.data(), &kk, sv.data(), U.data(), &kk, WT.data(),
      &kk, &work_size, &lwork, iwork.data(), &info);
    lwork = static_cast<types::blas_int>(work_size);
    work.resize(std::max<types::blas_int>(lwork, 1));
    gesdd(&jobz, &kk, &nn, R.data(), &kk, sv.data(), U.data(), &kk, WT.data(),
      &kk, work.data(), &lwork, iwork.data(), &info);
    AssertRelease(info == 0, "gesdd failed: " + num_to_str(info));

    model.singular_values = sv;
    unsigned int m = 0;
    while (m < sv.size() and sv[m] > epsilon_sv * sv[0])
      m++;
    // Singular values come in pairs, u and i*u; keep both of the last pair
    if (m % 2 == 1 and m < sv.size())
      m++;

    // V = Q U(:, 1:m)
    model.m = m;
    model.V.resize(std::size_t(n) * m);
    dense_gemm('N', 'N', n, m, kk, X.data(), n, U.data(), kk, model.V.data(), n);
  }

/**
 * @brief Project every affine term onto the basis, and the sources.
 *
 * Every term has real coefficients, so it commutes with multiplication by i
 * and V^T (c A_k) V = Re(c) V^T A_k V + Im(c) V^T J A_k V.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::project_affine_terms (ReducedModel &model)
  {
    const unsigned int m = model.m, n = n_total;
    model.P.resize(n_terms);
    model.Q.resize(n_terms);

    std::vector<double> W(std::size_t(n) * m), buf(std::size_t(m) * m);
    BlockVector v, w(sources[0]);
    auto to_lapack = [m] (const std::vector<double> &b,
                          LAPACKFullMatrix<double> &M)
      {
        M.reinit(m, m);
        for (unsigned int j = 0; j < m; j++)
          for (unsigned int i = 0; i < m; i++)
            M(i, j) = b[i + std::size_t(j) * m];
      };
    auto project = [&] (auto &Ak, const unsigned int k)
      {
        for (unsigned int c = 0; c < m; c++)
        {
          from_array(&model.V[std::size_t(n) * c], v);
          Ak.vmult(w, v);
          to_array(w, &W[std::size_t(n) * c]);
        }
        dense_gemm('T', 'N', m, m, n, model.V.data(), n, W.data(), n,
          buf.data(), m);
        to_lapack(buf, model.P[k]);
        for (unsigned int c = 0; c < m; c++)
          apply_J(&W[std::size_t(n) * c]);
        dense_gemm('T', 'N', m, m, n, model.V.data(), n, W.data(), n,
          buf.data(), m);
        to_lapack(buf, model.Q[k]);
      };

    for (unsigned int k = 0; k < n_terms; k++)
    {
      if (noise_diff)
      {
        NoiseAMatrix<dim, n_fe_degree> Ak(comm, *dof_handler,
          noise_diff->constraints);
        Ak.reinit_affine_term(*materials, *pert, noise_diff->boundary_conditions,
          noise_diff->albedo_factors, k);
        project(Ak, k);
        Ak.clear();
      }
      else
      {
        NoiseAMatrixSPN<dim, n_fe_degree> Ak(comm, *dof_handler,
          noise_spn->constraints);
        Ak.reinit_affine_term(*materials, *pert, n_moments,
          noise_spn->boundary_conditions, noise_spn->albedo_factors, k);
        project(Ak, k);
        Ak.clear();
      }
    }

    // Sources: b_i = V^T s_i
    const unsigned int n_src = sources.size();
    std::vector<double> S(std::size_t(n) * n_src), B(std::size_t(m) * n_src);
    for (unsigned int i = 0; i < n_src; i++)
      to_array(sources[i], &S[std::size_t(n) * i]);
    dense_gemm('T', 'N', m, n_src, n, model.V.data(), n, S.data(), n, B.data(),
      m);
    model.b.resize(n_src);
    for (unsigned int i = 0; i < n_src; i++)
    {
      model.b[i].reinit(m);
      std::copy(B.begin() + std::size_t(m) * i,
        B.begin() + std::size_t(m) * (i + 1), model.b[i].begin());
    }
  }

/**
 * @brief Full-order solve at @p freq with whichever noise solver this is.
 */
template <int dim, int n_fe_degree>
  unsigned int ROMNoise<dim, n_fe_degree>::solve_fom (const double freq,
    const BlockVector &rhs,
    BlockVector &u)
  {
    if (noise_diff)
      return noise_diff->solve_at(freq, rhs, u, matrixfree_type_A);
    return noise_spn->solve_at(freq, rhs, u, matrixfree_type_A);
  }

/**
 * @brief The full-order operator at @p freq, as the solves use it.
 */
template <int dim, int n_fe_degree>
  TransportMatrixComplexBase<dim, n_fe_degree>& ROMNoise<dim, n_fe_degree>::assemble_A (
    const double freq)
  {
    pert->set_frequency(freq);
    if (noise_diff)
    {
      noise_diff->A.reinit(*materials, *pert, noise_diff->boundary_conditions,
        noise_diff->albedo_factors, matrixfree_type_A);
      return noise_diff->A;
    }
    noise_spn->A.reinit(*materials, *pert, n_moments,
      noise_spn->boundary_conditions, noise_spn->albedo_factors, matrixfree_type_A);
    return noise_spn->A;
  }

template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::clear_A ()
  {
    if (noise_diff)
      noise_diff->A.clear();
    else
      noise_spn->A.clear();
  }

/**
 * @brief Weights of the affine terms: 1, i*omega and lambda_p/(lambda_p+i*omega).
 */
template <int dim, int n_fe_degree>
  std::vector<std::complex<double> > ROMNoise<dim, n_fe_degree>::affine_coefficients (
    const double freq) const
  {
    const double omega = 2 * M_PI * freq;
    std::vector<complex> c(n_terms);
    c[0] = complex(1.0, 0.0);
    c[1] = complex(0.0, omega);
    for (unsigned int p = 0; p + 2 < n_terms; p++)
      c[2 + p] = lambda[p] / complex(lambda[p], omega);
    return c;
  }

/**
 * @brief Reduced solve at @p freq for every source direction.
 *
 * @p time_query, when given, gets the time of one query: assembling the
 * reduced operator, its LU factorisation and the solve for one source. With
 * @p subset only the sources it lists are solved for, in that order.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::rom_solve (const ReducedModel &model,
    const double freq,
    std::vector<Vector<double> > &y,
    double *time_query,
    const std::vector<unsigned int> *subset) const
  {
    Timer t;
    t.start();
    const unsigned int m = model.m;
    const std::vector<complex> c = affine_coefficients(freq);
    LAPACKFullMatrix<double> Ar(m, m);
    for (unsigned int k = 0; k < n_terms; k++)
    {
      if (c[k].real() != 0.0)
        Ar.add(c[k].real(), model.P[k]);
      if (c[k].imag() != 0.0)
        Ar.add(c[k].imag(), model.Q[k]);
    }
    Ar.compute_lu_factorization();
    const double t_lu = t.wall_time();

    if (subset == nullptr)
      y = model.b;
    else
    {
      y.clear();
      for (const unsigned int i : *subset)
        y.push_back(model.b[i]);
    }
    for (auto &yi : y)
      Ar.solve(yi);
    if (time_query != nullptr)
      *time_query = t_lu + (t.wall_time() - t_lu) / y.size();
  }

/**
 * @brief u = V y
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::lift (const ReducedModel &model,
    const Vector<double> &y,
    BlockVector &u) const
  {
    std::vector<double> x(n_total);
    dense_gemm('N', 'N', n_total, 1, model.m, model.V.data(), n_total,
      y.begin(), model.m, x.data(), n_total);
    from_array(x.data(), u);
  }

/**
 * @brief Relative L2 errors of the reduced solutions V y[i] against u[i].
 */
template <int dim, int n_fe_degree>
  std::vector<double> ROMNoise<dim, n_fe_degree>::rel_errors (
    const ReducedModel &model,
    const std::vector<Vector<double> > &y,
    const std::vector<BlockVector> &u) const
  {
    const unsigned int n = n_total, m = model.m, n_src = y.size();
    std::vector<double> Y(std::size_t(m) * n_src), X(std::size_t(n) * n_src);
    for (unsigned int i = 0; i < n_src; i++)
      std::copy(y[i].begin(), y[i].end(), Y.begin() + std::size_t(m) * i);
    dense_gemm('N', 'N', n, n_src, m, model.V.data(), n, Y.data(), m, X.data(),
      n);

    std::vector<double> err(n_src);
    BlockVector d;
    for (unsigned int i = 0; i < n_src; i++)
    {
      from_array(&X[std::size_t(n) * i], d);
      d -= u[i];
      err[i] = norm_M(d) / norm_M(u[i]);
    }
    return err;
  }

/**
 * @brief Relative L2 errors of the orthogonal projections V V^T u[i]: the best
 * approximation the basis holds, against which the Galerkin solve is measured.
 */
template <int dim, int n_fe_degree>
  std::vector<double> ROMNoise<dim, n_fe_degree>::best_errors (
    const ReducedModel &model,
    const std::vector<BlockVector> &u) const
  {
    const unsigned int n = n_total, m = model.m, n_src = u.size();
    std::vector<double> U(std::size_t(n) * n_src), C(std::size_t(m) * n_src);
    for (unsigned int i = 0; i < n_src; i++)
      to_array(u[i], &U[std::size_t(n) * i]);
    dense_gemm('T', 'N', m, n_src, n, model.V.data(), n, U.data(), n, C.data(),
      m);
    std::vector<Vector<double> > y(n_src, Vector<double>(m));
    for (unsigned int i = 0; i < n_src; i++)
      std::copy(C.begin() + std::size_t(m) * i,
        C.begin() + std::size_t(m) * (i + 1), y[i].begin());
    return rel_errors(model, y, u);
  }

/**
 * @brief Relative L2 errors against the full-order test set.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::test_errors (const ReducedModel &model,
    std::vector<std::vector<double> > &err,
    std::vector<double> &err_total,
    double &time_online,
    double &time_query) const
  {
    const unsigned int n_src = sources.size();
    err.assign(n_test, std::vector<double>(n_src));
    err_total.resize(n_test);
    time_online = 0.0;
    time_query = 0.0;

    std::vector<Vector<double> > y;
    BlockVector u, diff_total;
    for (unsigned int t = 0; t < n_test; t++)
    {
      Timer timer_online;
      timer_online.start();
      double t_query = 0.0;
      rom_solve(model, test_freqs[t], y, &t_query);
      time_online += timer_online.wall_time() / n_test;
      time_query += t_query / n_test;

      diff_total.reinit(sources[0]);
      diff_total = 0.0;
      for (unsigned int i = 0; i < n_src; i++)
      {
        lift(model, y[i], u);
        u -= u_test[t][i];
        diff_total += u;
        err[t][i] = norm_M(u) / norm_test[t][i];
      }
      err_total[t] = norm_M(diff_total) / norm_test_total[t];
    }
  }

/**
 * @brief Compare the affine reduced operator with V^T A(freq) V built from the
 * full-order operator the solves use. Relative Frobenius norm over the leading
 * block of at most 200 basis vectors, which is all of it but in the joint
 * study.
 */
template <int dim, int n_fe_degree>
  double ROMNoise<dim, n_fe_degree>::check_affine (const ReducedModel &model,
    const double freq)
  {
    const unsigned int m = std::min(model.m, 200u), n = n_total;
    TransportMatrixComplexBase<dim, n_fe_degree> &A = assemble_A(freq);

    const std::vector<complex> c = affine_coefficients(freq);
    FullMatrix<double> Ar(m, m);
    for (unsigned int k = 0; k < n_terms; k++)
      for (unsigned int i = 0; i < m; i++)
        for (unsigned int j = 0; j < m; j++)
          Ar(i, j) += c[k].real() * model.P[k](i, j)
                      + c[k].imag() * model.Q[k](i, j);

    BlockVector v, w(sources[0]);
    std::vector<double> wa(n);
    double diff = 0.0, ref = 0.0;
    for (unsigned int j = 0; j < m; j++)
    {
      from_array(&model.V[std::size_t(n) * j], v);
      A.vmult(w, v);
      to_array(w, wa.data());
      for (unsigned int i = 0; i < m; i++)
      {
        const double *vi = &model.V[std::size_t(n) * i];
        const double d = std::inner_product(vi, vi + n, wa.begin(), 0.0);
        diff += (d - Ar(i, j)) * (d - Ar(i, j));
        ref += d * d;
      }
    }
    clear_A();
    return std::sqrt(diff / ref);
  }

/**
 * @brief Largest relative residual ||s - A(freq) V y|| / ||s|| over the source
 * directions.
 */
template <int dim, int n_fe_degree>
  double ROMNoise<dim, n_fe_degree>::greedy_indicator (const ReducedModel &model,
    const double freq)
  {
    std::vector<Vector<double> > y;
    rom_solve(model, freq, y);

    TransportMatrixComplexBase<dim, n_fe_degree> &A = assemble_A(freq);

    double worst = 0.0;
    BlockVector u, r;
    for (unsigned int i = 0; i < sources.size(); i++)
    {
      lift(model, y[i], u);
      r.reinit(u);
      A.vmult(r, u);
      r.sadd(-1.0, 1.0, sources[i]);
      worst = std::max(worst, r.l2_norm() / sources[i].l2_norm());
    }
    clear_A();
    return worst;
  }

/**
 * @brief Scalar FE mass matrix, applied to every block for the L2 norms.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::assemble_mass_matrix ()
  {
    const DoFHandler<dim> &dof_handler = *this->dof_handler;
    const IndexSet &owned = dof_handler.locally_owned_dofs();
    DynamicSparsityPattern dsp(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dsp);
    mass.reinit(owned, owned, dsp, comm);

    QGauss<dim> quadrature(n_fe_degree + 1);
    FEValues<dim> fe_values(dof_handler.get_fe(), quadrature,
      update_values | update_JxW_values);
    const unsigned int dofs_per_cell = dof_handler.get_fe().dofs_per_cell;
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

    for (const auto &cell : dof_handler.active_cell_iterators())
    {
      fe_values.reinit(cell);
      cell_matrix = 0;
      for (unsigned int q = 0; q < quadrature.size(); q++)
        for (unsigned int i = 0; i < dofs_per_cell; i++)
          for (unsigned int j = 0; j < dofs_per_cell; j++)
            cell_matrix(i, j) += fe_values.shape_value(i, q)
                                 * fe_values.shape_value(j, q)
                                 * fe_values.JxW(q);
      cell->get_dof_indices(local_dof_indices);
      mass.add(local_dof_indices, cell_matrix);
    }
    mass.compress(VectorOperation::add);
  }

/**
 * @brief L2 norm of the scalar flux of a split complex field, real and
 * imaginary parts together.
 */
template <int dim, int n_fe_degree>
  double ROMNoise<dim, n_fe_degree>::norm_M (const BlockVector &u) const
  {
    PETScWrappers::MPI::Vector phi(u.block(0)), tmp(u.block(0));
    double sum = 0.0;
    for (unsigned int g = 0; g < n_groups; g++)
      for (unsigned int part = 0; part < 2; part++)
      {
        const unsigned int b0 = 2 * g * n_moments + part;
        if (n_moments == 1)
          phi = u.block(b0);
        else
        {
          phi = 0.0;
          for (unsigned int m = 0; m < n_moments; m++)
            phi.add(phi_coeff[m], u.block(b0 + 2 * m));
        }
        mass.vmult(tmp, phi);
        sum += phi * tmp;
      }
    return std::sqrt(sum);
  }


/**
 * @brief Multiply a split complex vector by i: (re, im) -> (-im, re).
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::apply_J (const BlockVector &src,
    BlockVector &dst)
  {
    dst.reinit(src);
    for (unsigned int b = 0; b < src.n_blocks(); b += 2)
    {
      dst.block(b) = src.block(b + 1);
      dst.block(b) *= -1.0;
      dst.block(b + 1) = src.block(b);
    }
  }

/**
 * @brief Multiply a split complex column by i, in place.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::apply_J (double *x) const
  {
    for (unsigned int b = 0; b < n_blocks; b += 2)
    {
      double *re = x + std::size_t(b) * n_dofs;
      double *im = re + n_dofs;
      for (unsigned int i = 0; i < n_dofs; i++)
      {
        const double r = re[i];
        re[i] = -im[i];
        im[i] = r;
      }
    }
  }

/**
 * @brief Copy a block vector into a dense column, block after block.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::to_array (const BlockVector &u,
    double *x) const
  {
    for (unsigned int b = 0; b < n_blocks; b++)
    {
      const PetscScalar *a;
      VecGetArrayRead(u.block(b), &a);
      std::copy(a, a + n_dofs, x + std::size_t(b) * n_dofs);
      VecRestoreArrayRead(u.block(b), &a);
    }
  }

/**
 * @brief Copy a dense column into a block vector.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::from_array (const double *x,
    BlockVector &u) const
  {
    if (u.n_blocks() != n_blocks or u.size() != n_total)
      u.reinit(n_blocks, comm, n_dofs, n_dofs);
    for (unsigned int b = 0; b < n_blocks; b++)
    {
      PetscScalar *a;
      VecGetArray(u.block(b), &a);
      std::copy(x + std::size_t(b) * n_dofs, x + std::size_t(b + 1) * n_dofs, a);
      VecRestoreArray(u.block(b), &a);
    }
  }

/**
 * @brief n frequencies spaced evenly in log f over the range.
 */
template <int dim, int n_fe_degree>
  std::vector<double> ROMNoise<dim, n_fe_degree>::log_grid (const unsigned int n) const
  {
    if (n == 1)
      return std::vector<double>(1, std::sqrt(freq_min * freq_max));
    std::vector<double> f(n);
    const double a = std::log10(freq_min), b = std::log10(freq_max);
    for (unsigned int k = 0; k < n; k++)
      f[k] = std::pow(10.0, a + (b - a) * k / (n - 1));
    f.front() = freq_min;
    f.back() = freq_max;
    return f;
  }

/**
 * @brief n Chebyshev-Gauss nodes in log f over the range, ascending.
 */
template <int dim, int n_fe_degree>
  std::vector<double> ROMNoise<dim, n_fe_degree>::chebyshev_grid (
    const unsigned int n) const
  {
    std::vector<double> f(n);
    const double a = std::log10(freq_min), b = std::log10(freq_max);
    for (unsigned int k = 0; k < n; k++)
    {
      const double x = std::cos((2 * k + 1) * M_PI / (2 * n));
      f[k] = std::pow(10.0, a + (b - a) * (1 - x) / 2);
    }
    return f;
  }

template class ROMNoise<1, 1> ;
template class ROMNoise<1, 2> ;
template class ROMNoise<1, 3> ;
template class ROMNoise<1, 4> ;
template class ROMNoise<1, 5> ;

template class ROMNoise<2, 1> ;
template class ROMNoise<2, 2> ;
template class ROMNoise<2, 3> ;
template class ROMNoise<2, 4> ;
template class ROMNoise<2, 5> ;

template class ROMNoise<3, 1> ;
template class ROMNoise<3, 2> ;
template class ROMNoise<3, 3> ;
template class ROMNoise<3, 4> ;
template class ROMNoise<3, 5> ;
