/*
 * @file   rom_noise.cc
 * @brief  Reduced-basis model of the frequency-domain diffusion noise problem,
 *         parametrised by the frequency and the energy group of the source.
 */
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/utilities.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_values.h>

#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>

#include "../../include/rom/rom_noise.h"
#include "../../include/matrix_operators/matrix_operators_spn.h"
#include "../../include/utils.h"
#include "../../include/io/printing.h"

using namespace dealii;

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
    out_file = noise.out_file;
    tol_ksp_noise = noise.tol_ksp_noise;
    transport = "SP" + num_to_str(2 * n_moments - 1);
    phi_coeff.resize(n_moments);
    for (unsigned int m = 0; m < n_moments; m++)
      phi_coeff[m] = u_to_phi_coeff[0][m];

    read_parameters(prm);
    run();
  }

/**
 * @brief Read the study parameters.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::read_parameters (ParameterHandler &prm)
  {
    get_enum_from_options("-matrixfree_type_A", matrixfree_type_A);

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
      AssertRelease(rule != "log" or k_list.front() >= 2,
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
    AssertRelease(n_test >= 2, "N_Test must be at least 2");

    // Epsilon_M is the relative singular value below which a basis direction
    // is dropped; 0, its declared default, stands for 1e-12
    epsilon_sv = prm.get_double("Epsilon_M");
    get_double_from_options("-epsilon_M", epsilon_sv);
    if (epsilon_sv == 0.0)
      epsilon_sv = 1e-12;

  }

/**
 * @brief Run the whole study and append its tables to the .out file.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::run ()
  {
    timer.start();
    cout << std::endl;
    cout << "   ---------------------------" << std::endl;
    cout << "     ROM NOISE OVER FREQUENCY  " << std::endl;
    cout << "   ---------------------------" << std::endl << std::endl;

    // ----- Source -----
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

    for (unsigned int g = 0; g < n_groups; g++)
    {
      // Every moment of the group: the source of one group is one direction
      BlockVector s(n_blocks, comm, n_dofs, n_dofs);
      for (unsigned int m = 0; m < n_moments; m++)
      {
        const unsigned int b = 2 * (g * n_moments + m);
        s.block(b) = system_rhs->block(b);
        s.block(b + 1) = system_rhs->block(b + 1);
      }
      if (s.l2_norm() > 0.0)
      {
        src_groups.push_back(g);
        sources.push_back(s);
      }
    }
    AssertRelease(!sources.empty(), "The noise source is zero");
    const unsigned int n_src = sources.size();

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


    cout << "   Source groups: " << n_src << ", affine terms: " << n_terms
         << ", DoFs: " << n_blocks * n_dofs << std::endl;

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
    out << "Frequency range (Hz): " << freq_min << " " << freq_max << "\n";
    out << "N_Test: " << n_test << "\n";
    out << "N_Source_Directions: " << n_src << "\n";
    out << "N_Affine_Terms: " << n_terms << "\n";
    out << "Singular value cutoff: " << epsilon_sv << "\n";
    out << "KSP_Noise_Tolerance: " << tol_ksp_noise
        << " (the ROM error cannot be resolved below it)\n";
    out << "DoFs: " << n_blocks * n_dofs << "\n";
    out << "FOM time per solve (s): " << time_fom_per_solve << "\n";
    out << "FOM outer iterations per solve: " << its_per_solve << "\n\n";
    print_vector_in_file(test_freqs, out, "Test frequencies (Hz):\n", true, 6);
    print_vector_in_file(k_list, out, "K list:\n", true);

    bool affine_checked = false;
    for (const auto &rule : rules)
    {
      cout << std::endl << "   Rule: " << rule << std::endl;
      std::vector<unsigned int> dims;
      std::vector<double> mean_err, max_err, max_err_snap, time_online;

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
        build_basis(snaps, model);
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
          double t_online = 0.0;
          double mean = 0.0, max = 0.0;
          test_errors(model, err, err_total, t_online);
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

          dims.push_back(model.V.size());
          mean_err.push_back(mean);
          max_err.push_back(max);
          max_err_snap.push_back(max_snap);
          time_online.push_back(t_online);
          mean_rel_error = mean;
          max_rel_error = max;
          cout << "      K = " << k << "  dim = " << model.V.size()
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
    }

    out << "Affine check (rel. Frobenius): " << affine_check << "\n";
    out << "FOM time per frequency, all source directions (s): "
        << time_fom_per_solve * n_src << "\n";
    out << "FOM solves: " << n_fom_solves << "\n";
    out << "ROM Noise Wall Time (s): " << timer.wall_time() << "\n";
    out.close();

    cout << std::endl << "   ROM noise study finished in " << timer.wall_time()
         << " s." << std::endl;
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
    {
      Timer t;
      t.start();
      n_fom_its += solve_fom(freq, sources[i], u[i]);
      time_fom_solve += t.wall_time();
      n_fom_solves++;
    }
  }

/**
 * @brief Snapshots at @p freq, taken from the test set when the frequency is
 * one of its points.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::snapshots_at (const double freq,
    std::vector<BlockVector> &u)
  {
    for (unsigned int t = 0; t < test_freqs.size(); t++)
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
 * Classical Gram-Schmidt run twice gives Q R, and the SVD of the small R gives
 * the POD of the snapshot matrix without forming it. Each snapshot is
 * normalised first so the basis does not favour the frequencies with the
 * largest response.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::build_basis (
    const std::vector<BlockVector> &snaps,
    ReducedModel &model)
  {
    std::vector<BlockVector> cols;
    for (const auto &s : snaps)
    {
      const double nrm = s.l2_norm();
      if (nrm == 0.0)
        continue;
      BlockVector c(s);
      c /= nrm;
      BlockVector jc;
      apply_J(c, jc);
      cols.push_back(c);
      cols.push_back(jc);
    }

    const unsigned int n_cols = cols.size();
    FullMatrix<double> R(n_cols, n_cols);
    std::vector<BlockVector> Q(n_cols);
    for (unsigned int j = 0; j < n_cols; j++)
    {
      // Q takes over the column; the copy is not needed afterwards
      Q[j].swap(cols[j]);
      for (unsigned int pass = 0; pass < 2; pass++)
        for (unsigned int i = 0; i < j; i++)
        {
          const double h = Q[i] * Q[j];
          R(i, j) += h;
          Q[j].add(-h, Q[i]);
        }
      const double nrm = Q[j].l2_norm();
      R(j, j) = nrm;
      if (nrm > 0.0)
        Q[j] /= nrm;
    }

    // operator= from a FullMatrix copies into the existing size, so size it first
    LAPACKFullMatrix<double> R_svd(n_cols, n_cols);
    R_svd = R;
    R_svd.compute_svd();
    const LAPACKFullMatrix<double> &U = R_svd.get_svd_u();

    model.singular_values.resize(n_cols);
    for (unsigned int i = 0; i < n_cols; i++)
      model.singular_values[i] = R_svd.singular_value(i);

    unsigned int m = 0;
    while (m < n_cols
           and model.singular_values[m] > epsilon_sv * model.singular_values[0])
      m++;
    // Singular values come in pairs, u and i*u; keep both of the last pair
    if (m % 2 == 1 and m < n_cols)
      m++;

    model.V.resize(m);
    for (unsigned int i = 0; i < m; i++)
    {
      model.V[i].reinit(Q[0]);
      model.V[i] = 0.0;
      for (unsigned int j = 0; j < n_cols; j++)
        model.V[i].add(U(j, i), Q[j]);
    }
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
    const unsigned int m = model.V.size();
    model.P.resize(n_terms);
    model.Q.resize(n_terms);

    for (unsigned int k = 0; k < n_terms; k++)
    {
      if (noise_diff)
      {
        NoiseAMatrix<dim, n_fe_degree> Ak(comm, *dof_handler,
          noise_diff->constraints);
        Ak.reinit_affine_term(*materials, *pert, noise_diff->boundary_conditions,
          noise_diff->albedo_factors, k);
        project_term(Ak, k, model);
        Ak.clear();
      }
      else
      {
        NoiseAMatrixSPN<dim, n_fe_degree> Ak(comm, *dof_handler,
          noise_spn->constraints);
        Ak.reinit_affine_term(*materials, *pert, n_moments,
          noise_spn->boundary_conditions, noise_spn->albedo_factors, k);
        project_term(Ak, k, model);
        Ak.clear();
      }
    }

    model.b.resize(sources.size());
    for (unsigned int i = 0; i < sources.size(); i++)
    {
      model.b[i].reinit(m);
      for (unsigned int r = 0; r < m; r++)
        model.b[i](r) = model.V[r] * sources[i];
    }
  }

/**
 * @brief P_k = V^T A_k V and Q_k = V^T J A_k V for one assembled term.
 */
template <int dim, int n_fe_degree>
  template <class Operator>
  void ROMNoise<dim, n_fe_degree>::project_term (Operator &Ak,
    const unsigned int k,
    ReducedModel &model)
  {
    const unsigned int m = model.V.size();
    FullMatrix<double> P(m, m), Q(m, m);
    BlockVector w(model.V[0]), jw;
    for (unsigned int c = 0; c < m; c++)
    {
      Ak.vmult(w, model.V[c]);
      apply_J(w, jw);
      for (unsigned int r = 0; r < m; r++)
      {
        P(r, c) = model.V[r] * w;
        Q(r, c) = model.V[r] * jw;
      }
    }
    model.P[k].reinit(m, m);
    model.P[k] = P;
    model.Q[k].reinit(m, m);
    model.Q[k] = Q;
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
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::rom_solve (const ReducedModel &model,
    const double freq,
    std::vector<Vector<double> > &y) const
  {
    const unsigned int m = model.V.size();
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

    y = model.b;
    for (auto &yi : y)
      Ar.solve(yi);
  }

/**
 * @brief u = V y
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::lift (const ReducedModel &model,
    const Vector<double> &y,
    BlockVector &u) const
  {
    u.reinit(model.V[0]);
    u = 0.0;
    for (unsigned int r = 0; r < model.V.size(); r++)
      u.add(y(r), model.V[r]);
  }

/**
 * @brief Relative L2 errors against the full-order test set.
 */
template <int dim, int n_fe_degree>
  void ROMNoise<dim, n_fe_degree>::test_errors (const ReducedModel &model,
    std::vector<std::vector<double> > &err,
    std::vector<double> &err_total,
    double &time_online) const
  {
    const unsigned int n_src = sources.size();
    err.assign(n_test, std::vector<double>(n_src));
    err_total.resize(n_test);
    time_online = 0.0;

    std::vector<Vector<double> > y;
    BlockVector u, diff_total;
    for (unsigned int t = 0; t < n_test; t++)
    {
      Timer timer_online;
      timer_online.start();
      rom_solve(model, test_freqs[t], y);
      time_online += timer_online.wall_time() / n_test;

      diff_total.reinit(model.V[0]);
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
 * full-order operator the solves use. Relative Frobenius norm.
 */
template <int dim, int n_fe_degree>
  double ROMNoise<dim, n_fe_degree>::check_affine (const ReducedModel &model,
    const double freq)
  {
    const unsigned int m = model.V.size();
    TransportMatrixComplexBase<dim, n_fe_degree> &A = assemble_A(freq);

    const std::vector<complex> c = affine_coefficients(freq);
    FullMatrix<double> Ar(m, m);
    for (unsigned int k = 0; k < n_terms; k++)
      for (unsigned int i = 0; i < m; i++)
        for (unsigned int j = 0; j < m; j++)
          Ar(i, j) += c[k].real() * model.P[k](i, j)
                      + c[k].imag() * model.Q[k](i, j);

    BlockVector w(model.V[0]);
    double diff = 0.0, ref = 0.0;
    for (unsigned int j = 0; j < m; j++)
    {
      A.vmult(w, model.V[j]);
      for (unsigned int i = 0; i < m; i++)
      {
        const double d = model.V[i] * w;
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
