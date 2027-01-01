/**
 * @file   test.cc
 * @brief  Implementation some tests. Execute them with ./femffusion -t
 */
#include <deal.II/base/parameter_handler.h>
#include <math.h>
#include <cstdlib>
#include <sys/wait.h>
#include <unistd.h>
#include <iomanip>
#include <sstream>
#include <filesystem>

#include "../include/test.h"
#include "../include/utils.h"
#include "../include/femffusion.h"
#include "../include/static_diffusion.h"
#include "../include/static_spn.h"
#include "../include/static_sdpn.h"
#include "../include/static_full_spn.h"
#include "../include/time_computation.h"
#include "../include/time_computation_spn.h"

#include "../include/noise/noise_diffusion.h"
#include "../include/noise/noise_spn.h"
#include "../include/noise/noise_full_spn.h"

#include "../include/rom/rom_kinetics.h"
#include "../include/rom/rom_static.h"
#include "../include/rom/rom_noise.h"
#include "../include/rom/rom_utils.h"

using namespace dealii;

/**
 * @brief Run all test asserting the right values.
 */
int run_tests ()
{
  std::string input_file, out_file;

#ifdef DEBUG
  std::cout<<" Compiled in DEBUG mode! "<<std::endl;
  std::cout<<" Tests does not work in this mode. "<<std::endl;
  exit(0);
#endif

  //-----------------------------------------------------------------//
  std::cout << std::endl;
  std::cout << "----------------------------" << std::endl;
  std::cout << "    RUNNING TESTS           " << std::endl;
  std::cout << "----------------------------" << std::endl;

  // Run test in utils.cc
  run_tests_utils();
  // ---------------------------------------------------------------------//
  // ----------------------------- TEST ROM ------------------------------//
  // ---------------------------------------------------------------------//
  test_POD_groupwise();
  test_LUPOD_extended();
  test_LUPOD_extended_group_wise();
  test_SOPT();

  //-----------------------------------------------------------------//
  // TEST 1D_hom_slab_2cm
  input_file = "test/1D_hom_slab_2cm/1D_hom_zerocurrent.prm";
  out_file = "test/1D_hom_slab_2cm/1D_hom_zerocurrent.out";
  test_keff_problem(input_file, 2.5);

  std::vector<double> power(
      { 1.0 });
  chek_output_vector(out_file, "Neutron Power", power);
  std::vector<double> eig(
      { 2.5 });
  chek_output_vector(out_file, "The Eigenvalues are:", eig);
  std::vector<double> ff(
      { 10.0 });
  chek_output_vector(out_file, "Group 1 flux", ff);
  std::vector<double> tf(
      { 0.0 });
  chek_output_vector(out_file, "Group 2 flux", tf);

  input_file = "test/1D_hom_slab_2cm/1D_hom_zeroflux.prm";
  test_keff_problem(input_file, 0.271012);

  input_file = "test/1D_hom_slab_2cm/1D_hom_vacuum.prm";
  test_keff_problem(input_file, 0.587489);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_hom_slab_2cm_full_spn
  input_file = "test/1D_hom_slab_2cm_full_spn/1D_hom_zerocurrent_fsp1.prm";
  test_keff_problem(input_file, 2.5);

  // Full SP1 with J.n = alpha phi / 2 on each face, alpha = 0.5 on the left
  // face (code 3) and 5.0 on the right face (code 4): phi = cos(B x) +
  // alpha_L/(2 D B) sin(B x), D = 1/3, B the smallest root of the right face
  // condition, and k = nuSf/(Sa + D B^2) = 0.549920
  input_file = "test/1D_hom_slab_2cm_full_spn/1D_hom_albedo_fsp1.prm";
  test_keff_problem(input_file, 0.549920);

  // Code 4 on both faces with the same factors: each face takes the factor
  // of its code, 5.0, not the factor at its face index. The flux is
  // cos(B (x - 1)) with D B tan(B) = alpha/2, and k = 0.336919
  input_file = "test/1D_hom_slab_2cm_full_spn/1D_hom_albedo_4_4_fsp1.prm";
  test_keff_problem(input_file, 0.336919);

  input_file = "test/1D_hom_slab_2cm_full_spn/1D_hom_zerocurrent_fsp3.prm";
  test_keff_problem(input_file, 2.5);

  // Zero flux on both faces. Full SP1 must give the diffusion values of
  // test/1D_hom_slab_2cm, k = nuSf/(Sa + D B^2), D = 1/3: B = pi/2 for the
  // first mode, 0.271012, and B = pi for the second, 0.0737492. Constrained
  // rows must add no eigenvalue above them
  input_file = "test/1D_hom_slab_2cm_full_spn/1D_hom_zeroflux_fsp1.prm";
  out_file = "test/1D_hom_slab_2cm_full_spn/1D_hom_zeroflux_fsp1.out";
  test_keff_problem(input_file, 0.271012);
  std::vector<double> eig_zeroflux(
      { 0.271012, 0.0737492 });
  chek_output_vector(out_file, "The Eigenvalues are:", eig_zeroflux, 2, 2e-5);
  // The flux of both modes must be zero on the faces
  test_full_spn_zero_flux_faces(input_file);

  // Full SP3 with phi_0 = phi_2 = 0 on both faces: phi_0, phi_2 ~ sin(pi x/2)
  // and phi_1, phi_3 ~ cos(pi x/2) solve the P3 equations with k = 0.364217
  input_file = "test/1D_hom_slab_2cm_full_spn/1D_hom_zeroflux_fsp3.prm";
  test_keff_problem(input_file, 0.364217);
  test_full_spn_zero_flux_faces(input_file);

  // Full SP1, 2 groups of test/1D_hom_slab_2g_2cm, zero flux in both groups:
  // k = (nuSf1 + nuSf2 S12/(Sa2 + D B^2))/(Sa1 + S12 + D B^2) = 0.271012
  input_file = "test/1D_hom_slab_2cm_full_spn/1D_hom_2g_zeroflux_fsp1.prm";
  test_keff_problem(input_file, 0.271012);
  test_full_spn_zero_flux_faces(input_file);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_hom_slab_10cm
  input_file = "test/1D_hom_slab_10cm/1D_hom_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/1D_hom_slab_10cm/1D_hom_zeroflux.prm";
  test_keff_problem(input_file, 1.88113);

  input_file = "test/1D_hom_slab_10cm/1D_hom_vacuum.prm";
  test_keff_problem(input_file, 1.98917);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_spn_matrixfree_albedo
  // SP3, 2 groups, faces in two Albedo sets (0.5 and 2.0): every
  // Matrix_Free_Type must give the k of the allocated matrices.
  // Semi-analytic solution of the same SP3 equations: 0.78628614
  input_file = "test/1D_spn_matrixfree_albedo/sp3_full_allocated.prm";
  test_keff_problem(input_file, 0.7862861, 1e-6);

  input_file = "test/1D_spn_matrixfree_albedo/sp3_non_diagonal.prm";
  test_keff_problem(input_file, 0.7862861, 1e-6);

  input_file = "test/1D_spn_matrixfree_albedo/sp3_full_matrixfree.prm";
  test_keff_problem(input_file, 0.7862861, 1e-6);

  // Faces 4 3: set 1 (2.0) on the left and set 0 (0.5) on the right, so
  // that the set is not the boundary id (semi-analytic: 0.73426424)
  input_file = "test/1D_spn_matrixfree_albedo/sp3_non_diagonal_swap.prm";
  test_keff_problem(input_file, 0.7342642, 1e-6);

  input_file = "test/1D_spn_matrixfree_albedo/sp3_full_matrixfree_swap.prm";
  test_keff_problem(input_file, 0.7342642, 1e-6);

  // The same with SDP3
  input_file = "test/1D_spn_matrixfree_albedo/sdp3_full_allocated.prm";
  test_keff_problem(input_file, 0.7872701, 1e-6);

  input_file = "test/1D_spn_matrixfree_albedo/sdp3_non_diagonal.prm";
  test_keff_problem(input_file, 0.7872701, 1e-6);

  input_file = "test/1D_spn_matrixfree_albedo/sdp3_full_matrixfree.prm";
  test_keff_problem(input_file, 0.7872701, 1e-6);

  // Diffusion, one factor per set and group (semi-analytic: 0.76382594)
  input_file = "test/1D_spn_matrixfree_albedo/diff_full_allocated.prm";
  test_keff_problem(input_file, 0.7638259, 1e-6);

  input_file = "test/1D_spn_matrixfree_albedo/diff_full_matrixfree.prm";
  test_keff_problem(input_file, 0.7638259, 1e-6);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_hom_slab_2cm_SP3
  input_file = "test/1D_hom_slab_2cm_SP3/1D_hom_SP3.prm";
  test_keff_problem(input_file, 0.6529562);

  input_file = "test/1D_hom_slab_2cm_SP3/1D_hom_SP5.prm";
  test_keff_problem(input_file, 0.660523);

  input_file = "test/1D_hom_slab_2cm_SP3/1D_hom_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/1D_hom_slab_2cm_SP3/1D_hom_zeroflux.prm";
  test_keff_problem(input_file, 0.364217);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_full_spn_assembly_average
  // Full SPN power and flux per cell of the input, with the cells refined.
  // One material: in every mode and every cell, the power must be
  // sum_g sigma_f,g phi_g, with sigma_f divided by k (make_critical).
  // 1 group, vacuum, refined once
  input_file = "test/1D_full_spn_assembly_average/1D_fsp1_vacuum.prm";
  test_full_spn_per_cell<1, 2>(input_file);

  // 1 group, zero current | vacuum, first two modes, refined once: the first
  // cell of the second mode has the sign opposite to its total power
  input_file = "test/1D_full_spn_assembly_average/1D_fsp1_two_modes_mirror.prm";
  test_full_spn_per_cell<1, 2>(input_file);

  // 1 group, vacuum | zero current, first two modes, refined once
  input_file = "test/1D_full_spn_assembly_average/1D_fsp1_two_modes.prm";
  test_full_spn_per_cell<1, 2>(input_file);

  // 1 group, vacuum, first two modes, not refined: the second mode is
  // antisymmetric, its total power is about 0
  input_file = "test/1D_full_spn_assembly_average/1D_fsp1_vacuum_two_modes.prm";
  test_full_spn_per_cell<1, 2>(input_file);

  // 2 groups, zero current, refined twice: flat flux with the infinite
  // medium spectrum, k = (nuSf1 + nuSf2 S12/Sa2)/(Sa1 + S12) = 31/24, and
  // with mean power 1, phi1 = k/(Sf1 + Sf2 S12/Sa2) = 15500/189 and
  // phi2 = phi1 S12/Sa2 = 3875/189
  std::vector<double> flux_2g = { 82.01058201058201, 20.502645502645503 };
  input_file = "test/1D_full_spn_assembly_average/1D_fsp1_2g_zerocurrent.prm";
  test_full_spn_per_cell<1, 1>(input_file, flux_2g);

  //
  //-----------------------------------------------------------------//
  // TEST 2D_full_spn_two_modes
  // 2D Full SP1 (three components), 2 groups, zero current, first two modes,
  // not refined: the first mode is flat with the flux above, the second
  // changes sign along x
  input_file = "test/2D_full_spn_two_modes/2D_fsp1_2g_zerocurrent.prm";
  test_full_spn_per_cell<2, 2>(input_file, flux_2g);

  //
  //-----------------------------------------------------------------//
  // TEST 2D_full_spn_geometry_matrix
  // 2D Full SP1, 2 groups, zero current, a Geometry_Matrix of 3 x 2 cells
  // without the last cell of its second row: the flux is flat with the
  // flux_2g of each of the 5 cells and k is the infinite medium value 31/24
  input_file = "test/2D_full_spn_geometry_matrix/2D_fsp1_geometry_matrix.prm";
  test_keff_problem(input_file, 1.291667);
  test_full_spn_per_cell<2, 1>(input_file, flux_2g);

  // The same cells in two planes: 10 cells, k = 31/24 and power 1 in each
  // cell of the second plane
  input_file = "test/3D_full_spn_geometry_matrix/3D_fsp1_geometry_matrix.prm";
  out_file = "test/3D_full_spn_geometry_matrix/3D_fsp1_geometry_matrix.out";
  test_keff_problem(input_file, 1.291667);
  std::vector<double> power_plane(
      { 1.0, 1.0, 1.0, 1.0, 1.0 });
  chek_output_vector(out_file, "Plane 2", power_plane, 2);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_hom_slab_2g_2cm
  input_file = "test/1D_hom_slab_2g_2cm/1D_hom_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/1D_hom_slab_2g_2cm/1D_hom_zeroflux.prm";
  test_keff_problem(input_file, 0.271012);

  input_file = "test/1D_hom_slab_2g_2cm/1D_hom_vacuum.prm";
  test_keff_problem(input_file, 0.587489);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_full_spn_vtk_modes
  // Full SPN .vtk output of every mode and group: with linear elements, the
  // mean of the two nodal flux values of a cell must be the flux of the cell.
  // 1 group, vacuum | zero current, first two modes
  input_file = "test/1D_full_spn_vtk_modes/1D_fsp1_two_modes.prm";
  test_full_spn_vtk_modes(input_file);

  // 2 groups, vacuum | zero current, first three modes
  input_file = "test/1D_full_spn_vtk_modes/1D_fsp1_2g_three_modes.prm";
  test_full_spn_vtk_modes(input_file);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_output_folder
  // Output_Filename inside two folders that do not exist: every static
  // solver must create them and write its output file there
  input_file = "test/1D_output_folder/diffusion.prm";
  test_output_folder(input_file, "test/1D_output_folder/out", 2.5);

  input_file = "test/1D_output_folder/sp3.prm";
  test_output_folder(input_file, "test/1D_output_folder/out", 2.5);

  input_file = "test/1D_output_folder/sdp3.prm";
  test_output_folder(input_file, "test/1D_output_folder/out", 2.5);

  input_file = "test/1D_output_folder/fsp1.prm";
  test_output_folder(input_file, "test/1D_output_folder/out", 2.5);

  //
  //-----------------------------------------------------------------//
  // TEST 2D_hom_slab_2cm
  // pseudo 2D problem -> Must be the same results as 1D_hom_2cm
  input_file = "test/2D_hom_slab_2cm/2D_hom_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/2D_hom_slab_2cm/2D_hom_zeroflux.prm";
  test_keff_problem(input_file, 0.271012);

  input_file = "test/2D_hom_slab_2cm/2D_hom_vacuum.prm";
  test_keff_problem(input_file, 0.587489);

  //
  //-----------------------------------------------------------------//
  // TEST 2D_hom_2cm
  // Real 2D problem with 2g
  input_file = "test/2D_hom/2D_hom_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/2D_hom/2D_hom_zeroflux.prm";
  test_keff_problem(input_file, 0.143272);

  input_file = "test/2D_hom/2D_hom_vacuum.prm";
  test_keff_problem(input_file, 0.332854);

  //
  //-----------------------------------------------------------------//
  // TEST 2D_hom_multigroup
  //
  input_file = "test/2D_hom_multigroup/2D_hom_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/2D_hom_multigroup/2D_hom_zeroflux.prm";
  test_keff_problem(input_file, 0.143272);

  input_file = "test/2D_hom_multigroup/2D_hom_vacuum.prm";
  test_keff_problem(input_file, 0.332854);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_xml_noise_chid
  // XML noise with one precursor family, with and without ChiD (ChiD = Chi).
  // Uniform noise on a zero-current slab: delta_phi = c phi with
  // c = -dSigma_r / (i w/v + nuSigma_f/k beta i w/(lambda + i w)), |c| = 7.4937466,
  // phi = k/Sigma_f = 125 on 17 dofs: |c| 125 sqrt(17) = 3862.18860
  input_file = "test/1D_xml_noise_chid/noise_chid.prm";
  test_noise_problem(input_file, 3862.188597, 3.86e-3);
  input_file = "test/1D_xml_noise_chid/noise_no_chid.prm";
  test_noise_problem(input_file, 3862.188597, 3.86e-3);
  // Two groups, no nprecursors: with Beta_eff and Lambda_eff from the DYN file every
  // fission neutron is born in group 1. Closed form 106.80656619; a prompt spectrum
  // (1, chi_2) gives 42.82 and a delayed spectrum (1, 1) 106.80651, hence the tolerance.
  input_file = "test/1D_xml_noise_chid/noise_2g_dyn.prm";
  test_noise_problem(input_file, 106.80656619, 5e-6);

  //
  //-----------------------------------------------------------------//
  // TEST   2D_biblis_test
  // Testing degenerated eigenvalues (2 or more equal eigenvalues due to symmetry).
  // Every BIBLIS reference here uses Sigma_a2 = 0.0750580 for material 1, the
  // published value; the .xsec files used to carry Nakata's transposed
  // 0.0750058, which put every k-eff about 15 pcm high (see biblis.xsec).
  input_file = "test/2D_biblis_test/biblis_FE3.prm";
  out_file = "test/2D_biblis_test/biblis_FE3.out";
  test_keff_problem(input_file, 1.02518);
  std::vector<double> eigs(
      { 1.025180, 1.018218, 1.018218, 1.007705, 1.006674 });
  chek_output_vector(out_file, "The Eigenvalues are:", eigs, eigs.size(), 1e-5);

  input_file = "test/2D_biblis_test/biblis_SP3.prm";
  test_keff_problem(input_file, 1.02187);

  // Bifpam solver with FE=1 initialization
  input_file = "test/2D_biblis_test/biblis_bipfam.prm";
  test_keff_problem(input_file, 1.02518);
  out_file = "test/2D_biblis_test/biblis_bifpam.out";
  chek_output_vector(out_file, "The Eigenvalues are:", eigs, eigs.size(), 1e-5);

  // Bifpam solver with FE=1 initialization for SP3
  input_file = "test/2D_biblis_test/biblis_SP3_bifpam.prm";
  test_keff_problem(input_file, 1.02570);

  // The newton and hybrid solvers on the same reactor, which also has the
  // degenerate pair above. Both used to die here: newton with a SIGSEGV when
  // it had no initial guess, and both of them on a vector length mismatch,
  // since the Newton system carries the eigenvalues alongside the flux.
  input_file = "test/2D_biblis_test/biblis_newton.prm";
  test_keff_problem(input_file, 1.02518);
  out_file = "test/2D_biblis_test/biblis_newton.out";
  chek_output_vector(out_file, "The Eigenvalues are:", eigs, eigs.size(), 1e-5);

  input_file = "test/2D_biblis_test/biblis_hybrid.prm";
  test_keff_problem(input_file, 1.02518);
  out_file = "test/2D_biblis_test/biblis_hybrid.out";
  chek_output_vector(out_file, "The Eigenvalues are:", eigs, eigs.size(), 1e-5);

  // SDPN. Nothing else in the suite exercises this approximation. The closure
  // coefficients of matrix_operators_sdpn.cc are tabulated per moment order and
  // per SPDN_Type, so each combination needs its own case; above SDP3 there are
  // no coefficients at all and the solvers now refuse instead of returning nan.
  input_file = "test/2D_biblis_test/biblis_SDP1.prm";
  test_keff_problem(input_file, 1.0257116);
  input_file = "test/2D_biblis_test/biblis_SDP2.prm";
  test_keff_problem(input_file, 1.0257073);
  input_file = "test/2D_biblis_test/biblis_SDP3.prm";
  test_keff_problem(input_file, 1.0257078);

  // The Nazari closure instead of the Damian one.
  input_file = "test/2D_biblis_test/biblis_SDP2_nazari.prm";
  test_keff_problem(input_file, 1.0257073);

  // Same SDP3 problem with every block assembled. The off-diagonal blocks are
  // applied matrix-free by default, so this pins the two paths together.
  input_file = "test/2D_biblis_test/biblis_SDP3_allocated.prm";
  test_keff_problem(input_file, 1.0257078);

  // Albedo boundary conditions through the three Matrix_Free_Types. They must
  // all give the same k-effective: the matrix-free blocks used to apply a
  // hard-coded factor of 100 in place of Albedo_Factors (the mass blocks) and
  // to index it per energy group without the Marshak weight (the diagonal
  // blocks), so they disagreed with the assembled ones and the eigenvalue
  // solver did not converge at all under the default non_diagonal.
  const double keff_albedo = 1.0257141;
  input_file = "test/2D_biblis_test/biblis_SP3_albedo_full_allocated.prm";
  test_keff_problem(input_file, keff_albedo);
  input_file = "test/2D_biblis_test/biblis_SP3_albedo_non_diagonal.prm";
  test_keff_problem(input_file, keff_albedo);
  input_file = "test/2D_biblis_test/biblis_SP3_albedo_full_matrixfree.prm";
  test_keff_problem(input_file, keff_albedo);

  // The SDPN operators share that boundary code.
  input_file = "test/2D_biblis_test/biblis_SDP3_albedo.prm";
  test_keff_problem(input_file, 1.0257190);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_read_xs_file
  // Type_Perturbation = Read_XS_File: a table of cross sections against time,
  // interpolated linearly between its entries. The reader used to sit inside a
  // commented-out block, so the table stayed empty and the transient ran with
  // the cross sections never perturbed - the power stayed flat at 1.0 and even
  // a missing Read_XS_Filename went unreported. Material 2 here loses 2% of its
  // thermal absorption over the first half second, which has to move the power.
  // The table's Sigma_f used to be left undivided by keff, which pulled the
  // first power down to 0.99873.
  double power_read_xs[] =
                             { 9.9999851853e-01, 1.0162026366e+00,
                               1.0352506995e+00, 1.0561133203e+00,
                               1.0788624504e+00, 1.1036983565e+00,
                               1.1308666507e+00, 1.1606574203e+00,
                               1.1934137901e+00, 1.2295437751e+00,
                               1.2695356317e+00 };
  std::vector<double> power_read_xs_file(power_read_xs,
    power_read_xs + sizeof(power_read_xs) / sizeof(double));

  input_file = "test/1D_read_xs_file/1D_read_xs.prm";
  test_keff_problem(input_file, 0.982768);
  test_power_evolution(input_file, power_read_xs_file, 1e-6);

  //
  //-----------------------------------------------------------------//
  // TEST 1D_perturbation_functions
  // The perturbation shapes that used to abort with "not implemented yet" or
  // "Invalid type of perturbation" and are now real: a step, a randomised step,
  // and the two forms of the sinusoid.

  // Constant: the cross section named by XS_Name jumps by Amplitude at t > 0.
  // Material 2 loses 1e-3 of its absorption, so the power climbs.
  double power_constant[] =
                              { 9.9999922405e-01, 1.9105648716e+00,
                                2.5629163975e+00, 3.0228323333e+00,
                                3.3502678191e+00, 3.5881836277e+00,
                                3.7659137728e+00, 3.9032504284e+00,
                                4.0135088900e+00, 4.1056414844e+00,
                                4.1856669660e+00 };
  std::vector<double> power_const(power_constant,
    power_constant + sizeof(power_constant) / sizeof(double));
  input_file = "test/1D_perturbation_functions/1D_constant.prm";
  test_keff_problem(input_file, 0.982768);
  test_power_evolution(input_file, power_const, 1e-6);

  // Random_XS: seven cross sections of every material moved once by up to
  // XS_Perturbation_Fraction and then held. The draw is seeded, so this is
  // reproducible.
  double power_random[] =
                            { 9.9999922405e-01, 1.1636859652e+00,
                              1.2275146292e+00, 1.2530222738e+00,
                              1.2637398851e+00, 1.2687395465e+00,
                              1.2715234160e+00, 1.2734439122e+00,
                              1.2750234175e+00, 1.2764638333e+00,
                              1.2778433367e+00 };
  std::vector<double> power_rand(power_random,
    power_random + sizeof(power_random) / sizeof(double));
  input_file = "test/1D_perturbation_functions/1D_random_xs.prm";
  test_keff_problem(input_file, 0.982768);
  test_power_evolution(input_file, power_rand, 1e-6);

  // Sinus driven by Amplitude on one named cross section.
  double power_sinus_one[] =
                                { 9.9999922405e-01, 1.0204373754e+00,
                                  1.0496649225e+00, 1.0843999891e+00,
                                  1.1239187240e+00, 1.1683721409e+00,
                                  1.2182595998e+00, 1.2742628916e+00,
                                  1.3371969542e+00, 1.4079977238e+00,
                                  1.4877193518e+00 };
  std::vector<double> power_sin_one(power_sinus_one,
    power_sinus_one + sizeof(power_sinus_one) / sizeof(double));
  input_file = "test/1D_perturbation_functions/1D_sinus_one_xs.prm";
  test_keff_problem(input_file, 0.982768);
  test_power_evolution(input_file, power_sin_one, 1e-6);

  // Sinus driven by the Amplitudes list over every cross section of a material.
  // Seven energy groups, so 4 * 7 - 1 = 27 amplitudes; this perturbation used
  // to refuse anything but two groups.
  double power_sinus_all[] =
                                { 9.9999999986e-01, 1.0341214336e+00,
                                  1.0739076057e+00, 1.1170088721e+00,
                                  1.1633572892e+00, 1.2130836333e+00,
                                  1.2663220305e+00, 1.3231831296e+00,
                                  1.3837408606e+00, 1.4480181659e+00,
                                  1.5159701326e+00 };
  std::vector<double> power_sin_all(power_sinus_all,
    power_sinus_all + sizeof(power_sinus_all) / sizeof(double));
  input_file = "test/1D_perturbation_functions/1D_sinus_all_7g.prm";
  test_keff_problem(input_file, 0.837574);
  test_power_evolution(input_file, power_sin_all, 1e-6);

  // Read_XML_File: interpolate from the cross sections the run started with to
  // the ones of an XML file, reaching them exactly at Time_End. Every material
  // ends with 0.5% more thermal absorption, so the power falls smoothly to
  // about 0.62. Setting that XML to the initial cross sections instead leaves
  // the power flat, which is how the interpolation was checked.
  double power_read_xml[] =
                              { 9.9999922405e-01, 9.6081930665e-01,
                                9.1239145833e-01, 8.6461399862e-01,
                                8.2026472880e-01, 7.7977528723e-01,
                                7.4289183729e-01, 7.0921394789e-01,
                                6.7835257224e-01, 6.4996700500e-01,
                                6.2376672434e-01 };
  std::vector<double> power_xml(power_read_xml,
    power_read_xml + sizeof(power_read_xml) / sizeof(double));
  input_file = "test/1D_perturbation_functions/1D_read_xml.prm";
  test_keff_problem(input_file, 0.982768);
  test_power_evolution(input_file, power_xml, 1e-6);

  //
  //-----------------------------------------------------------------//
  // TEST 2D_hex_hom
  input_file = "test/2D_hex_hom/2D_hex_zerocurrent.prm";
  test_keff_problem(input_file, 0.626177);

  input_file = "test/2D_hex_hom/2D_hex_vacuum.prm";
  test_keff_problem(input_file, 0.531227);

  input_file = "test/2D_hex_hom/2D_hex_zeroflux.prm";
  test_keff_problem(input_file, 0.516308);

  //
  //-----------------------------------------------------------------//
  // TEST 2D_pin_structured
  input_file = "test/2D_pin_structured/pin_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  // Vacuum boundaries, coarse: refinement 2 at degree 1. Came from the former
  // 2D_pin_save_load directory, which existed to exercise the mesh cache.
  input_file = "test/2D_pin_structured/pin_vacuum_fe1.prm";
  test_keff_problem(input_file, 0.330654);

  input_file = "test/2D_pin_structured/pin_zeroflux.prm";
  test_keff_problem(input_file, 0.143272);

  input_file = "test/2D_assembly_structured/assembly_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);
  out_file = "test/2D_assembly_structured/assembly_zerocurrent.out";
  std::vector<double> power2(
      { 1.000000e+00, 1.000000e+00, 1.000000e+00, 1.000000e+00, 1.000000e+00,
        1.000000e+00,
        1.000000e+00, 1.000000e+00, 1.000000e+00, 1.000000e+00,
        1.000000e+00,
        1.000000e+00, 1.000000e+00, 1.000000e+00, 1.000000e+00,
        1.000000e+00,
        1.000000e+00, 1.000000e+00, 1.000000e+00, 1.000000e+00,
        1.000000e+00,
        1.000000e+00, 1.000000e+00, 1.000000e+00, 1.000000e+00 });
  chek_output_vector(out_file, "Neutron Power", power2, 5);

  input_file = "test/2D_assembly_structured/assembly_vacuum.prm";
  test_keff_problem(input_file, 0.332682);

  //
  //-----------------------------------------------------------------//
  // TEST 2D_pin_unstructured
  input_file = "test/2D_pin_unstructured/pin_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/2D_pin_unstructured/pin_zeroflux.prm";
  test_keff_problem(input_file, 0.143272);

  input_file = "test/2D_pin_unstructured/pin_vacuum.prm";
  test_keff_problem(input_file, 0.332854);


  //
  //-----------------------------------------------------------------//
  // TEST 2D_assembly_unstructured
  input_file = "test/2D_assembly_unstructured/assembly_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/2D_assembly_unstructured/assembly_vacuum.prm";
  test_keff_problem(input_file, 0.332805);

  //
  //-----------------------------------------------------------------//
  // 3D HOLES
  input_file = "test/3D_holes/holes.prm";
  out_file = "test/3D_holes/holes.out";
  test_keff_problem(input_file, 0.225029);
  // FIXME
  /*
   std::vector<double> holes_power(
   { 9.263313e-01, 9.774135e-01, 9.922412e-01,
   7.589613e-01,
   1.377407e+00, 1.155487e+00, 8.344543e-01, 9.777047e-01 });
   std::vector<double> holes_plane1(
   { 9.263313e-01, 9.774135e-01 });
   std::vector<double> holes_plane2(
   { 9.922412e-01, 7.589613e-01, 1.377407e+00, 1.155487e+00 });
   std::vector<double> holes_plane3(
   { 8.344543e-01, 9.777047e-01 });
   //chek_output_vector(out_file, "Axial power distribution:", axial_power, 3, 1e-6);
   chek_output_vector(out_file, "Neutron Power", holes_power, 5, 1e-6);
   chek_output_vector(out_file, "Plane 1", holes_plane1, 2, 1e-6);
   chek_output_vector(out_file, "Plane 2", holes_plane2, 2, 1e-6);
   chek_output_vector(out_file, "Plane 3", holes_plane3, 1, 1e-6);
   */
  //
  //-----------------------------------------------------------------//
  // 3D_IAEA
  input_file = "test/3D_IAEA_test/IAEA_FE1.prm";
  test_keff_problem(input_file, 1.04493);

  //
  //-----------------------------------------------------------------//
  // 3D_Roseton
  // with .bar file
  input_file = "test/3D_roseton_test/roseton_FE1.prm";
  test_keff_problem(input_file, 0.801294);

  //
  //-----------------------------------------------------------------//
  // TEST 3D_pin_structured
  input_file = "test/3D_structured/pin2.prm";
  test_keff_problem(input_file, 0.147951);

  input_file = "test/3D_structured/pin_axialrefs.prm";
  test_keff_problem(input_file, 0.147951);

  // Its Z+ face is zero current. The Composed reader used to give every axis
  // the X pair of the geometry file, so this ran vacuum on all six faces and
  // gave 0.117764.
  input_file = "test/3D_structured/assembly.prm";
  test_keff_problem(input_file, 0.156412);

  //
  // --------------------------------------------------------------- //
  // FULL Matrix free tests
  input_file = "test/3D_Langenbuch/3D_Langenbuch_fe1_alpha.prm";
  test_keff_problem(input_file, 14.5996, 2e-4);
  input_file = "test/3D_Langenbuch/3D_Langenbuch_fe1_gamma.prm";
  test_keff_problem(input_file, 1.00031);

  //
  // --------------------------------------------------------------- //
  // ALPHA AND GAMMA MODES
  // --------------------------------------------------------------- //
  input_file = "test/2D_biblis_matrixfree/biblis_FE1_fullmatrixfree.prm";
  test_keff_problem(input_file, 1.021657);
  input_file = "test/2D_biblis_matrixfree/biblis_FE1_fullmatfree_zerocurrent.prm";
  test_keff_problem(input_file, 1.021684);

  // The two cases above are 2D and two-group, which for a long time was the
  // only shape full_matrixfree actually worked in. These three cover the rest:
  // three dimensions, more than two energy groups, and a Composed geometry,
  // which keys its cross sections by material id rather than by cell index.
  input_file = "test/3D_IAEA_test/IAEA_FE1_fullmatrixfree.prm";
  test_keff_problem(input_file, 1.044931);

  input_file = "test/1D_C5G7_3cells/1D_C5G7_static_fullmatrixfree.prm";
  test_keff_problem(input_file, 0.7046285);

  input_file = "test/2D_pin_structured/pin_zeroflux_fullmatrixfree.prm";
  test_keff_problem(input_file, 0.1432704);

  // Curved fuel boundary on the coarsest possible pin, where the fuel edge is a
  // four-sided polygon and curving it changes the cell shapes as much as it
  // ever will. The same case at mapping degree 1 gives 0.1145821, so this is a
  // thousand times the tolerance apart and fails loudly if the pin manifolds
  // stop reaching the mapping.
  input_file = "test/2D_pin_structured/pin_zeroflux_mapping2.prm";
  test_keff_problem(input_file, 0.1355410);

  // The one that actually reproduces the crash. On a mesh this size the cell
  // user index runs past the end of the material table, which the smaller
  // Composed cases above do not expose because there the two indexings agree.
  input_file = "test/2D_C5G7_matrixfree/c5g7_ref0_fullmatrixfree.prm";
  test_keff_problem(input_file, 1.185103, 1e-4);

  //
  // --------------------------------------------------------------- //
  // PARALLEL
  // --------------------------------------------------------------- //
  // Every parallel defect this code had survived because the suite only ever
  // ran on one process. These two run the real binary on two.
  // slepc_2g exercises the shell matrix sizing and the serial gather in
  // postprocess; bifpam exercises the projected eigenproblem and the
  // multilevel initialization.
  input_file = "test/2D_biblis_test/biblis_FE3.prm";
  test_keff_problem_mpi(input_file, 1.02518, 2);

  input_file = "test/2D_biblis_test/biblis_bipfam.prm";
  test_keff_problem_mpi(input_file, 1.02518, 2);

  // Gauss-Davidson used to return a plausible but wrong eigenvalue above one
  // process and then crash, because the flat work vector and the block vector
  // are laid out differently across processes.
  input_file = "test/2D_biblis_test/biblis_FE3_gd.prm";
  test_keff_problem(input_file, 1.025180);
  test_keff_problem_mpi(input_file, 1.025180, 2);

  // --------------------------------------------------------------- //
  //
  // --------------------------------------------------------------- //
  // NOISE
  // --------------------------------------------------------------- //

  //
  // --------------------------------------------------------------- //
  // 2D BIBLIS Noise
  // --------------------------------------------------------------- //
  input_file = "test/2D_biblis_noise/biblis_FE2.prm";
  test_noise_problem(input_file, 0.815881, 1e-4);

  // Same problem through the gs_gs preconditioner with algebraic multigrid on
  // the one-block solves. Neither path is exercised by any other case.
  input_file = "test/2D_biblis_noise/biblis_FE2_amg.prm";
  test_noise_problem(input_file, 0.815881, 1e-4);

  //
  // --------------------------------------------------------------- //
  // 3D IAEA Noise
  // --------------------------------------------------------------- //
  input_file = "test/3D_IAEA_noise/IAEA_FE1.prm";
  test_noise_problem(input_file, 3.22249);

  //
  // --------------------------------------------------------------- //
  // 2D Rectangular Borders Perturbation
  // --------------------------------------------------------------- //
  input_file = "test/2D_test_vibration/2D_test.prm";
  test_noise_problem(input_file, 0.372685);
  //test_noise_problem(input_file, 0.465861);

  input_file = "test/2D_test_vibration/2D_test_ref.prm";
  test_noise_problem(input_file, 0.389968);

  //
  // --------------------------------------------------------------- //
  // 2D Hexagonal Borders Perturbation
  // --------------------------------------------------------------- //
  input_file = "test/2D_test_vibration_hex/2D_test.prm";
  //test_noise_problem(input_file, 0.465927);
  test_noise_problem(input_file, 0.372745);

  //
  // --------------------------------------------------------------- //
  // 1D Noise with Zero Flux Boundary Conditions
  // --------------------------------------------------------------- //
  // One group, both faces zero flux, dSigma_r uniform: delta_phi = c phi with
  // c = -dSigma_r / (i w/v + nuSigma_f/k beta i w/(lambda + i w)), so the
  // l2 norm is |c| |phi| = 4095.69284 (k = 1.2398027, from an independent
  // FE solution of the same mesh). Zero current faces for the noise give 11369.3.
  input_file = "test/1D_noise_zero_flux/zero_flux_diffusion.prm";
  test_noise_problem(input_file, 4095.69284, 4.0957e-3);
  input_file = "test/1D_noise_zero_flux/zero_flux_sp1.prm";
  test_noise_problem(input_file, 4095.69284, 4.0957e-3);
  // Full SPN. The noise has the spatial mode of the static flux and is zero
  // on the zero flux faces; the l2 norms are closed forms over the nodes.
  // One group, Full SP1, faces 0 0. Zero current faces for the noise give 19276.5.
  input_file = "test/1D_noise_zero_flux/zero_flux_fsp1.prm";
  test_noise_problem(input_file, 7092.17914, 7.1e-3);
  // Two groups, Full SP3, faces 0 1. Zero current faces for the noise give 1736.35.
  input_file = "test/1D_noise_zero_flux/zero_flux_2g_fsp3.prm";
  test_noise_problem(input_file, 1438.17572, 1.4e-3);
  // 2D, two groups, Full SP3, faces 0 1 1 0. Zero current faces for the noise give 5225.01.
  input_file = "test/1D_noise_zero_flux/zero_flux_2d_2g_fsp3.prm";
  test_noise_problem(input_file, 5630.91674, 5.6e-3);

  //
  // --------------------------------------------------------------- //
  // Full SPN Noise, Borders Perturbation
  // --------------------------------------------------------------- //
  // Two groups in a homogeneous medium, two parallel perturbed planes with
  // different data. The l2 norms are closed forms over the nodes, with the mean
  // of both sides for the currents that jump at a plane. Full SP1 in a slab.
  // With the data of face perturbation 2, the material number, on both faces: 133.993.
  input_file = "test/noise_borders/1d_2g_fsp1.prm";
  test_noise_problem(input_file, 113.909076, 1.2e-2);
  // Full SP3 in a rectangle, planes normal to y. The same mistake gives 598.43.
  input_file = "test/noise_borders/2d_2g_fsp3.prm";
  test_noise_problem(input_file, 677.70595, 0.2);
  // Full SP1 in hexagons. There is no closed form: the value is the program's
  // own. The noise approaches that of the SPN solver with N_SPN = 1 when the
  // mesh is refined. The same mistake gives 40.94.
  input_file = "test/2D_test_vibration_hex/2D_test_fsp1.prm";
  test_noise_problem(input_file, 0.509088, 5e-5);

  //
  // --------------------------------------------------------------- //
  // 1D SPN Noise
  // --------------------------------------------------------------- //
  // One group. Every Gauss-Seidel preconditioner is ill-posed here, because the
  // real diagonal block it inverts is the critical operator itself, so the
  // input asks for block_jacobi, which the solver would fall back to anyway.
  // This case was commented out as "Not converged".
  input_file = "test/1D_noise_SPN_1g/1D_noise_diffusion.prm";
  test_noise_problem(input_file, 26.095462);
  input_file = "test/1D_noise_SPN_1g/1D_noise_sp1.prm";
  test_noise_problem(input_file, 26.095597);
  input_file = "test/1D_noise_SPN_1g/1D_noise_fsp1.prm";
  test_noise_problem(input_file, 28.2524);

  // SP1 with Albedo boundary conditions. Albedo_Factors holds one value per
  // set (face code n reads set n - 3), as in the static SPN problem. Faces 3 3
  // with the sets 1.0 0.25 read 1.0, the vacuum term, in both groups, so the
  // noise equals the one with faces 2 2.
  input_file = "test/1D_noise_SPN_albedo/1D_noise_sp1_vacuum.prm";
  test_noise_problem(input_file, 0.3437209558, 1e-8);
  input_file = "test/1D_noise_SPN_albedo/1D_noise_sp1_albedo.prm";
  test_noise_problem(input_file, 0.3437209558, 1e-8);
  // Faces 3 4 read the sets 0.5 and 0.25
  input_file = "test/1D_noise_SPN_albedo/1D_noise_sp1_albedo_sets.prm";
  test_noise_problem(input_file, 0.3276051877, 1e-8);
  // The same with the full_allocated noise operator; a -matrixfree_type_A
  // given on the command line is restored after
  std::string matrixfree_type_A = "";
  get_string_from_options("-matrixfree_type_A", matrixfree_type_A);
  PetscErrorCode ierr = PetscOptionsSetValue(NULL, "-matrixfree_type_A",
    "full_allocated");
  AssertRelease(ierr == 0, "Error setting -matrixfree_type_A");
  input_file = "test/1D_noise_SPN_albedo/1D_noise_sp1_albedo.prm";
  test_noise_problem(input_file, 0.3437209558, 1e-8);
  input_file = "test/1D_noise_SPN_albedo/1D_noise_sp1_albedo_sets.prm";
  test_noise_problem(input_file, 0.3276051877, 1e-8);
  if (matrixfree_type_A.empty())
    ierr = PetscOptionsClearValue(NULL, "-matrixfree_type_A");
  else
    ierr = PetscOptionsSetValue(NULL, "-matrixfree_type_A",
      matrixfree_type_A.c_str());
  AssertRelease(ierr == 0, "Error restoring -matrixfree_type_A");

  input_file = "test/1D_noise_SPN/1D_noise_diffusion.prm";
  test_noise_problem(input_file, 0.343722);
  // 0.343260 with every storage on deal.II 9.7.1 and with full_allocated on
  // 9.8. The value used to be 0.342197, recorded on 9.8 from a static SP3 solve
  // 2.8 pcm off (see TransportMatrixSPN::reinit). Before that the matrix-free
  // noise operator gave 0.338155: it added the Marshak boundary term twice to
  // the diagonal blocks and left it out of the coupling between moments. The
  // absolute tolerance of 1e-2 hid that.
  input_file = "test/1D_noise_SPN/1D_noise_sp3.prm";
  test_noise_problem(input_file, 0.34326040336, 1e-5);
  input_file = "test/1D_noise_SPN/1D_noise_fsp3.prm";
  test_noise_problem(input_file, 0.349394);

  // Reduced-basis noise model over frequency, greedy at 6 snapshot
  // frequencies: max relative L2 error 2.67e-4 over 20 test frequencies
  input_file = "test/1D_rom_noise/1D_rom_noise.prm";
  test_rom_noise(input_file, 5e-4);
  // The same over SP3: max relative L2 error 1.62e-4
  input_file = "test/1D_rom_noise/1D_rom_noise_sp3.prm";
  test_rom_noise(input_file, 5e-4);
  // The same model parametrised by the fuel assembly the perturbation sits
  // in, on a slab of eight fuel assemblies two cells each, with training
  // assemblies from a Latin hypercube and from the residual greedy: the
  // assembly sources add up to the whole source to 2.7e-16, and with every
  // assembly trained the model is exact (max relative L2 error 6.9e-13)
  input_file = "test/1D_rom_noise_location/slab_location.prm";
  test_rom_noise(input_file, 1e-10);
  // Over the assembly and the frequency, the same two rules, the greedy adding
  // two assemblies per step and the models measured at a sample of five
  // assemblies: every assembly at four training frequencies, max relative L2
  // error 6.6e-7 over 9 test frequencies
  input_file = "test/1D_rom_noise_location/slab_joint.prm";
  test_rom_noise(input_file, 2e-6);
  // Over the frequency with the source restricted to one assembly, six
  // precursor families: max relative L2 error 9.5e-6
  input_file = "test/1D_rom_noise_location/slab_frequency.prm";
  test_rom_noise(input_file, 3e-5);
  // Locations on a Composed geometry, where a location is a pin: a 3x3
  // lattice of C5G7 pins whose .dxs perturbs the seven fuel pins and not the
  // two guide tubes. Sources add up to 8.2e-16; with all seven trained the
  // model is exact (max relative L2 error 6.1e-11)
  input_file = "test/2D_rom_noise_pins/pins_location.prm";
  test_rom_noise(input_file, 1e-9);

  //
  // --------------------------------------------------------------- //
  // Noise per cell: delta_phi averaged over all the active cells of
  // each cell of the input. In a homogeneous reactor perturbed
  // uniformly, delta_phi_g = rho_g phi_g in every cell.
  // --------------------------------------------------------------- //
  // 1D, 1 group, zero current, with and without refinement:
  // rho = -dSigma_r / (i w/v + nuSigma_f/k beta i w/(lambda + i w))
  std::vector<std::complex<double> > rho_1d = { { -7.29912767, 1.69675379 } };
  input_file = "test/1D_noise_assembly_average/1D_noise_ref0.prm";
  test_noise_per_cell<1, 2>(input_file, rho_1d);
  input_file = "test/1D_noise_assembly_average/1D_noise_ref1.prm";
  test_noise_per_cell<1, 2>(input_file, rho_1d);

  // 2D, 2 groups with the same diffusion coefficient, vacuum: one
  // hexagon made of three quadrilaterals of different areas. rho_g solves
  // the 2 x 2 group problem at the discrete buckling of this mesh,
  // mu = 0.0244487 /cm (k = 0.5665886), assembled with QGauss(FE_Degree + 1):
  // another quadrature changes it.
  std::vector<std::complex<double> > rho_hex = { { -1.22334901, 0.0610335483 },
                                                  { -1.23290631, 0.0613706681 } };
  input_file = "test/2D_hex_noise_assembly_average/2D_hex_noise.prm";
  test_noise_per_cell<2, 1>(input_file, rho_hex);

  //
  // --------------------------------------------------------------- //
  //  TEST MESHES
  // Test rectangular mesh + distributed + Rods:

  double power_double[] =
                            { 9.999999e-01, 1.166752, 1.14599 };
  std::vector<double> power_rect(power_double,
    power_double + sizeof(power_double) / sizeof(double));

  input_file = "test/rectangular/rectangular_mov.prm";
  test_keff_problem(input_file, 0.978199);
  test_power_evolution(input_file, power_rect, 1e-4);

  // Test hexagonal mesh + distributed + Rods:"
  double power_double_hex_ds[] =
                                   { 1.00, 2.20851 };
  std::vector<double> power_double_hex_d(power_double_hex_ds,
    power_double_hex_ds + sizeof(power_double_hex_ds) / sizeof(double));

  input_file = "test/3D_roseton/roseton_ds.prm";
  test_keff_problem(input_file, 0.801286);
  test_power_evolution(input_file, power_double_hex_d, 1e-4);

  //-------------------------------------------------------------------//
  // Test Type of Perturbations:

  // TEST 3D Langenbuch
  // Test Langenbuch reactor with Rods:"
  std::vector<double> power_one(2, 1.0);
  input_file = "test/3D_Langenbuch/3D_Langenbuch_ds.prm";
  test_keff_problem(input_file, 1.00023);
  test_power_evolution(input_file, power_one, 1e-4);
  power_one.resize(9, 1.0);
  input_file = "test/3D_Langenbuch/3D_Langenbuch_ds_rods.prm";
  test_power_evolution(input_file, power_one, 1e-4);
  double power_langenbuch[] =
                                { 1, 1.06485, 1.15686 };
  std::vector<double> power_langen(power_langenbuch,
    power_langenbuch + sizeof(power_langenbuch) / sizeof(double));

  input_file = "test/3D_Langenbuch/3D_Langenbuch_ds_rods_mov.prm";
  test_power_evolution(input_file, power_langen, 1e-4);

  // Same transient with Backward-Euler on the precursors. At this coarse step
  // (1 s) the two precursor treatments differ by about 1%, which is the point.
  double power_langenbuch_be[] =
                                   { 1, 1.06134, 1.14746 };
  std::vector<double> power_langen_be(power_langenbuch_be,
    power_langenbuch_be + sizeof(power_langenbuch_be) / sizeof(double));
  input_file = "test/3D_Langenbuch/3D_Langenbuch_ds_rods_mov_be.prm";
  test_power_evolution(input_file, power_langen_be, 1e-4);

  // Same transient again through the Broyden secant update on a diagonal base
  // preconditioner. A preconditioner cannot change the answer, so this reuses
  // the reference above; it is here because nothing else exercises either the
  // Broyden path or Initial_Time_Preconditioner.
  input_file = "test/3D_Langenbuch/3D_Langenbuch_ds_rods_mov_bb.prm";
  test_power_evolution(input_file, power_langen, 1e-4);
  // SPN transient with the full_matrixfree time operator and the diagonal
  // preconditioner: its inverse diagonal is that of the non_diagonal time
  // operator, every time step converges, and the last power is that of the
  // default time operator and preconditioner. Options given on the command
  // line are restored after.
  input_file = "test/1D_time_spn_matrixfree/1D_time_sp3.prm";
  {
    std::cout << "Trans ... " << input_file << " " << std::flush;
    // Inverse diagonals with zero-current faces (no boundary terms)
    double max_diff = 0.0;
    {
      ParameterHandler prm;
      prm_declare_entries(prm);
      prm.parse_input(input_file);
      StaticSPN<1, 2> static_prob(prm, input_file, false, true);
      std::string time_scheme = prm.get("Distributed_Time_Scheme");
      lower_case(time_scheme);
      const std::vector<unsigned int> zero_current(2, 1);
      const MatrixFreeType types[2] = { non_diagonal, full_matrixfree };
      PETScWrappers::MPI::BlockVector inv_diagonal[2];
      for (unsigned int t = 0; t < 2; ++t)
      {
        SystemMatrixTimeSPN<1, 2> T(PETSC_COMM_WORLD, static_prob.dof_handler,
          static_prob.constraints);
        T.reinit(static_prob.materials, static_prob.n_moments, zero_current,
          static_prob.albedo_factors, prm.get_double("Time_Delta"), time_scheme,
          types[t], static_prob.listen_to_material_id);
        T.get_inv_diagonal(inv_diagonal[t]);
        T.clear();
      }
      for (unsigned int b = 0; b < inv_diagonal[0].n_blocks(); ++b)
        for (unsigned int i = 0; i < inv_diagonal[0].block(b).size(); ++i)
        {
          const double diff = std::abs(
            inv_diagonal[1].block(b)(i) / inv_diagonal[0].block(b)(i) - 1.0);
          if (not (diff <= max_diff)) // a NaN is kept
            max_diff = diff;
        }
    }

    const unsigned int n_options = 4;
    const std::string options[n_options] = { "-matrixfree_type_time",
      "-init_prec", "-tol_ksp", "-print_timefile" };
    const std::string values[2][n_options] = {
      { "non_diagonal", "gs-cgilu", "1e-12", "false" },
      { "full_matrixfree", "diagonal", "1e-12", "false" } };
    std::vector<std::string> given(n_options, "");
    for (unsigned int i = 0; i < n_options; ++i)
      get_string_from_options(options[i], given[i]);

    PetscErrorCode ierr;
    double last_power[2];
    double max_its = 0.0;
    for (unsigned int run = 0; run < 2; ++run)
    {
      for (unsigned int i = 0; i < n_options; ++i)
      {
        ierr = PetscOptionsSetValue(NULL, options[i].c_str(),
          values[run][i].c_str());
        AssertRelease(ierr == 0, "Error setting " + options[i]);
      }
      ParameterHandler prm;
      prm_declare_entries(prm);
      prm.parse_input(input_file);
      StaticSPN<1, 2> static_prob(prm, input_file, false, true);
      TimeNeutronSPN<1, 2> time_pro(prm, static_prob, false, true);
      last_power[run] = time_pro.power_vector.back();
      if (run == 1)
        for (unsigned int s = 0; s < time_pro.solver_its.size(); ++s)
          if (time_pro.solver_its[s] > max_its)
            max_its = time_pro.solver_its[s];
    }

    for (unsigned int i = 0; i < n_options; ++i)
    {
      if (given[i].empty())
        ierr = PetscOptionsClearValue(NULL, options[i].c_str());
      else
        ierr = PetscOptionsSetValue(NULL, options[i].c_str(),
          given[i].c_str());
      AssertRelease(ierr == 0, "Error restoring " + options[i]);
    }

    AssertRelease(max_diff < 1e-10,
      "  Error solving test " + input_file + '\n'
      + "  Inverse diagonals of full_matrixfree and non_diagonal differ by "
      + num_to_str(max_diff) + '.');
    // The KSP of a time step stops at 400 iterations
    AssertRelease(max_its < 400 and is_similar(last_power[1], last_power[0],
      1e-8), "  Error solving test " + input_file + '\n'
        + "  Last power with full_matrixfree and diagonal: "
        + num_to_str(last_power[1]) + " and it should be "
        + num_to_str(last_power[0])
        + ". Largest number of iterations: " + num_to_str(max_its) + '.');
    std::cout << " Passed!" << std::endl;
  }

  // SPN transient with the time preconditioners given as input entries. With
  // Initial_Time_Preconditioner = diagonal and the full_matrixfree time
  // operator the powers equal those with -init_prec diagonal. With a negative
  // -t_end (no time step) the entries set type_preconditioner and
  // initial_preconditioner, and -type_prec and -init_prec override them.
  // Options given on the command line are restored after. The input file is
  // 1D_time_sp3.prm with its own Output_Filename, so that the outputs of the
  // test above stay its own.
  input_file = "test/1D_time_spn_matrixfree/1D_time_sp3_entries.prm";
  {
    std::cout << "Trans SPN ... " << input_file << " " << std::flush;
    const unsigned int n_options = 6;
    const std::string options[n_options] = { "-matrixfree_type_time",
      "-tol_ksp", "-print_timefile", "-init_prec", "-type_prec", "-t_end" };
    // An empty value clears the option
    const std::string values[4][n_options] = {
      { "full_matrixfree", "1e-12", "false", "", "", "" },
      { "full_matrixfree", "1e-12", "false", "diagonal", "", "" },
      { "full_matrixfree", "1e-12", "false", "", "", "-1e-6" },
      { "full_matrixfree", "1e-12", "false", "gs-ilu", "fixed", "-1e-6" } };
    // Type_Time_Preconditioner and Initial_Time_Preconditioner of each run
    // ("" keeps the default of the entry)
    const std::string entries[4][2] = { { "", "diagonal" }, { "", "" },
      { "bad-broyden", "diagonal" }, { "bad-broyden", "diagonal" } };
    std::vector<std::string> given(n_options, "");
    for (unsigned int i = 0; i < n_options; ++i)
      get_string_from_options(options[i], given[i]);

    PetscErrorCode ierr;
    std::vector<double> power[2];
    std::string type_prec[2], init_prec[2];
    for (unsigned int run = 0; run < 4; ++run)
    {
      for (unsigned int i = 0; i < n_options; ++i)
      {
        if (values[run][i].empty())
          ierr = PetscOptionsClearValue(NULL, options[i].c_str());
        else
          ierr = PetscOptionsSetValue(NULL, options[i].c_str(),
            values[run][i].c_str());
        AssertRelease(ierr == 0, "Error setting " + options[i]);
      }
      ParameterHandler prm;
      prm_declare_entries(prm);
      prm.parse_input(input_file);
      if (not entries[run][0].empty())
        prm.set("Type_Time_Preconditioner", entries[run][0]);
      if (not entries[run][1].empty())
        prm.set("Initial_Time_Preconditioner", entries[run][1]);
      StaticSPN<1, 2> static_prob(prm, input_file, false, true);
      TimeNeutronSPN<1, 2> time_pro(prm, static_prob, false, true);
      if (run < 2)
        power[run] = time_pro.power_vector;
      else
      {
        type_prec[run - 2] = time_pro.type_preconditioner;
        init_prec[run - 2] = time_pro.initial_preconditioner;
      }
    }

    for (unsigned int i = 0; i < n_options; ++i)
    {
      if (given[i].empty())
        ierr = PetscOptionsClearValue(NULL, options[i].c_str());
      else
        ierr = PetscOptionsSetValue(NULL, options[i].c_str(),
          given[i].c_str());
      AssertRelease(ierr == 0, "Error restoring " + options[i]);
    }

    const unsigned int n_steps[2] = { static_cast<unsigned int>(
      power[0].size()), static_cast<unsigned int>(power[1].size()) };
    double max_diff = 0.0;
    for (unsigned int s = 0; s < n_steps[0] and s < n_steps[1]; ++s)
    {
      const double diff = std::abs(power[0][s] / power[1][s] - 1.0);
      if (not (diff <= max_diff)) // a NaN is kept
        max_diff = diff;
    }
    AssertRelease(n_steps[0] == n_steps[1] and max_diff < 1e-12,
      "  Error solving test " + input_file + '\n'
      + "  Powers with Initial_Time_Preconditioner = diagonal ("
      + num_to_str(n_steps[0]) + " steps) differ from those with"
      + " -init_prec diagonal (" + num_to_str(n_steps[1])
      + " steps) by " + num_to_str(max_diff) + '.');
    AssertRelease(type_prec[0] == "bad-broyden"
                  and init_prec[0] == "diagonal"
                  and type_prec[1] == "fixed" and init_prec[1] == "gs-ilu",
      "  Error solving test " + input_file + '\n'
      + "  Preconditioners from the entries: " + type_prec[0] + " and "
      + init_prec[0] + " and they should be bad-broyden and diagonal;"
      + " with -type_prec fixed -init_prec gs-ilu: " + type_prec[1]
      + " and " + init_prec[1] + '.');
    std::cout << " Passed!" << std::endl;
  }

  //TODO IMPLEMENT IT
  // "Test Langenbuch reactor with Out-Of-Phase (sigma_f):"
  /*
   double power_langenbuch_oop[] =
   { 1, 1.06485, 1.02644 };
   std::vector<double> power_langen_oop(power_langenbuch_oop,
   power_langenbuch_oop
   + sizeof(power_langenbuch_oop) / sizeof(double));
   input_file = "test/3D_Langenbuch/3D_Langenbuch_ds_oop.prm";
   test_power_evolution(input_file, power_langen_oop, 1e-4);
   */

  /*//TODO IMPLEMENT IT
  // Test Langenbuch reactor Single material (All xsecs)
  double power_langenbuch_all[] =
                                    { 1, 0.862199 };
  std::vector<double> power_langen_all(power_langenbuch_all,
    power_langenbuch_all
    + sizeof(power_langenbuch_all) / sizeof(double));

  input_file = "test/3D_Langenbuch/3D_Langenbuch_ds_all.prm";
  test_power_evolution(input_file, power_langen_all, 1e-4);
   */
  /* FIXME FIX it!!!!
  // Test CROCUS - Mechanical vibration: << std::endl;
  double power_crocus[] =
                            { 1, 0.988385 };
  std::vector<double> power_crocus_v(power_crocus,
    power_crocus + sizeof(power_crocus) / sizeof(double));

  input_file = "test/2D_CROCUS/crocus_ds.prm";
  test_power_evolution(input_file, power_crocus_v, 1e-4);
  */
  //
  // --------------------------------------------------------------- //
  // TEST REINIT
  double power_langenbuch_reinit[] =
                                       { 1, 1.06485, 1.15686 };
  std::vector<double> power_langen_reinit(power_langenbuch_reinit,
    power_langenbuch_reinit + sizeof(power_langenbuch_reinit) / sizeof(double));

  input_file = "test/3D_Langenbuch/3D_Langenbuch_ds_reinit.prm";
  test_power_evolution(input_file, power_langen_reinit, 1e-4);

  double power_langenbuch_load[] =
                                     { 1.25088, 1.37291 };
  std::vector<double> power_langen_load(power_langenbuch_load,
    power_langenbuch_load + sizeof(power_langenbuch_load) / sizeof(double));

  input_file = "test/3D_Langenbuch/3D_Langenbuch_ds_reinit_load.prm";
  test_power_evolution(input_file, power_langen_load, 1e-4);

  // Test Read_XS_File with a table of the static cross sections (2 groups)
  std::vector<double> power_read_xs_static(11, 1.0);
  input_file = "test/1D_read_xs_file/1D_read_xs_file.prm";
  test_power_evolution(input_file, power_read_xs_static, 1e-6);

  // Read_XS_File with the material change of the Step_Change_Material test
  // below as table rows: material 1 at t = 0, material 2 from t = 0.001 to
  // the last step at t = 0.1. The power is the same two-group point
  // kinetics value (0.853414367244 after the last step)
  std::vector<double> power_read_xs_step(1, 8.5341436724e-01);
  input_file = "test/1D_read_xs_file/step.prm";
  test_power_evolution(input_file, power_read_xs_step, 1e-9);

  // Read_XS_File with a linear ramp of the group-2 absorption, rows every
  // 0.02 s (steps in the middle of the intervals, the last step on the last
  // table time) and a row at every step: both give the same power
  std::vector<double> power_read_xs_ramp(1, 3.7673794289e-01);
  input_file = "test/1D_read_xs_file/ramp_sparse.prm";
  test_power_evolution(input_file, power_read_xs_ramp, 1e-9);
  input_file = "test/1D_read_xs_file/ramp_dense.prm";
  test_power_evolution(input_file, power_read_xs_ramp, 1e-9);

  // Test Step_Change_Material: steps 2 and later use the time operators of
  // step 1. One material and zero-current faces keep the flux flat, so the
  // power is that of the two-group point kinetics of the implicit-exponential
  // scheme (0.853414367244 after the last step).
  std::vector<double> power_step_change(1, 8.5341436725e-01);
  input_file = "test/1D_time_step_change/1D_time_step.prm";
  test_power_evolution(input_file, power_step_change, 1e-6);

  //
  // --------------------------------------------------------------- //
  // TEST POWER PER ASSEMBLY OF THE LAST TIME STEP
  // One material and a uniform perturbation keep the static shape, so after
  // the last step the power of each cell is the cell volume times the static
  // power density. Diffusion (stationary), and in 3D with the flux weighting
  // method with a change of the thermal absorption.
  input_file = "test/1D_time_power_assembly/1D_diffusion.prm";
  test_time_power_per_assembly<1, 2>(input_file, 25.0);
  input_file = "test/3D_time_power_assembly/3D_diffusion_fluxwei.prm";
  test_time_power_per_assembly<3, 1>(input_file, 10000.0);

  //
  // --------------------------------------------------------------- //
  // TEST 1D_C5G7 7 ENERGY GROUPS
  // 7 energy group tests. Distributed TS. 1D_C5G7 Benchmark (3 cells)

  // All precursor data are constant and they are in .xsec
  double power_7_groups_S[] =
                                { 1.0000000, 1.0000000, 1.0000000, 1.0000000, 1.0000000,
                                  1.0000000,
                                  1.0000000, 1.0000000, 1.0000000, 1.0000000,
                                  1.0000000 };
  std::vector<double> power_7_groups_s(power_7_groups_S,
    power_7_groups_S + sizeof(power_7_groups_S) / sizeof(double));

  // 7-group 1D cases: the three time schemes driven by the Ramp perturbation.
  // Implicit-Exponential scheme with delayed spectra that depend on the
  // precursor family and no perturbation: the power stays 1 with every time
  // operator. A -matrixfree_type_time given on the command line is restored
  // after.
  input_file = "test/1D_time_delayed_spectrum/1D_C5G7_ix.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-8);
  {
    std::string matrixfree_type_time = "";
    get_string_from_options("-matrixfree_type_time", matrixfree_type_time);
    PetscErrorCode ierr = PetscOptionsSetValue(NULL, "-matrixfree_type_time",
      "full_allocated");
    AssertRelease(ierr == 0, "Error setting -matrixfree_type_time");
    // The same input file
    test_power_evolution(input_file, power_7_groups_s, 1e-8);
    ierr = PetscOptionsSetValue(NULL, "-matrixfree_type_time",
      "full_matrixfree");
    AssertRelease(ierr == 0, "Error setting -matrixfree_type_time");
    input_file = "test/1D_time_delayed_spectrum/1D_C5G7_ix_full_matrixfree.prm";
    test_power_evolution(input_file, power_7_groups_s, 1e-8);
    if (matrixfree_type_time.empty())
      ierr = PetscOptionsClearValue(NULL, "-matrixfree_type_time");
    else
      ierr = PetscOptionsSetValue(NULL, "-matrixfree_type_time",
        matrixfree_type_time.c_str());
    AssertRelease(ierr == 0, "Error restoring -matrixfree_type_time");
  }

  //  Static cases:
  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_xsec_static_ix.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-4);

  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_xsec_static_six.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-4);

  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_xsec_static_sil.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-4);

  // Dynamic cases:

  double power_7_groups_d[] =
                                { 1.0000000002, 1.0138348297, 1.0287905141e+00,
                                  1.0442883214,
                                  1.0603234562, 1.0769205086, 1.0941071617,
                                  1.1119130335,
                                  1.1303697698, 1.1495112109, 1.1693735859 };
  std::vector<double> power_7_groups(power_7_groups_d,
    power_7_groups_d + sizeof(power_7_groups_d) / sizeof(double));

  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_xsec_din_ix.prm";
  test_power_evolution(input_file, power_7_groups, 1e-8);

  // The only SPN transient in the suite: seven groups, SP3, with the Broyden
  // preconditioner the SPN solver used to discard. The precursors used to be
  // updated with the flux of the previous step, which left the last power at
  // 1.16864.
  double power_7_groups_Sp3[] =
                                  { 0.99999999771, 1.0138234914, 1.0287774597,
                                    1.0442744809,
                                    1.0603088570, 1.0769051062, 1.0940909027,
                                    1.1118958597,
                                    1.1303516180, 1.1494920134, 1.1693532674 };
  std::vector<double> power_7_groups_sp3(power_7_groups_Sp3,
    power_7_groups_Sp3 + sizeof(power_7_groups_Sp3) / sizeof(double));
  input_file = "test/1D_C5G7_3cells/1D_C5G7_sp3_broyden.prm";
  test_power_evolution(input_file, power_7_groups_sp3, 1e-6);

  double power_7_groups_Six[] =
                                  { 1.0000000005, 1.0137762653, 1.0286647111,
                                    1.0440912562,
                                    1.0600511877, 1.0765688164, 1.0936714975,
                                    1.1113884904,
                                    1.1297510494, 1.1487925888, 1.1685488691 };
  std::vector<double> power_7_groups_six(power_7_groups_Six,
    power_7_groups_Six + sizeof(power_7_groups_Six) / sizeof(double));

  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_xsec_din_six.prm";
  test_power_evolution(input_file, power_7_groups_six, 1e-8);

  double power_7_groups_Sil[] =
                                  { 1.0000000005, 1.0137762654, 1.0286642713,
                                    1.0440898816,
                                    1.0600483613, 1.0765640017, 1.0936641359,
                                    1.1113779978,
                                    1.1297368142, 1.1487739687, 1.1685251872 };
  std::vector<double> power_7_groups_sil(power_7_groups_Sil,
    power_7_groups_Sil + sizeof(power_7_groups_Sil) / sizeof(double));

  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_xsec_din_sil.prm";
  test_power_evolution(input_file, power_7_groups_sil, 1e-8);

  // ---------------------------------------------------------------------//
  // All precursor data are constant and they are in .prec
  // Static cases:
  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_prec_static_ix.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-4);

  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_prec_static_six.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-4);

  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_prec_static_sil.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-4);

  // Dynamic cases:
  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_prec_din_ix.prm";
  test_power_evolution(input_file, power_7_groups, 1e-8);

  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_prec_din_six.prm";
  test_power_evolution(input_file, power_7_groups_six, 1e-8);

  input_file = "test/1D_C5G7_3cells/1D_C5G7_all_cte_prec_din_sil.prm";
  test_power_evolution(input_file, power_7_groups_sil, 1e-8);

  // ---------------------------------------------------------------------//

  // "All precursor data are constant and they are in .prec"
  // Static cases

  input_file = "test/1D_C5G7_3cells/1D_C5G7_lambda_cte_prec_static_six.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-4);

  input_file = "test/1D_C5G7_3cells/1D_C5G7_lambda_cte_prec_static_sil.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-4);

  // Dynamic cases:
  double power_7_groups_Six_lc[] =
                                     { 1.0000000006, 1.0324616869, 1.0703276409,
                                       1.1115297783,
                                       1.1562287762, 1.2048465741, 1.2579011496,
                                       1.3160073514,
                                       1.3798977852, 1.4504517870, 1.5287335746 };
  std::vector<double> power_7_groups_six_lc(power_7_groups_Six_lc,
    power_7_groups_Six_lc
    + sizeof(power_7_groups_Six_lc) / sizeof(double));

  input_file = "test/1D_C5G7_3cells/1D_C5G7_lambda_cte_prec_din_six.prm";
  test_power_evolution(input_file, power_7_groups_six_lc, 1e-8);

  double power_7_groups_Sil_lc[] =
                                     { 1.0000000006, 1.0324616869, 1.0703264191,
                                       1.1115257135,
                                       1.1562199633, 1.2048307899, 1.2578757852,
                                       1.3159693200,
                                       1.3798434057, 1.4503766373, 1.5286322907 };
  std::vector<double> power_7_groups_sil_lc(power_7_groups_Sil_lc,
    power_7_groups_Sil_lc
    + sizeof(power_7_groups_Sil_lc) / sizeof(double));

  input_file = "test/1D_C5G7_3cells/1D_C5G7_lambda_cte_prec_din_sil.prm";
  test_power_evolution(input_file, power_7_groups_sil_lc, 1e-8);

  double power_7_groups_Fi_lc[] =
                                    { 1.0000000006, 1.0326097328, 1.0706703798,
                                      1.1120983123,
                                      1.1570566742, 1.2059735264, 1.2593748343,
                                      1.3178854675,
                                      1.3822506645, 1.4533658287, 1.5323158197 };
  std::vector<double> power_7_groups_fi_lc(power_7_groups_Fi_lc,
    power_7_groups_Fi_lc
    + sizeof(power_7_groups_Fi_lc) / sizeof(double));

  // ---------------------------------------------------------------------//
  // "All precursor data change with the material
  // Static cases:
  input_file = "test/1D_C5G7_3cells/1D_C5G7_static_sil.prm";
  test_power_evolution(input_file, power_7_groups_s, 1e-4);

  // Dynamic cases:
  double power_7_groups_Sil_nc[] =
                                     { 1.0000000004, 1.0324616866, 1.0703249149,
                                       1.1115206784,
                                       1.1562089786, 1.2048109939, 1.2578437785,
                                       1.3159210390,
                                       1.3797739639, 1.4502801178, 1.5285014788 };
  std::vector<double> power_7_groups_sil_nc(power_7_groups_Sil_nc,
    power_7_groups_Sil_nc
    + sizeof(power_7_groups_Sil_nc) / sizeof(double));

  input_file = "test/1D_C5G7_3cells/1D_C5G7_din_sil.prm";
  test_power_evolution(input_file, power_7_groups_sil_nc, 1e-8);

  double power_7_groups_Fi_nc[] =
                                    { 1.0000000001, 1.0326082639, 1.0706654713,
                                      1.1120876210,
                                      1.1570374359, 1.2059424682, 1.2593280577,
                                      1.3178183043,
                                      1.3821574851, 1.4532397975, 1.5321485764 };
  std::vector<double> power_7_groups_fi_nc(power_7_groups_Fi_nc,
    power_7_groups_Fi_nc + sizeof(power_7_groups_Fi_nc) / sizeof(double));

  //
  // --------------------------------------------------------------- //
  // ROM, end to end
  // --------------------------------------------------------------- //
  // Until now the suite only exercised the basis construction of rom_utils.cc;
  // nothing ran a reduced model and looked at its answer. ROMStatic solves
  // N_Test randomly perturbed configurations with both the reduced and the full
  // model, so these check the reduction itself: group-wise bases reproduce the
  // full order solve to machine precision on this reactor, which makes the
  // tolerances below a real assertion rather than a recorded number.
  // Every LUPOD_Type is covered here, all of them group-wise. The two
  // collocation techniques are refused with ROM_Group_Wise = Monolithic, whose
  // point selection cannot match the shape the reduced operator is assembled
  // in; monolithic POD is fine and simply keeps N_Snapshots modes in total
  // rather than that many per block.
  input_file = "test/1D_hom_ROM_static/1D_hom_POD_groupwise.prm";
  test_rom_static(input_file, 1e-6, 1e-9);
  input_file = "test/1D_hom_ROM_static/1D_hom_LUPODext_groupwise.prm";
  test_rom_static(input_file, 1e-6, 1e-9);
  input_file = "test/1D_hom_ROM_static/1D_hom_SOPT_groupwise.prm";
  test_rom_static(input_file, 1e-6, 1e-9);
  input_file = "test/1D_hom_ROM_static/1D_hom_random_groupwise.prm";
  test_rom_static(input_file, 1e-6, 1e-9);
  input_file = "test/1D_hom_ROM_static/1D_hom_FEM1_groupwise.prm";
  test_rom_static(input_file, 1e-6, 1e-9);

  // LUPOD is a collocation method: it builds its basis from a handful of
  // selected points rather than the whole snapshot, so unlike the others it is
  // not expected to reproduce the full order solve to machine precision. It
  // lands at 1.26 pcm and 0.014% here. This one used to crash outright.
  input_file = "test/1D_hom_ROM_static/1D_hom_LUPOD_groupwise.prm";
  test_rom_static(input_file, 5.0, 1e-1);

  // A second reactor, two groups and FE degree 3.
  input_file = "test/1D_hom_slab_2g_2cm/1D_hom_ROM.prm";
  test_rom_static(input_file, 1e-2, 1e-2);

  // The reduced-order transient, monolithic POD from two static snapshots at
  // t = 0 and t = 1 s. Against the full order transient of the same input
  // (dt = 0.0025) it is 0.04% low at t = 0.5 s and 0.11% low at t = 1 s
  // (1.05714 against 1.05830); with 5 snapshots it is within 0.04% at both.
  //
  // It used to settle 3% low (1.0260) whatever N_Snapshots was: the static_time
  // snapshots set the state with apply_function_to_perturb(), which ignores
  // Rods, so every snapshot was the unperturbed core and the basis had one mode.
  // The monolithic projection also lost its velocity matrix in the time POD
  // rewrite, which made the reduced system singular. Both are fixed; this
  // reference is the trajectory after the fix.
  //
  // The run must not depend on what ran before it in the same process:
  // ROMKinetics::delta_t is initialised before run() reads it. It was not, and
  // through -t the trajectory used to drift from the standalone one by up to
  // 1.3e-4. 1e-6 catches that and leaves room for the snapshots, static solves
  // converged to their eigenvalue tolerance: deal.II 9.8 / PETSc 3.15 and
  // Ubuntu 26.04 differ by 5.6e-8.
  double power_rom[] =
                         {
                           1.0000000000e+00, 1.0004043800e+00, 1.0008585239e+00,
                           1.0013205628e+00, 1.0017857208e+00, 1.0022534646e+00,
                           1.0027237032e+00, 1.0031964422e+00, 1.0036716422e+00,
                           1.0041493076e+00, 1.0046294108e+00, 1.0051119513e+00,
                           1.0055969077e+00, 1.0060842826e+00, 1.0065740548e+00,
                           1.0070662298e+00, 1.0075607766e+00, 1.0080576905e+00,
                           1.0085569772e+00, 1.0090586092e+00, 1.0095625936e+00,
                           1.0100689128e+00, 1.0105775763e+00, 1.0110885457e+00,
                           1.0116018328e+00, 1.0121174247e+00, 1.0126353365e+00,
                           1.0131555278e+00, 1.0136780222e+00, 1.0142027823e+00,
                           1.0147298331e+00, 1.0152591510e+00, 1.0157907437e+00,
                           1.0163245881e+00, 1.0168606849e+00, 1.0173990578e+00,
                           1.0179396666e+00, 1.0184825195e+00, 1.0190276201e+00,
                           1.0195749467e+00, 1.0201245204e+00, 1.0206763198e+00,
                           1.0212303460e+00, 1.0217865939e+00, 1.0223450496e+00,
                           1.0229057425e+00, 1.0234686540e+00, 1.0240337803e+00,
                           1.0246011134e+00, 1.0251706392e+00, 1.0257423965e+00,
                           1.0263163489e+00, 1.0268925005e+00, 1.0274708674e+00,
                           1.0280514320e+00, 1.0286341969e+00, 1.0292191467e+00,
                           1.0298063160e+00, 1.0303956803e+00, 1.0309872409e+00,
                           1.0315809689e+00, 1.0321769259e+00, 1.0327750669e+00,
                           1.0333753974e+00, 1.0339779215e+00, 1.0345826336e+00,
                           1.0351895538e+00, 1.0357986648e+00, 1.0364099687e+00,
                           1.0370234773e+00, 1.0376391527e+00, 1.0382570442e+00,
                           1.0388771332e+00, 1.0394994057e+00, 1.0401238830e+00,
                           1.0407505519e+00, 1.0413794212e+00, 1.0420104889e+00,
                           1.0426437682e+00, 1.0432792507e+00, 1.0439169448e+00,
                           1.0445568420e+00, 1.0451989104e+00, 1.0458431863e+00,
                           1.0464896953e+00, 1.0471384153e+00, 1.0477893420e+00,
                           1.0484424763e+00, 1.0490978326e+00, 1.0497553918e+00,
                           1.0504152014e+00, 1.0510772050e+00, 1.0517414271e+00,
                           1.0524078981e+00, 1.0530765677e+00, 1.0537474918e+00,
                           1.0544206137e+00, 1.0550960259e+00, 1.0557736156e+00,
                           1.0564535006e+00, 1.0571355968e+00 };
  std::vector<double> power_rom_langenbuch(power_rom,
    power_rom + sizeof(power_rom) / sizeof(double));

  input_file = "test/3D_Langenbuch/3D_Langenbuch_rom_rods.prm";
  test_rom_power_evolution(input_file, power_rom_langenbuch, 1e-6);
  // ---------------------------------------------------------------------//
  // SPN transient with faces in two Albedo sets and no perturbation, the
  // static problem with allocated matrices: the power stays 1 with the
  // non_diagonal and the full_matrixfree time operators.
  input_file = "test/1D_spn_matrixfree_albedo/sp3_time.prm";
  test_power_evolution_spn(input_file, 1.0, 1e-8);
  test_power_evolution_spn(input_file, 1.0, 1e-8, true);
  // The same with a perturbation of the fuel: both time operators must give
  // the same last power (a time step that keeps its initial guess gives 1)
  input_file = "test/1D_spn_matrixfree_albedo/sp3_time_pert.prm";
  test_power_evolution_spn(input_file, 0.8910061002, 1e-8);
  test_power_evolution_spn(input_file, 0.8910061002, 1e-8, true);

  // ---------------------------------------------------------------------//
  // SPN transients: the precursors of each step are updated with the flux of
  // that step. The flux stays flat, so SP1 gives the diffusion values (with
  // the flux of the previous step: 0.914383632059 and 0.914441783024).
  input_file = "test/1D_time_spn_precursors/1D_time_sp1.prm";
  test_power_evolution_spn(input_file, 9.1433148040e-01, 1e-8);
  input_file = "test/1D_time_spn_precursors/1D_time_sp1_sil.prm";
  test_power_evolution_spn(input_file, 9.1438968027e-01, 1e-8);
  // SP3 with vacuum faces and no perturbation: the power stays 1.
  input_file = "test/1D_time_spn_precursors/1D_time_sp3_static.prm";
  test_power_evolution_spn(input_file, 1.0, 1e-8);
  // The same on XS2G cross sections, with Type_Perturbation = None. The
  // higher moments of the time operator used sigma_r + sigma_s(g->g), which is
  // sigma_t only for XSEC input; here the power went negative.
  input_file = "test/1D_time_spn_xs2g/1D_time_sp3_xs2g.prm";
  test_power_evolution_spn(input_file, 1.0, 1e-8);
  // SP1 transient with Step_Change_Material: the last power is that of the
  // diffusion case.
  input_file = "test/1D_time_step_change/1D_time_step_sp1.prm";
  test_power_evolution_spn(input_file, 8.5341436725e-01, 1e-6);
  // The same material change read from a Read_XS_File table
  input_file = "test/1D_read_xs_file/step_sp1.prm";
  test_power_evolution_spn(input_file, 8.5341436724e-01, 1e-9);

  // ---------------------------------------------------------------------//
  std::cout << std::endl;
  std::cout << "  ALL TEST PASSED!" << std::endl;
  std::cout << std::endl;
  return 1;
}

/**
 * @brief Run a time dependent problem.
 */
void test_power_evolution (const std::string &input_file,
  const std::vector<double> &ref_power,
  const double tol)
{
  std::cout << "Trans ... " << input_file << " " << std::flush;
  const bool verb = false;
  const bool sil = true;
  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.prm  option");
  prm.parse_input(input_file);

  int dim = prm.get_integer("Dimension");
  int fe_degree = prm.get_integer("FE_Degree");
  std::vector<double> test_power;

  std::string distributed_time_scheme = "implicit-exponential";
  distributed_time_scheme = prm.get("Distributed_Time_Scheme");
  lower_case(distributed_time_scheme);
  get_string_from_options("-time_scheme", distributed_time_scheme);

  // main() dispatches on Transport_Appr; this harness used to build the
  // diffusion solver whatever the input said, so an SPN transient would have
  // been silently run as diffusion and compared against the wrong reference.
  std::string transport = prm.get("Transport_Appr");
  lower_case(transport);
  AssertRelease(transport == "diffusion" or transport == "spn",
    "test_power_evolution handles Transport_Appr = Diffusion or SPN, not "
      + transport);

  if (transport == "spn")
  {
    if (dim == 1)
    {
      if (fe_degree == 1)
      { StaticSPN<1, 1> sp(prm, input_file, verb, sil, false);
        TimeNeutronSPN<1, 1> tp(prm, sp, verb, sil); test_power = tp.power_vector; }
      else if (fe_degree == 2)
      { StaticSPN<1, 2> sp(prm, input_file, verb, sil, false);
        TimeNeutronSPN<1, 2> tp(prm, sp, verb, sil); test_power = tp.power_vector; }
      else if (fe_degree == 3)
      { StaticSPN<1, 3> sp(prm, input_file, verb, sil, false);
        TimeNeutronSPN<1, 3> tp(prm, sp, verb, sil); test_power = tp.power_vector; }
      else
        AssertRelease(false, "SPN transient test: FE_Degree 1 to 3 only");
    }
    else if (dim == 2)
    {
      if (fe_degree == 1)
      { StaticSPN<2, 1> sp(prm, input_file, verb, sil, false);
        TimeNeutronSPN<2, 1> tp(prm, sp, verb, sil); test_power = tp.power_vector; }
      else if (fe_degree == 2)
      { StaticSPN<2, 2> sp(prm, input_file, verb, sil, false);
        TimeNeutronSPN<2, 2> tp(prm, sp, verb, sil); test_power = tp.power_vector; }
      else if (fe_degree == 3)
      { StaticSPN<2, 3> sp(prm, input_file, verb, sil, false);
        TimeNeutronSPN<2, 3> tp(prm, sp, verb, sil); test_power = tp.power_vector; }
      else
        AssertRelease(false, "SPN transient test: FE_Degree 1 to 3 only");
    }
    else
    {
      if (fe_degree == 1)
      { StaticSPN<3, 1> sp(prm, input_file, verb, sil, false);
        TimeNeutronSPN<3, 1> tp(prm, sp, verb, sil); test_power = tp.power_vector; }
      else if (fe_degree == 2)
      { StaticSPN<3, 2> sp(prm, input_file, verb, sil, false);
        TimeNeutronSPN<3, 2> tp(prm, sp, verb, sil); test_power = tp.power_vector; }
      else if (fe_degree == 3)
      { StaticSPN<3, 3> sp(prm, input_file, verb, sil, false);
        TimeNeutronSPN<3, 3> tp(prm, sp, verb, sil); test_power = tp.power_vector; }
      else
        AssertRelease(false, "SPN transient test: FE_Degree 1 to 3 only");
    }
  }
  else if (dim == 1)
  {
    if (fe_degree == 1)
    {
      StaticDiffusion<1, 1> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<1, 1> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;

    }
    else if (fe_degree == 2)
    {
      StaticDiffusion<1, 2> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<1, 2> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;

    }
    else if (fe_degree == 3)
    {
      StaticDiffusion<1, 3> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<1, 3> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;

    }
    else if (fe_degree == 4)
    {
      StaticDiffusion<1, 4> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<1, 4> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;

    }
    else if (fe_degree == 5)
    {
      StaticDiffusion<1, 5> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<1, 5> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
  }
  else if (dim == 2)
  {
    if (fe_degree == 1)
    {
      StaticDiffusion<2, 1> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<2, 1> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
    else if (fe_degree == 2)
    {
      StaticDiffusion<2, 2> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<2, 2> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
    else if (fe_degree == 3)
    {
      StaticDiffusion<2, 3> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<2, 3> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;

    }
    else if (fe_degree == 4)
    {
      StaticDiffusion<2, 4> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<2, 4> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
    else if (fe_degree == 5)
    {
      StaticDiffusion<2, 5> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<2, 5> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
  }
  else if (dim == 3)
  {
    if (fe_degree == 1)
    {
      StaticDiffusion<3, 1> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<3, 1> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
    else if (fe_degree == 2)
    {
      StaticDiffusion<3, 2> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<3, 2> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
    else if (fe_degree == 3)
    {
      StaticDiffusion<3, 3> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<3, 3> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
    else if (fe_degree == 4)
    {
      StaticDiffusion<3, 4> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<3, 4> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
    else if (fe_degree == 5)
    {
      StaticDiffusion<3, 5> static_prob(prm, input_file, verb, sil, false);
      TimeNeutronDiffusion<3, 5> time_pro(prm, static_prob, verb, sil);
      test_power = time_pro.power_vector;
    }
  }

  AssertRelease(
    is_similar(test_power[test_power.size() - 1],
      ref_power[ref_power.size() - 1], tol),
    "  Error solving test " + input_file + '\n' + "  Last power:  "
    + num_to_str(test_power[test_power.size() - 1])
    + " and it should be "
    + num_to_str(ref_power[ref_power.size() - 1])
    + '.');
  //  assert_vectors_similar(test_power, ref_power, tol);
  std::cout << " Passed!" << std::endl;
}

/**
 * @brief Run a time dependent diffusion problem of one material
 *  perturbed uniformly and test power_per_assembly after the last time step:
 *  in every cell it is assembly_volume times the static power density, and
 *  its sum is the reactor volume. In 3D with the flux weighting method,
 *  power_axial must be the power of each plane at that step and
 *  volume_per_plane the volume of each plane.
 */
template <int dim, int n_fe_degree>
  void test_time_power_per_assembly (const std::string &input_file,
    const double assembly_volume,
    const double tol)
  {
    std::cout << "Power per assembly... " << input_file << std::flush;

    ParameterHandler prm;
    prm_declare_entries(prm);
    AssertRelease(fexists(input_file),
      "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.prm  option");
    prm.parse_input(input_file);
    AssertRelease(prm.get_integer("Dimension") == dim
                  and prm.get_integer("FE_Degree") == n_fe_degree,
      "Dimension or FE_Degree of " + input_file + " does not match the test");

    StaticDiffusion<dim, n_fe_degree> static_prob(prm, input_file, false,
      true, false);
    const std::vector<double> static_power = static_prob.power_per_assembly[0];
    const unsigned int n_planes = static_prob.assem_per_dim[2];
    TimeNeutronDiffusion<dim, n_fe_degree> time_prob(prm, static_prob,
      false, true);
    const std::vector<std::vector<double> > power =
      time_prob.power_per_assembly;
    const std::vector<double> power_axial = time_prob.power_axial;
    const std::vector<double> volume_per_plane = time_prob.volume_per_plane;

    const unsigned int n_assemblies = static_power.size();
    AssertRelease(power.size() == 1 and power[0].size() == n_assemblies,
      "  Error solving test " + input_file + '\n'
      + "  power_per_assembly must hold one vector of "
      + num_to_str(n_assemblies) + " values.");
    double sum = 0.0;
    for (unsigned int i = 0; i < n_assemblies; i++)
    {
      const double ref = assembly_volume * static_power[i];
      AssertRelease(std::abs(power[0][i] / ref - 1.0) < tol,
        "  Error solving test " + input_file + '\n' + "  Cell "
        + num_to_str(i + 1) + ": power " + num_to_str(power[0][i])
        + " and it should be " + num_to_str(ref) + '.');
      sum += power[0][i];
    }
    const double volume = n_assemblies * assembly_volume;
    AssertRelease(std::abs(sum / volume - 1.0) < tol,
      "  Error solving test " + input_file + '\n' + "  Sum of the power: "
      + num_to_str(sum) + " and it should be " + num_to_str(volume) + '.');

    if (dim == 3 and prm.get("Rod_Cusping_Method") == "fluxwei")
    {
      const unsigned int per_plane = n_assemblies / n_planes;
      AssertRelease(power_axial.size() == n_planes
                    and volume_per_plane.size() == n_planes,
        "  Error solving test " + input_file + '\n'
        + "  power_axial and volume_per_plane must hold "
        + num_to_str(n_planes) + " values.");
      for (unsigned int p = 0; p < n_planes; p++)
      {
        double plane_power = 0.0;
        for (unsigned int i = 0; i < per_plane; i++)
          plane_power += power[0][p * per_plane + i];
        AssertRelease(std::abs(power_axial[p] / plane_power - 1.0) < tol
                      and std::abs(volume_per_plane[p]
                                   / (per_plane * assembly_volume) - 1.0) < tol,
          "  Error solving test " + input_file + '\n' + "  Plane "
          + num_to_str(p + 1) + ": power " + num_to_str(power_axial[p])
          + " and volume " + num_to_str(volume_per_plane[p])
          + ", they should be " + num_to_str(plane_power) + " and "
          + num_to_str(per_plane * assembly_volume) + '.');
      }
    }

    std::cout << " Passed!" << std::endl;
  }

/**
 * @brief Run an Static test.
 */
void test_keff_problem (const std::string &input_file,
  const double reference_keff,
  const double tol)
{
  std::cout << "Static... " << input_file << " " << std::flush;

  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.rm  option");
  prm.parse_input(input_file);

  int dim = prm.get_integer("Dimension");
  int fe_degree = prm.get_integer("FE_Degree");
  double calculated_keff = 0.0;
  std::string transport = prm.get("Transport_Appr");
  lower_case(transport);

  // The template parameters must be a constant:
  // This way, we ensure the compilation of all the cases
  // and only create/run the good one
  if (transport == "diffusion")
  {
    if (dim == 1)
    {
      if (fe_degree == 1)
      {
        StaticDiffusion<1, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticDiffusion<1, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticDiffusion<1, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticDiffusion<1, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 5)
      {
        StaticDiffusion<1, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
    else if (dim == 2)
    {
      if (fe_degree == 1)
      {
        StaticDiffusion<2, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticDiffusion<2, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticDiffusion<2, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticDiffusion<2, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 5)
      {
        StaticDiffusion<2, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
    else if (dim == 3)
    {
      if (fe_degree == 1)
      {
        StaticDiffusion<3, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticDiffusion<3, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticDiffusion<3, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticDiffusion<3, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 5)
      {
        StaticDiffusion<3, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
  }
  /* ------------------------------------------------------ */
  /* -----------------------    SPN   --------------------- */
  /* ------------------------------------------------------ */
  else if (transport == "spn")
  {
    if (dim == 1)
    {
      if (fe_degree == 1)
      {
        StaticSPN<1, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticSPN<1, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticSPN<1, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticSPN<1, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 5)
      {
        StaticSPN<1, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
    else if (dim == 2)
    {
      if (fe_degree == 1)
      {
        StaticSPN<2, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticSPN<2, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticSPN<2, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticSPN<2, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 5)
      {
        StaticSPN<2, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
    else if (dim == 3)
    {
      if (fe_degree == 1)
      {
        StaticSPN<3, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticSPN<3, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticSPN<3, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticSPN<3, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];

      }
      else if (fe_degree == 5)
      {
        StaticSPN<3, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
  }
  /* ------------------------------------------------------ */
  /* -----------------------   SDPN   --------------------- */
  /* ------------------------------------------------------ */
  else if (transport == "sdpn")
  {
    if (dim == 1)
    {
      if (fe_degree == 1)
      {
        StaticSDPN<1, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticSDPN<1, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticSDPN<1, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticSDPN<1, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 5)
      {
        StaticSDPN<1, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
    else if (dim == 2)
    {
      if (fe_degree == 1)
      {
        StaticSDPN<2, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticSDPN<2, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticSDPN<2, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticSDPN<2, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 5)
      {
        StaticSDPN<2, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
    else if (dim == 3)
    {
      if (fe_degree == 1)
      {
        StaticSDPN<3, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticSDPN<3, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticSDPN<3, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticSDPN<3, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];

      }
      else if (fe_degree == 5)
      {
        StaticSDPN<3, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
  }
  /* ------------------------------------------------------ */
  /* --------------------- FUll  SPN   -------------------- */
  /* ------------------------------------------------------ */
  // This used to test transport == "spn" again, so it was unreachable and a
  // Full_SPN input was silently solved by StaticSPN instead.
  else if (transport == "full_spn")
  {
    if (dim == 1)
    {
      if (fe_degree == 1)
      {
        StaticFullSPN<1, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticFullSPN<1, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticFullSPN<1, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticFullSPN<1, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 5)
      {
        StaticFullSPN<1, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
    else if (dim == 2)
    {
      if (fe_degree == 1)
      {
        StaticFullSPN<2, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticFullSPN<2, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticFullSPN<2, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticFullSPN<2, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 5)
      {
        StaticFullSPN<2, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
    else if (dim == 3)
    {
      if (fe_degree == 1)
      {
        StaticFullSPN<3, 1> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 2)
      {
        StaticFullSPN<3, 2> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 3)
      {
        StaticFullSPN<3, 3> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
      else if (fe_degree == 4)
      {
        StaticFullSPN<3, 4> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];

      }
      else if (fe_degree == 5)
      {
        StaticFullSPN<3, 5> problem(prm, input_file, false, true);
        calculated_keff = problem.eigenvalues[0];
      }
    }
  }
  else
  {
    AssertRelease(false, "Transport Mode not found!");
  }

  AssertRelease(is_similar(calculated_keff, reference_keff, tol),
    "  Error solving test " + input_file + '\n' + "  Calculated k_eff "
    + num_to_str(calculated_keff)
    + " and it should be "
    + num_to_str(reference_keff)
    + '.');

  std::cout << " Passed!" << std::endl;
}

/**
 *  @brief Test the power and the flux per cell of a static Full SPN problem with
 *  one material: in every mode and every cell, sum_g sigma_f,g phi_g must be the
 *  power (sigma_f divided by k, as make_critical leaves it). In every mode, the
 *  first cell with power must be positive, the mean absolute power must be 1,
 *  the flux of each group and cell must be the mean of the nodal flux over the
 *  cell, and in 1D SP1 the current must have the sign of its mode. If flux is
 *  not empty, the flux of group g of the first mode must be flux[g] in every
 *  cell.
 */
template <int dim, int n_fe_degree>
  void test_full_spn_per_cell (
    const std::string &input_file,
    const std::vector<double> &flux,
    const double tol)
  {
    std::cout << "Full SPN per cell... " << input_file << std::flush;

    ParameterHandler prm;
    prm_declare_entries(prm);
    AssertRelease(fexists(input_file),
      "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.rm  option");
    prm.parse_input(input_file);
    AssertRelease(prm.get_integer("Dimension") == dim
                  and prm.get_integer("FE_Degree") == n_fe_degree,
      "Dimension or FE_Degree of " + input_file + " does not match the test");

    StaticFullSPN<dim, n_fe_degree> problem(prm, input_file, false, true);
    AssertRelease(problem.materials.get_n_mats() == 1,
      "The test needs one material");
    AssertRelease(flux.empty() or flux.size() == problem.n_groups,
      "Wrong number of flux values");

    QGauss<dim> quadrature(n_fe_degree + 1);
    FEValues<dim> fe_values(problem.fe, quadrature,
      update_values | update_gradients | update_JxW_values);
    std::vector<double> values(quadrature.size());
    std::vector<Tensor<1, dim> > gradients(quadrature.size());

    for (unsigned int eig = 0; eig < problem.n_eigenvalues; eig++)
    {
      const std::vector<double> &power = problem.power_per_assembly[eig];
      double max_power = 0.0;
      for (unsigned int i = 0; i < problem.n_assemblies; i++)
        max_power = std::max(max_power, std::abs(power[i]));

      for (unsigned int i = 0; i < problem.n_assemblies; i++)
      {
        double sigma_f_phi = 0.0;
        for (unsigned int g = 0; g < problem.n_groups; g++)
          sigma_f_phi += problem.materials.get_sigma_f(g, 0)
                         * problem.phi_per_assembly[eig][g][i];
        AssertRelease(std::abs(sigma_f_phi - power[i]) <= tol * max_power,
          "  Error solving test " + input_file + '\n'
          + "  Mode " + num_to_str(eig + 1) + ", cell " + num_to_str(i + 1)
          + ": sum_g sigma_f phi_g " + num_to_str(sigma_f_phi)
          + " and it should be the power " + num_to_str(power[i]) + '.');
      }

      unsigned int first = 0;
      while (first + 1 < problem.n_assemblies
             and std::abs(power[first]) <= 1e-4 * max_power)
        first++;
      AssertRelease(power[first] > 0.0,
        "  Error solving test " + input_file + '\n'
        + "  Mode " + num_to_str(eig + 1) + ": the power of cell "
        + num_to_str(first + 1) + " is " + num_to_str(power[first])
        + " and it should be positive.");

      // Integrals of the nodal flux of the mode over the active cells
      std::vector<std::vector<double> > phi_int(problem.n_groups,
        std::vector<double>(problem.n_assemblies, 0.0));
      std::vector<double> volume(problem.n_assemblies, 0.0);
      std::vector<double> current(problem.n_groups, 0.0);
      std::vector<double> gradient(problem.n_groups, 0.0);
      double abs_power = 0.0, total_volume = 0.0;
      typename DoFHandler<dim>::active_cell_iterator cell =
          problem.dof_handler.begin_active(), endc = problem.dof_handler.end();
      for (; cell != endc; ++cell)
      {
        fe_values.reinit(cell);
        double power_cell = 0.0;
        for (unsigned int g = 0; g < problem.n_groups; g++)
        {
          fe_values.get_function_values(problem.phi[eig][0].block(g), values);
          double phi_cell = 0.0;
          for (unsigned int q = 0; q < quadrature.size(); q++)
            phi_cell += values[q] * fe_values.JxW(q);
          phi_int[g][cell->user_index()] += phi_cell;
          power_cell += problem.materials.get_sigma_f(g, 0) * phi_cell;

          // 1D SP1: the second component is the current J_g
          if (dim == 1 and problem.n_moments == 2)
          {
            fe_values.get_function_gradients(problem.phi[eig][0].block(g),
              gradients);
            fe_values.get_function_values(problem.phi[eig][1].block(g), values);
            for (unsigned int q = 0; q < quadrature.size(); q++)
            {
              gradient[g] += gradients[q][0] * fe_values.JxW(q);
              current[g] += values[q] * fe_values.JxW(q);
            }
          }
        }
        abs_power += std::abs(power_cell);
        volume[cell->user_index()] += cell->measure();
        total_volume += cell->measure();
      }

      AssertRelease(std::abs(abs_power / total_volume - 1.0) <= tol,
        "  Error solving test " + input_file + '\n'
        + "  Mode " + num_to_str(eig + 1) + ": mean absolute power "
        + num_to_str(abs_power / total_volume) + " and it should be 1.");

      for (unsigned int g = 0; g < problem.n_groups; g++)
      {
        const std::vector<double> &phi = problem.phi_per_assembly[eig][g];
        double max_phi = 0.0;
        for (unsigned int i = 0; i < problem.n_assemblies; i++)
          max_phi = std::max(max_phi, std::abs(phi[i]));

        for (unsigned int i = 0; i < problem.n_assemblies; i++)
          AssertRelease(std::abs(phi_int[g][i] / volume[i] - phi[i]) <= tol * max_phi,
            "  Error solving test " + input_file + '\n'
            + "  Mode " + num_to_str(eig + 1) + ", group " + num_to_str(g + 1)
            + ", cell " + num_to_str(i + 1) + ": mean nodal flux "
            + num_to_str(phi_int[g][i] / volume[i])
            + " and it should be the flux " + num_to_str(phi[i]) + '.');

        // Fick's law of SP1, sigma_t J_g = -phi_g'/3, integrated over the slab
        if (dim == 1 and problem.n_moments == 2)
        {
          const double balance = problem.materials.get_sigma_t(g, 0) * current[g]
                                 + gradient[g] / 3.0;
          AssertRelease(
            std::abs(balance) <= tol * problem.phi[eig][0].block(g).linfty_norm(),
            "  Error solving test " + input_file + '\n'
            + "  Mode " + num_to_str(eig + 1) + ", group " + num_to_str(g + 1)
            + ": sigma_t int J + (phi(R) - phi(L))/3 is " + num_to_str(balance)
            + " and it should be 0.");
        }
      }
    }

    for (unsigned int g = 0; g < flux.size(); g++)
      for (unsigned int i = 0; i < problem.n_assemblies; i++)
      {
        const double phi = problem.phi_per_assembly[0][g][i];
        AssertRelease(std::abs(phi - flux[g]) <= tol * std::abs(flux[g]),
          "  Error solving test " + input_file + '\n'
          + "  Group " + num_to_str(g + 1) + ", cell " + num_to_str(i + 1)
          + ": flux " + num_to_str(phi) + " and it should be "
          + num_to_str(flux[g]) + '.');
      }

    std::cout << " Passed!" << std::endl;
  }

/**
 * @brief Run @p input_file on @p n_procs MPI processes and check k-effective.
 *
 * Every parallel defect found in this code survived because the suite only
 * ever ran on one process. The suite cannot easily be run under mpirun as a
 * whole, since the transient and noise solvers are still serial, so this
 * launches the real binary on the requested number of processes and reads the
 * eigenvalue back out of the generated file.
 */
void test_keff_problem_mpi (const std::string &input_file,
  const double reference_keff,
  const unsigned int n_procs,
  const double tol)
{
  std::cout << "MPI " << n_procs << "... " << input_file << " " << std::flush;

  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist: " + input_file);

  // Nothing to prove if the suite is already running in parallel.
  if (Utilities::MPI::n_mpi_processes(MPI_COMM_WORLD) > 1)
  {
    std::cout << " Skipped, the suite is already parallel." << std::endl;
    return;
  }

  if (std::system("command -v mpirun > /dev/null 2>&1") != 0)
  {
    std::cout << " Skipped, mpirun not found." << std::endl;
    return;
  }

  const std::string out_file = input_file + ".mpi" + num_to_str(n_procs)
                               + ".out";

  // The suite is itself an MPI singleton, so PMIX_* and OMPI_* are already in
  // the environment and a nested mpirun refuses to start. Clear them for the
  // child only.
  const std::string strip_mpi_env =
      "for v in $(env | sed -n "
      "\"s/^\\(OMPI_[^=]*\\)=.*/\\1/p;s/^\\(PMIX_[^=]*\\)=.*/\\1/p\"); "
      "do unset \"$v\"; done; ";

  // Under a timeout, because the failure mode these cases exist to catch is a
  // deadlock: ranks that disagree on how many collectives to call sit in MPI
  // forever at full CPU, and without this the whole suite would hang there
  // instead of failing. Every case run here takes seconds, so the limit only
  // has to be far above that.
  const unsigned int timeout_seconds = 600;

  // The binary that is running, not ./femffusion.exe: a build out of the
  // source tree (the Ubuntu 26.04 container builds into /build) would launch
  // whatever other binary sits in the working directory.
  char exe[4096];
  const ssize_t exe_length = readlink("/proc/self/exe", exe, sizeof(exe) - 1);
  AssertRelease(exe_length > 0, "Cannot find the path of this executable");
  exe[exe_length] = '\0';

  const std::string log_file = out_file + ".mpirun.log";
  const std::string command = "/bin/sh -c '" + strip_mpi_env
                              + "exec timeout -k 10 "
                              + num_to_str(timeout_seconds)
                              + " mpirun --oversubscribe -n "
                              + num_to_str(n_procs)
                              + " " + std::string(exe) + " -f " + input_file
                              + " -out_file " + out_file
                              + " -out_flag false -s' > " + log_file + " 2>&1";

  const int status = std::system(command.c_str());

  // timeout(1) reports 124 when it had to kill the child.
  const int exit_code = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
  AssertRelease(exit_code != 124,
    "Run on " + num_to_str(n_procs) + " processes timed out after "
    + num_to_str(timeout_seconds) + " s for " + input_file
    + " (deadlock?). See " + log_file);

  AssertRelease(status == 0,
    "Run on " + num_to_str(n_procs) + " processes failed for " + input_file
    + ". See " + log_file);

  std::vector<double> eig;
  parse_vector_in_file(out_file, "The Eigenvalues are:", eig, 1, 1);
  AssertRelease(eig.size() >= 1,
    "No eigenvalue found in " + out_file);

  AssertRelease(std::abs(eig[0] - reference_keff) < tol,
    "Wrong k-effective on " + num_to_str(n_procs) + " processes for "
    + input_file + ": got " + num_to_str(eig[0]) + ", expected "
    + num_to_str(reference_keff));

  std::cout << " Passed!" << std::endl;
}

void chek_output_vector (const std::string &out_file,
  const std::string &headline,
  const std::vector<double> &vector_correct,
  const unsigned int n_lines,
  const double tol)
{
  std::cout << "Output... " << out_file << "  " << headline << std::flush;
  std::vector<double> vector_test;

  parse_vector_in_file(out_file, headline, vector_test, n_lines,
    vector_correct.size());

  assert_vectors_similar(vector_test, vector_correct, tol);
  std::cout << " Passed!" << std::endl;
}

/**
 *  @brief Test the .vtk output of a static 1D Full SPN problem with linear
 *  elements, unrefined cells and Out_Refinements 1. In every mode and group, the
 *  mean of the two nodal values of the flux in a cell, phi_g<g>_eig_<m>, and the
 *  flux of the cell, phi_assembly_g_<g - 1>_eig<m - 1>, must be the flux of the
 *  cell computed by the problem. The .vtk file is removed before the run.
 */
void test_full_spn_vtk_modes (const std::string &input_file,
  const double tol)
{
  std::cout << "Full SPN vtk... " << input_file << std::flush;

  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.rm  option");
  prm.parse_input(input_file);
  AssertRelease(prm.get_integer("Dimension") == 1
                and prm.get_integer("FE_Degree") == 1,
    "Dimension or FE_Degree of " + input_file + " does not match the test");
  const std::string vtk_file = prm.get("Output_Filename") + ".vtk";
  std::remove(vtk_file.c_str());

  StaticFullSPN<1, 1> problem(prm, input_file, false, true);
  const unsigned int n_cells = problem.tria.n_active_cells();
  AssertRelease(problem.out_flag and problem.n_out_ref == 1
                and n_cells == problem.n_assemblies,
    "The test needs Output_Flag true, Out_Refinements 1 and unrefined cells");

  for (unsigned int eig = 0; eig < problem.n_eigenvalues; eig++)
    for (unsigned int g = 0; g < problem.n_groups; g++)
    {
      // Nodal flux v and flux of the cell w, two points per cell
      const std::string names[2] = {
          "phi_g" + num_to_str(g + 1) + "_eig_" + num_to_str(eig + 1),
          "phi_assembly_g_" + num_to_str(g) + "_eig" + num_to_str(eig) };
      std::vector<double> v(2 * n_cells), w(2 * n_cells);
      for (unsigned int b = 0; b < 2; b++)
      {
        std::vector<double> &values = (b == 0) ? v : w;
        std::ifstream input(vtk_file.c_str(), std::ios::in);
        std::string line;
        while (getline(input, line) and line != "SCALARS " + names[b] + " double 1")
          continue;
        getline(input, line); // LOOKUP_TABLE default
        for (unsigned int i = 0; i < values.size(); i++)
          input >> values[i];
        AssertRelease(not input.fail(),
          "Field " + names[b] + " not found in " + vtk_file + " or too short");
      }

      const std::vector<double> &phi = problem.phi_per_assembly[eig][g];
      double max_phi = 0.0;
      for (unsigned int i = 0; i < phi.size(); i++)
        max_phi = std::max(max_phi, std::abs(phi[i]));
      AssertRelease(max_phi > 0.0, "Zero flux in " + input_file);

      unsigned int c = 0;
      for (Triangulation<1>::active_cell_iterator cell = problem.tria.begin_active();
          cell != problem.tria.end(); ++cell, ++c)
      {
        const double value[2] = { 0.5 * (v[2 * c] + v[2 * c + 1]), w[2 * c] };
        for (unsigned int b = 0; b < 2; b++)
          AssertRelease(
            std::abs(value[b] - phi[cell->user_index()]) <= tol * max_phi,
            "  Error solving test " + input_file + '\n'
            + "  Mode " + num_to_str(eig + 1) + ", group " + num_to_str(g + 1)
            + ", cell " + num_to_str(c + 1) + ": " + (b == 0 ? "mean of " : "")
            + names[b] + " "
            + num_to_str(value[b]) + " and it should be the flux of the cell "
            + num_to_str(phi[cell->user_index()]) + '.');
      }
    }

  std::cout << " Passed!" << std::endl;
}

/**
 *  @brief Test noise problem through the mean and the l2 norm of the delta_phi.
 */
void test_noise_problem (
  const std::string &input_file,
  const double ref_l2norm_delta_phi,
  const double tol)
{
  std::cout << "Noise ... " << input_file << std::flush;

  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.rm  option");
  prm.parse_input(input_file);

  int dim = prm.get_integer("Dimension");
  int fe_degree = prm.get_integer("FE_Degree");
  double calculated_l2norm = 0.0;
  std::string transport = prm.get("Transport_Appr");
  lower_case(transport);
  bool noise = prm.get_bool("Noise_Calculation");
  AssertRelease(noise == true, "Must be a Noise calculation");
  const bool verbose = false;
  const bool silent = true;

  // The template parameters must be a constant:
  // This way, we ensure the compilation of the 3 problems
  // and only create/run the good one
  if (transport == "diffusion")
  {
    if (dim == 1)
    {
      if (fe_degree == 1)
      {
        StaticDiffusion<1, 1> static_prob(prm, input_file, false, true);
        NoiseDiffusion<1, 1> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 2)
      {
        StaticDiffusion<1, 2> static_prob(prm, input_file, false, true);
        NoiseDiffusion<1, 2> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 3)
      {
        StaticDiffusion<1, 3> static_prob(prm, input_file, false, true);
        NoiseDiffusion<1, 3> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 4)
      {
        StaticDiffusion<1, 4> static_prob(prm, input_file, false, true);
        NoiseDiffusion<1, 4> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 5)
      {
        StaticDiffusion<1, 5> static_prob(prm, input_file, false, true);
        NoiseDiffusion<1, 5> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
    }
    if (dim == 2)
    {
      if (fe_degree == 1)
      {
        StaticDiffusion<2, 1> static_prob(prm, input_file, false, true);
        NoiseDiffusion<2, 1> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 2)
      {
        StaticDiffusion<2, 2> static_prob(prm, input_file, false, true);
        NoiseDiffusion<2, 2> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 3)
      {
        StaticDiffusion<2, 3> static_prob(prm, input_file, false, true);
        NoiseDiffusion<2, 3> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 4)
      {
        StaticDiffusion<2, 4> static_prob(prm, input_file, false, true);
        NoiseDiffusion<2, 4> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 5)
      {
        StaticDiffusion<2, 5> static_prob(prm, input_file, false, true);
        NoiseDiffusion<2, 5> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
    }
    if (dim == 3)
    {
      if (fe_degree == 1)
      {
        StaticDiffusion<3, 1> static_prob(prm, input_file, false, true);
        NoiseDiffusion<3, 1> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 2)
      {
        StaticDiffusion<3, 2> static_prob(prm, input_file, false, true);
        NoiseDiffusion<3, 2> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 3)
      {
        StaticDiffusion<3, 3> static_prob(prm, input_file, false, true);
        NoiseDiffusion<3, 3> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 4)
      {
        StaticDiffusion<3, 4> static_prob(prm, input_file, false, true);
        NoiseDiffusion<3, 4> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      if (fe_degree == 5)
      {
        StaticDiffusion<3, 5> static_prob(prm, input_file, false, true);
        NoiseDiffusion<3, 5> noise_prob(prm, static_prob, false, true);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
    }
  }
  if (transport == "spn")
  {
    if (dim == 1)
    {
      if (fe_degree == 1)
      {
        StaticSPN<1, 1> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<1, 1> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();

      }
      else if (fe_degree == 2)
      {
        StaticSPN<1, 2> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<1, 2> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 3)
      {
        StaticSPN<1, 3> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<1, 3> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 4)
      {
        StaticSPN<1, 4> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<1, 4> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 5)
      {
        StaticSPN<1, 5> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<1, 5> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
    }
    else if (dim == 2)
    {
      if (fe_degree == 1)
      {
        StaticSPN<2, 1> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<2, 1> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 2)
      {
        StaticSPN<2, 2> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<2, 2> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 3)
      {
        StaticSPN<2, 3> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<2, 3> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 4)
      {
        StaticSPN<2, 4> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<2, 4> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 5)
      {
        StaticSPN<2, 5> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<2, 5> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
    }
    else if (dim == 3)
    {
      if (fe_degree == 1)
      {
        StaticSPN<3, 1> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<3, 1> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 2)
      {
        StaticSPN<3, 2> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<3, 2> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 3)
      {
        StaticSPN<3, 3> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<3, 3> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 4)
      {
        StaticSPN<3, 4> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<3, 4> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
      else if (fe_degree == 5)
      {
        StaticSPN<3, 5> static_prob(prm, input_file, verbose, silent);
        NoiseSPN<3, 5> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_u.l2_norm();
      }
    }
  }
  if (transport == "full_spn")
  {
    if (dim == 1)
    {
      if (fe_degree == 1)
      {
        StaticFullSPN<1, 1> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<1, 1> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();

      }
      else if (fe_degree == 2)
      {
        StaticFullSPN<1, 2> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<1, 2> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();

      }
      else if (fe_degree == 3)
      {
        StaticFullSPN<1, 3> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<1, 3> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      else if (fe_degree == 4)
      {
        StaticFullSPN<1, 4> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<1, 4> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      else if (fe_degree == 5)
      {
        StaticFullSPN<1, 5> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<1, 5> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
    }
    else if (dim == 2)
    {
      if (fe_degree == 1)
      {
        StaticFullSPN<2, 1> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<2, 1> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      else if (fe_degree == 2)
      {
        StaticFullSPN<2, 2> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<2, 2> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();

      }
      else if (fe_degree == 3)
      {
        StaticFullSPN<2, 3> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<2, 3> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      else if (fe_degree == 4)
      {
        StaticFullSPN<2, 4> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<2, 4> noise_prob(prm, static_prob, verbose, silent);
      }
      else if (fe_degree == 5)
      {
        StaticFullSPN<2, 5> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<2, 5> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
    }
    else if (dim == 3)
    {
      if (fe_degree == 1)
      {
        StaticFullSPN<3, 1> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<3, 1> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      else if (fe_degree == 2)
      {
        StaticFullSPN<3, 2> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<3, 2> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      else if (fe_degree == 3)
      {
        StaticFullSPN<3, 3> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<3, 3> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      else if (fe_degree == 4)
      {
        StaticFullSPN<3, 4> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<3, 4> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
      else if (fe_degree == 5)
      {
        StaticFullSPN<3, 5> static_prob(prm, input_file, verbose, silent);
        NoiseFullSPN<3, 5> noise_prob(prm, static_prob, verbose, silent);
        calculated_l2norm = noise_prob.delta_phi.l2_norm();
      }
    }
  }

  AssertRelease(calculated_l2norm != 0.0, "Test not done!");

  AssertRelease(is_similar(calculated_l2norm, ref_l2norm_delta_phi, tol),
    "  Error solving test " + input_file + '\n'
    + "  Calculated l2norm "
    + num_to_str(calculated_l2norm)
    + " and it should be "
    + num_to_str(ref_l2norm_delta_phi) + '.');

  std::cout << " Passed!" << std::endl;
}

/**
 *  @brief Test the noise per cell (delta_phi averaged over each cell of the input)
 *  of a diffusion noise problem: in every cell, the noise of group g over the
 *  static flux of group g must be rho[g].
 */
template <int dim, int n_fe_degree>
  void test_noise_per_cell (
    const std::string &input_file,
    const std::vector<std::complex<double> > &rho,
    const double tol)
  {
    std::cout << "Noise per cell... " << input_file << std::flush;

    ParameterHandler prm;
    prm_declare_entries(prm);
    AssertRelease(fexists(input_file),
      "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.rm  option");
    prm.parse_input(input_file);
    AssertRelease(prm.get_integer("Dimension") == dim
                  and prm.get_integer("FE_Degree") == n_fe_degree,
      "Dimension or FE_Degree of " + input_file + " does not match the test");

    StaticDiffusion<dim, n_fe_degree> static_prob(prm, input_file, false, true);
    NoiseDiffusion<dim, n_fe_degree> noise_prob(prm, static_prob, false, true);
    AssertRelease(rho.size() == noise_prob.n_groups, "Wrong number of rho values");

    for (unsigned int g = 0; g < noise_prob.n_groups; g++)
      for (unsigned int i = 0; i < noise_prob.n_assemblies; i++)
      {
        const std::complex<double> calculated_rho = noise_prob.noise_per_assembly[g][i]
            / noise_prob.phi_per_assembly[g][i];
        AssertRelease(is_similar(calculated_rho.real(), rho[g].real(), tol)
                      and is_similar(calculated_rho.imag(), rho[g].imag(), tol),
          "  Error solving test " + input_file + '\n'
          + "  Group " + num_to_str(g + 1) + ", cell " + num_to_str(i + 1)
          + ": noise / flux " + num_to_str(calculated_rho.real()) + " "
          + num_to_str(calculated_rho.imag()) + "i and it should be "
          + num_to_str(rho[g].real()) + " " + num_to_str(rho[g].imag()) + "i.");
      }

    std::cout << " Passed!" << std::endl;
  }

/**
 * @brief test_sum_vector()
 */
void test_sum_vector ()
{
  std::vector<double> vector(2);
  vector[0] = 1.5;
  vector[1] = 2.5;
  AssertRelease(sum_vector(vector) == 4.0, "Error in sum_vector()");
}

/**
 * @brief test_compute_eigenvalues()
 */
void test_compute_eigenvalues ()
{
  double eigenvalue;
  const int n = 3;
  std::vector<double> eigenvector(n);
  LAPACKFullMatrix<double> matrix(n);
  matrix(0, 0) = 1.0;
  matrix(0, 1) = 1.0;
  matrix(0, 2) = 2.0;
  matrix(1, 0) = 1.0;
  matrix(1, 1) = 1.0;
  matrix(1, 2) = 2.0;
  matrix(2, 0) = 1.0;
  matrix(2, 1) = 1.0;
  matrix(2, 2) = 3.0;
  compute_max_eig(matrix, eigenvalue, eigenvector);
  AssertRelease(is_similar(eigenvalue, 4.56155281280882),
    "Error 1 in compute_eigenvalues");
  AssertRelease(eigenvector.size() == n, "Error 2 in compute_eigenvalues");
  AssertRelease(is_similar(eigenvector[0], -0.524114),
    "Error 3 in compute_eigenvalues");
  AssertRelease(is_similar(eigenvector[1], -0.524114),
    "Error 4 in compute_eigenvalues");
  AssertRelease(is_similar(eigenvector[2], -0.671273),
    "Error 5 in compute_eigenvalues");
}

/**
 * @brief test_lower_case()
 */
void test_lower_case ()
{
  AssertRelease(lower_case("WORD") == "word", "Error in Test 1");
  AssertRelease(lower_case("word") == "word", "Error in Test 2");
  AssertRelease(lower_case("WoRd") == "word", "Error in Test 3");
  AssertRelease(lower_case("123") == "123", "Error in Test 4");
  AssertRelease(lower_case("Num123NUM") == "num123num", "Error in Test 5");
}

/**
 * @brief test_copy_to
 */
void test_copy_to ()
{
  PETScWrappers::MPI::BlockVector vec1;
  const unsigned int n_blocks = 3;
  const unsigned int n_size_per_block = 2;
  const unsigned int n_size = n_blocks * n_size_per_block;
  vec1.reinit(n_blocks, PETSC_COMM_WORLD, n_size_per_block, n_size_per_block);

  Vec vec2, vec3;
  VecCreateMPI(PETSC_COMM_WORLD, n_size, n_size, &vec2);
  VecCreateMPI(PETSC_COMM_WORLD, n_size, n_size, &vec3);
  VecAssemblyBegin(vec2);
  for (int i = 0; i < static_cast<int>(n_size); ++i)
  {
    double val = static_cast<double>(i);
    VecSetValues(vec2, 1, &i, &val, INSERT_VALUES);
  }
  VecAssemblyEnd(vec2);

  copy_to_BlockVector(vec1, vec2);
  copy_to_Vec(vec3, vec1);
}

/**
 * @brief test_round
 */
void test_round ()
{
  double num = 1.23456789;
  AssertRelease(round(num) == 1.0, "Error in Test 1");
  AssertRelease(round(num, 0) == 1.0, "Error in Test 2");
  AssertRelease(round(num, 1) == 1.2, "Error in Test 3");
  AssertRelease(round(num, 2) == 1.23, "Error in Test 4");
}

/**
 * @brief Unit test of child_pos(), the helper that maps a child cell index to
 *        its position within the parent for 1D, 2D and 3D refinement.
 */
void test_child_pos ()
{
  std::vector<unsigned int> pos;
  std::vector<unsigned int> ref_pos;

  //  child_pos (const unsigned int child,
  //             const unsigned int n_levels,
  //             const unsigned int dim)
  // dim == 1
  const double tol = 1e-4;
  ref_pos =
              { 3 };
  pos = child_pos(3, 3, 1);
  assert_vectors_similar(pos, ref_pos, tol);

  // dim==2
  ref_pos =
              { 0, 0 };
  pos = child_pos(0, 1, 2);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 1, 1 };
  pos = child_pos(3, 1, 2);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 0, 1 };
  pos = child_pos(2, 1, 2);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 2, 1 };
  pos = child_pos(6, 2, 2);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 1, 3 };
  pos = child_pos(11, 2, 2);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 5, 5 };
  pos = child_pos(51, 3, 2);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 1, 6 };
  pos = child_pos(41, 3, 2);
  assert_vectors_similar(pos, ref_pos, tol);

  // dim==3
  ref_pos =
              { 1, 0, 0 };
  pos = child_pos(1, 1, 3);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 0, 1, 1 };
  pos = child_pos(6, 1, 3);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 3, 1, 0 };
  pos = child_pos(11, 2, 3);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 1, 3, 2 };
  pos = child_pos(51, 2, 3);
  assert_vectors_similar(pos, ref_pos, tol);

  ref_pos =
              { 3, 0, 2 };
  pos = child_pos(41, 2, 3);
  assert_vectors_similar(pos, ref_pos, tol);
}

/**
 * @brief Unit test of child_at_face(), which decides whether a given child
 *        cell touches a given face of its parent.
 */
void test_child_at_face ()
{

  // child_at_face ( face, child, n_children, dim)
  // AssertRelease(child_at_face(face, child, n_children, dim) == false);

  // dim=1
  AssertRelease(child_at_face(1, 0, 1, 1) == true, "Failed Test 0");
  AssertRelease(child_at_face(0, 0, 2, 1) == true, "Failed Test 1");
  AssertRelease(child_at_face(1, 0, 8, 1) == false, "Failed Test 2");

  // dim=2
  AssertRelease(child_at_face(1, 56, 64, 2) == false, "Failed Test 3");
  AssertRelease(child_at_face(0, 0, 4, 2) == true, "Failed Test 4");
  AssertRelease(child_at_face(2, 20, 64, 2) == true, "Failed Test 5");
  AssertRelease(child_at_face(3, 20, 64, 2) == false, "Failed Test 6");
  AssertRelease(child_at_face(3, 46, 64, 2) == true, "Failed Test 7");

  // dim=3
  AssertRelease(child_at_face(0, 0, 8, 3) == true, "Failed Test 8");
  AssertRelease(child_at_face(3, 2, 8, 3) == true, "Failed Test 9");

  AssertRelease(child_at_face(5, 3, 8, 3) == false, "Failed Test 10");
  AssertRelease(child_at_face(4, 20, 64, 3) == false, "Failed Test 11");
  AssertRelease(child_at_face(3, 8, 64, 3) == false, "Failed Test 12");
  AssertRelease(child_at_face(1, 57, 64, 3) == true, "Failed Test 13");
  AssertRelease(child_at_face(5, 55, 64, 3) == true, "Failed Test 14");

}

/**
 * @brief run_tests_utils
 */
void run_tests_utils ()
{
  std::cout << "Unit Testing utils..." << std::flush;

  test_sum_vector();
  test_compute_eigenvalues();
  test_lower_case();
  test_round();
  test_copy_to();
  test_child_pos();
  test_child_at_face();

  std::cout << " Passed!" << std::endl;
}

/**
 * @brief Run a ROM_Static problem end to end and check the reduced model
 *        against the full order one.
 *
 * This replaces a commented-out run_test_static_rom() that reached inside
 * ROMKinetics to rebuild a basis by hand. ROMStatic already solves N_Test
 * randomly perturbed configurations with both models and measures the gap, so
 * the test only has to assert that the gap stays small.
 */
void test_rom_static (const std::string &input_file,
  const double max_delta_keff_pcm,
  const double max_rms_phi)
{
  std::cout << "ROM sta. " << input_file << " " << std::flush;

  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist: " + input_file);
  prm.parse_input(input_file);

  AssertRelease(prm.get_bool("ROM_Static"),
    "test_rom_static needs ROM_Static = true in " + input_file);

  const int dim = prm.get_integer("Dimension");
  const int fe_degree = prm.get_integer("FE_Degree");
  std::string transport = prm.get("Transport_Appr");
  lower_case(transport);
  AssertRelease(transport == "diffusion",
    "test_rom_static handles Transport_Appr = Diffusion, not " + transport);
  AssertRelease(dim == 1,
    "test_rom_static is instantiated for dim 1 only");

  double delta_keff_pcm = 0.0, rms_phi_percent = 0.0;
  if (fe_degree == 1)
  {
    StaticDiffusion<1, 1> static_prob(prm, input_file, false, true);
    ROMStatic<1, 1> rom_prob(prm, static_prob, false, true);
    delta_keff_pcm = rom_prob.max_delta_keff_pcm;
    rms_phi_percent = rom_prob.max_rms_phi_percent;
  }
  else if (fe_degree == 2)
  {
    StaticDiffusion<1, 2> static_prob(prm, input_file, false, true);
    ROMStatic<1, 2> rom_prob(prm, static_prob, false, true);
    delta_keff_pcm = rom_prob.max_delta_keff_pcm;
    rms_phi_percent = rom_prob.max_rms_phi_percent;
  }
  else if (fe_degree == 3)
  {
    StaticDiffusion<1, 3> static_prob(prm, input_file, false, true);
    ROMStatic<1, 3> rom_prob(prm, static_prob, false, true);
    delta_keff_pcm = rom_prob.max_delta_keff_pcm;
    rms_phi_percent = rom_prob.max_rms_phi_percent;
  }
  else
    AssertRelease(false, "test_rom_static: FE_Degree 1 to 3 only");

  AssertRelease(delta_keff_pcm < max_delta_keff_pcm,
    "  Error solving test " + input_file + '\n'
    + "  The ROM k-effective is " + num_to_str(delta_keff_pcm)
    + " pcm away from the full order one, more than the "
    + num_to_str(max_delta_keff_pcm) + " pcm allowed.");

  AssertRelease(rms_phi_percent < max_rms_phi,
    "  Error solving test " + input_file + '\n'
    + "  The ROM flux is " + num_to_str(rms_phi_percent)
    + " % away from the full order one, more than the "
    + num_to_str(max_rms_phi) + " % allowed.");

  std::cout << " Passed!" << std::endl;
}

/**
 *  @brief Run a static 1D problem with FE_Degree 3 whose Output_Filename lies
 *  in a subfolder of folder, after removing folder. The problem must create the
 *  folders and write its first eigenvalue, keff, in the output file.
 */
void test_output_folder (const std::string &input_file,
  const std::string &folder,
  const double keff,
  const double tol)
{
  std::cout << "Output folder... " << input_file << " " << std::flush;

  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.prm  option");
  prm.parse_input(input_file);
  AssertRelease(prm.get_integer("Dimension") == 1
                and prm.get_integer("FE_Degree") == 3,
    "Dimension or FE_Degree of " + input_file + " does not match the test");
  const std::string out_file = prm.get("Output_Filename");
  AssertRelease(out_file.compare(0, folder.size() + 1, folder + "/") == 0
                and out_file.find('/', folder.size() + 1) != std::string::npos,
    "Output_Filename of " + input_file + " is not in a subfolder of " + folder);
  std::filesystem::remove_all(folder);
  AssertRelease(not std::filesystem::exists(folder),
    "The folder " + folder + " could not be removed");

  std::string transport = prm.get("Transport_Appr");
  lower_case(transport);
  if (transport == "diffusion")
  {
    StaticDiffusion<1, 3> problem(prm, input_file, false, true);
  }
  else if (transport == "spn")
  {
    StaticSPN<1, 3> problem(prm, input_file, false, true);
  }
  else if (transport == "sdpn")
  {
    StaticSDPN<1, 3> problem(prm, input_file, false, true);
  }
  else if (transport == "full_spn")
  {
    StaticFullSPN<1, 3> problem(prm, input_file, false, true);
  }
  else
    AssertRelease(false, "Transport_Appr of " + input_file + " is not tested");

  AssertRelease(fexists(out_file),
    "  Error solving test " + input_file + '\n' + "  Output file " + out_file
    + " was not written.");
  std::vector<double> eigenvalues;
  parse_vector_in_file(out_file, "The Eigenvalues are:", eigenvalues, 1, 1);
  std::ostringstream message;
  message << std::setprecision(12) << "  Error solving test " << input_file
          << '\n' << "  Eigenvalue in " << out_file << ": " << eigenvalues[0]
          << " and it should be " << keff << '.';
  AssertRelease(is_similar(eigenvalues[0], keff, tol), message.str());
  std::cout << " Passed!" << std::endl;
}

/**
 * @brief Run a 1D SPN time dependent problem (FE_Degree 2) and check the last
 * power. With full_matrixfree_time, the time steps use the full_matrixfree
 * time operator and the diagonal preconditioner.
 */
void test_power_evolution_spn (const std::string &input_file,
  const double ref_power,
  const double tol,
  const bool full_matrixfree_time)
{
  std::cout << "Trans SPN ... " << input_file
            << (full_matrixfree_time ? " (full_matrixfree) " : " ")
            << std::flush;
  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.prm  option");
  prm.parse_input(input_file);
  AssertRelease(prm.get_integer("Dimension") == 1
                and prm.get_integer("FE_Degree") == 2,
    "Dimension or FE_Degree of " + input_file + " does not match the test");

  // Set print_timefile and the time operator here through the command line
  // and restore the values given there
  const unsigned int n_options = full_matrixfree_time ? 3 : 1;
  const std::string options[3] = { "-print_timefile", "-matrixfree_type_time",
                                   "-init_prec" };
  const std::string values[3] = { "false", "full_matrixfree", "diagonal" };
  std::vector<std::string> given(n_options, "");
  PetscErrorCode ierr;
  for (unsigned int i = 0; i < n_options; ++i)
  {
    get_string_from_options(options[i], given[i]);
    ierr = PetscOptionsSetValue(NULL, options[i].c_str(), values[i].c_str());
    AssertRelease(ierr == 0, "Error setting " + options[i]);
  }
  double last_power;
  {
    StaticSPN<1, 2> static_prob(prm, input_file, false, true);
    TimeNeutronSPN<1, 2> time_pro(prm, static_prob, false, true);
    last_power = time_pro.power_vector.back();
  }
  for (unsigned int i = 0; i < n_options; ++i)
  {
    if (given[i].empty())
      ierr = PetscOptionsClearValue(NULL, options[i].c_str());
    else
      ierr = PetscOptionsSetValue(NULL, options[i].c_str(), given[i].c_str());
    AssertRelease(ierr == 0, "Error restoring " + options[i]);
  }

  std::ostringstream message;
  message << std::setprecision(12) << "  Error solving test " << input_file
          << '\n' << "  Last power:  " << last_power << " and it should be "
          << ref_power << '.';
  AssertRelease(is_similar(last_power, ref_power, tol), message.str());
  std::cout << " Passed!" << std::endl;
}

/**
 * @brief Run a ROM_Noise problem and check the reduced model against the full
 *        order one.
 */
void test_rom_noise (const std::string &input_file,
  const double max_rel_error,
  const double max_affine_check)
{
  std::cout << "ROM noise " << input_file << " " << std::flush;

  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist: " + input_file);
  prm.parse_input(input_file);

  AssertRelease(prm.get_bool("ROM_Noise"),
    "test_rom_noise needs ROM_Noise = true in " + input_file);
  const int dim = prm.get_integer("Dimension");
  const int fe_degree = prm.get_integer("FE_Degree");
  AssertRelease((dim == 1 or dim == 2) and fe_degree == 1,
    "test_rom_noise is instantiated for dim 1 and 2, FE_Degree 1 only");
  std::string transport = prm.get("Transport_Appr");
  lower_case(transport);

  double affine_check = 0.0, rel_error = 0.0, source_check = 0.0,
      rel_error_trained = 0.0;
  if (transport == "diffusion" and dim == 1)
  {
    StaticDiffusion<1, 1> static_prob(prm, input_file, false, true);
    ROMNoise<1, 1> rom_prob(prm, static_prob, false, true);
    affine_check = rom_prob.affine_check;
    rel_error = rom_prob.max_rel_error;
    source_check = rom_prob.source_check;
    rel_error_trained = rom_prob.max_rel_error_trained;
  }
  else if (transport == "diffusion" and dim == 2)
  {
    StaticDiffusion<2, 1> static_prob(prm, input_file, false, true);
    ROMNoise<2, 1> rom_prob(prm, static_prob, false, true);
    affine_check = rom_prob.affine_check;
    rel_error = rom_prob.max_rel_error;
    source_check = rom_prob.source_check;
    rel_error_trained = rom_prob.max_rel_error_trained;
  }
  else if (transport == "spn" and dim == 1)
  {
    StaticSPN<1, 1> static_prob(prm, input_file, false, true);
    ROMNoise<1, 1> rom_prob(prm, static_prob, false, true);
    affine_check = rom_prob.affine_check;
    rel_error = rom_prob.max_rel_error;
  }
  else
    AssertRelease(false, "test_rom_noise handles Diffusion in 1D and 2D and SPN"
      " in 1D, not " + transport + " in " + num_to_str(dim) + "D");

  AssertRelease(affine_check < max_affine_check,
    "  Error solving test " + input_file + '\n'
    + "  The affine reduced operator is " + num_to_str(affine_check)
    + " away from the projection of A(omega).");
  AssertRelease(rel_error < max_rel_error,
    "  Error solving test " + input_file + '\n'
    + "  The reduced noise is " + num_to_str(rel_error)
    + " away from the full order one, more than the "
    + num_to_str(max_rel_error) + " allowed.");

  // Sources per assembly: they must add up to the source the noise solver
  // builds for the whole perturbation, and a training point is a snapshot the
  // basis holds exactly
  const std::string parameter = prm.get("ROM_Noise_Parameter");
  if (parameter != "frequency" or prm.get("ROM_Perturbed_Assembly") != "")
    AssertRelease(source_check < 1e-12,
      "  Error solving test " + input_file + '\n'
      + "  The assembly sources add up to " + num_to_str(source_check)
      + " away from the source of the whole perturbation.");
  if (parameter != "frequency")
    AssertRelease(rel_error_trained < 1e-8,
      "  Error solving test " + input_file + '\n'
      + "  The reduced model reproduces its training points only to "
      + num_to_str(rel_error_trained) + ".");

  std::cout << " Passed!" << std::endl;
}

/**
 *  @brief Test the zero-flux faces of a static 1D Full SPN problem through the
 *  .vtk output of the run of input_file just made (Output_Flag true): in every
 *  mode and group, the nodal flux phi_g<g>_eig_<m> at a face with boundary
 *  condition 0 must be at most tol times the largest absolute flux of the mode
 *  in any group. The .vtk file is removed after it is read, so that every call
 *  needs a new run.
 */
void test_full_spn_zero_flux_faces (const std::string &input_file,
  const double tol)
{
  std::cout << "Full SPN zero-flux faces... " << input_file << std::flush;

  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist\n Use -f input_file.prm  option");
  prm.parse_input(input_file);
  std::string transport = prm.get("Transport_Appr");
  lower_case(transport);
  AssertRelease(prm.get_integer("Dimension") == 1 and transport == "full_spn"
                and prm.get_bool("Output_Flag"),
    "The test needs a 1D Full_SPN input with Output_Flag true: " + input_file);

  std::vector<unsigned int> bcs;
  std::istringstream bc_stream(prm.get("Boundary_Conditions"));
  unsigned int code;
  while (bc_stream >> code)
    bcs.push_back(code);
  AssertRelease(bcs.size() == 2 and (bcs[0] == 0 or bcs[1] == 0),
    "The test needs a face with boundary condition 0: " + input_file);

  // x of every point; the left face (0) has the smallest, the right face (1)
  // the largest
  const std::string vtk_file = prm.get("Output_Filename") + ".vtk";
  std::ifstream points_input(vtk_file.c_str(), std::ios::in);
  std::string word;
  while (points_input >> word and word != "POINTS")
    continue;
  unsigned int n_points = 0;
  points_input >> n_points >> word;
  std::vector<double> x(n_points);
  double y, z;
  for (unsigned int i = 0; i < n_points; i++)
    points_input >> x[i] >> y >> z;
  AssertRelease(not points_input.fail() and n_points > 1,
    "Points not found in " + vtk_file);
  double x_face[2] = { x[0], x[0] };
  for (unsigned int i = 0; i < n_points; i++)
  {
    x_face[0] = std::min(x_face[0], x[i]);
    x_face[1] = std::max(x_face[1], x[i]);
  }

  const unsigned int n_eigenvalues = prm.get_integer("N_Eigenvalues");
  for (unsigned int eig = 1; eig <= n_eigenvalues; eig++)
  {
    // Nodal flux of every group in the mode, and its largest absolute value
    std::vector<std::vector<double> > phi;
    double max_phi = 0.0;
    for (unsigned int g = 1;; g++)
    {
      const std::string name = "phi_g" + num_to_str(g) + "_eig_"
                               + num_to_str(eig);
      std::ifstream input(vtk_file.c_str(), std::ios::in);
      std::string line;
      while (getline(input, line) and line != "SCALARS " + name + " double 1")
        continue;
      if (not input)
      {
        AssertRelease(g > 1, "Field " + name + " not found in " + vtk_file);
        break;
      }
      getline(input, line); // LOOKUP_TABLE default
      phi.push_back(std::vector<double>(n_points));
      for (unsigned int i = 0; i < n_points; i++)
      {
        input >> phi.back()[i];
        max_phi = std::max(max_phi, std::abs(phi.back()[i]));
      }
      AssertRelease(not input.fail(),
        "Field " + name + " of " + vtk_file + " is too short");
    }
    AssertRelease(max_phi > 0.0, "Zero flux in " + vtk_file);

    for (unsigned int g = 0; g < phi.size(); g++)
      for (unsigned int f = 0; f < 2; f++)
        for (unsigned int i = 0; i < n_points; i++)
          if (bcs[f] == 0 and x[i] == x_face[f])
            AssertRelease(std::abs(phi[g][i]) <= tol * max_phi,
              "  Error solving test " + input_file + '\n' + "  Mode "
              + num_to_str(eig) + ", group " + num_to_str(g + 1) + ": flux "
              + num_to_str(phi[g][i]) + " at the zero-flux face x = "
              + num_to_str(x[i]) + " and it should be 0 (largest flux of the "
              + "mode " + num_to_str(max_phi) + ").");
  }
  std::remove(vtk_file.c_str());

  std::cout << " Passed!" << std::endl;
}
/**
 * @brief Run a ROM_Transient problem end to end and compare its power against
 *        a recorded reference.
 *
 * Nothing else covers the reduced-order transient: the ROM unit tests only
 * exercise the basis construction in rom_utils.cc, and the two tests that used
 * to live here (run_test_rom_LUPOD_1 and _2) were commented out and read
 * ROMKinetics internals rather than its answer.
 */
void test_rom_power_evolution (const std::string &input_file,
  const std::vector<double> &ref_power,
  const double tol)
{
  std::cout << "ROM tra. " << input_file << " " << std::flush;

  ParameterHandler prm;
  prm_declare_entries(prm);
  AssertRelease(fexists(input_file),
    "ERROR!: Input File .prm Does NOT exist: " + input_file);
  prm.parse_input(input_file);

  AssertRelease(prm.get_bool("ROM_Transient"),
    "test_rom_power_evolution needs ROM_Transient = true in " + input_file);

  const int dim = prm.get_integer("Dimension");
  const int fe_degree = prm.get_integer("FE_Degree");
  std::string transport = prm.get("Transport_Appr");
  lower_case(transport);
  AssertRelease(transport == "diffusion",
    "test_rom_power_evolution handles Transport_Appr = Diffusion, not "
      + transport);
  AssertRelease(dim == 3 and fe_degree == 1,
    "test_rom_power_evolution is instantiated for dim 3 and FE_Degree 1 only");

  StaticDiffusion<3, 1> static_prob(prm, input_file, false, true);
  ROMKinetics<3, 1> rom_prob(prm, static_prob, false, true);

  assert_vectors_similar(rom_prob.power_vector, ref_power, tol);

  std::cout << " Passed!" << std::endl;
}

