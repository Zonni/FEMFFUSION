/**
 * @file   test.cc
 * @brief  Implementation some tests. Execute them with ./femffusion -t
 */
#include <deal.II/base/parameter_handler.h>
#include <math.h>
#include <cstdlib>
#include <sys/wait.h>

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
  // TEST 1D_hom_slab_10cm
  input_file = "test/1D_hom_slab_10cm/1D_hom_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/1D_hom_slab_10cm/1D_hom_zeroflux.prm";
  test_keff_problem(input_file, 1.88113);

  input_file = "test/1D_hom_slab_10cm/1D_hom_vacuum.prm";
  test_keff_problem(input_file, 1.98917);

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
  // TEST 1D_hom_slab_2g_2cm
  input_file = "test/1D_hom_slab_2g_2cm/1D_hom_zerocurrent.prm";
  test_keff_problem(input_file, 2.5);

  input_file = "test/1D_hom_slab_2g_2cm/1D_hom_zeroflux.prm";
  test_keff_problem(input_file, 0.271012);

  input_file = "test/1D_hom_slab_2g_2cm/1D_hom_vacuum.prm";
  test_keff_problem(input_file, 0.587489);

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
  double power_read_xs[] =
                             { 9.9873029078e-01, 1.0148957081e+00,
                               1.0338997645e+00, 1.0547145696e+00,
                               1.0774118141e+00, 1.1021913018e+00,
                               1.1292980892e+00, 1.1590216086e+00,
                               1.1917042108e+00, 1.2277529903e+00,
                               1.2676551016e+00 };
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

  input_file = "test/3D_structured/assembly.prm";
  test_keff_problem(input_file, 0.117764);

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
  // 1D SPN Noise
  // --------------------------------------------------------------- //
  // One group. Every Gauss-Seidel preconditioner is ill-posed here, because the
  // real diagonal block it inverts is the critical operator itself; the solver
  // falls back to block_jacobi and says so. This case was commented out as
  // "Not converged".
  input_file = "test/1D_noise_SPN_1g/1D_noise_diffusion.prm";
  test_noise_problem(input_file, 26.0953);
  input_file = "test/1D_noise_SPN_1g/1D_noise_sp1.prm";
  test_noise_problem(input_file, 26.095597);
  input_file = "test/1D_noise_SPN_1g/1D_noise_fsp1.prm";
  test_noise_problem(input_file, 28.2524);

  input_file = "test/1D_noise_SPN/1D_noise_diffusion.prm";
  test_noise_problem(input_file, 0.343722);
  // 0.342197 is what the assembled operator gives, and now the default one too.
  // The matrix-free one used to give 0.338155: it added the Marshak boundary
  // term twice to the diagonal blocks and left it out of the coupling between
  // moments. The absolute tolerance of 1e-2 hid that.
  input_file = "test/1D_noise_SPN/1D_noise_sp3.prm";
  test_noise_problem(input_file, 0.342197, 1e-5);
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
  // preconditioner the SPN solver used to discard.
  double power_7_groups_Sp3[] =
                                  { 0.99999999788, 1.0138235555, 1.0287192337,
                                    1.0441494604,
                                    1.0601130021, 1.0766344397, 1.0937411667,
                                    1.1114624634,
                                    1.1298296061, 1.1488760327, 1.1686375304 };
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
  // The tolerance is tight because the run does not depend on what ran before
  // it in the same process: ROMKinetics::delta_t is initialised before run()
  // reads it. It was not, and through -t the trajectory used to drift from the
  // standalone one by up to 1.3e-4.
  double power_rom[] =
                         {
                           1.0000000000e+00, 1.0004043709e+00, 1.0008585218e+00,
                           1.0013205520e+00, 1.0017857197e+00, 1.0022534645e+00,
                           1.0027237136e+00, 1.0031964435e+00, 1.0036716432e+00,
                           1.0041493077e+00, 1.0046294107e+00, 1.0051119512e+00,
                           1.0055969079e+00, 1.0060842816e+00, 1.0065740656e+00,
                           1.0070662199e+00, 1.0075607752e+00, 1.0080576903e+00,
                           1.0085569772e+00, 1.0090586091e+00, 1.0095625936e+00,
                           1.0100689128e+00, 1.0105775648e+00, 1.0110885455e+00,
                           1.0116018327e+00, 1.0121174247e+00, 1.0126353247e+00,
                           1.0131555264e+00, 1.0136780101e+00, 1.0142027797e+00,
                           1.0147298333e+00, 1.0152591509e+00, 1.0157907438e+00,
                           1.0163245880e+00, 1.0168606969e+00, 1.0173990465e+00,
                           1.0179396654e+00, 1.0184825181e+00, 1.0190276072e+00,
                           1.0195749588e+00, 1.0201245206e+00, 1.0206763070e+00,
                           1.0212303314e+00, 1.0217865782e+00, 1.0223450593e+00,
                           1.0229057422e+00, 1.0234686535e+00, 1.0240337681e+00,
                           1.0246011127e+00, 1.0251706399e+00, 1.0257423833e+00,
                           1.0263163479e+00, 1.0268925131e+00, 1.0274708677e+00,
                           1.0280514325e+00, 1.0286341968e+00, 1.0292191609e+00,
                           1.0298063309e+00, 1.0303956682e+00, 1.0309872257e+00,
                           1.0315809670e+00, 1.0321769256e+00, 1.0327750530e+00,
                           1.0333753955e+00, 1.0339779197e+00, 1.0345826468e+00,
                           1.0351895689e+00, 1.0357986652e+00, 1.0364099686e+00,
                           1.0370234630e+00, 1.0376391506e+00, 1.0382570439e+00,
                           1.0388771187e+00, 1.0394994025e+00, 1.0401238813e+00,
                           1.0407505513e+00, 1.0413794206e+00, 1.0420105043e+00,
                           1.0426437698e+00, 1.0432792506e+00, 1.0439169154e+00,
                           1.0445568063e+00, 1.0451988761e+00, 1.0458431815e+00,
                           1.0464896919e+00, 1.0471384141e+00, 1.0477893389e+00,
                           1.0484424752e+00, 1.0490978296e+00, 1.0497553908e+00,
                           1.0504151719e+00, 1.0510771718e+00, 1.0517414203e+00,
                           1.0524078989e+00, 1.0530765667e+00, 1.0537474909e+00,
                           1.0544206442e+00, 1.0550960260e+00, 1.0557736444e+00,
                           1.0564534715e+00, 1.0571355925e+00 };
  std::vector<double> power_rom_langenbuch(power_rom,
    power_rom + sizeof(power_rom) / sizeof(double));

  input_file = "test/3D_Langenbuch/3D_Langenbuch_rom_rods.prm";
  test_rom_power_evolution(input_file, power_rom_langenbuch, 1e-8);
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
  /* ------------------------ SDPN ------------------------ */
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
    else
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
 * @brief
 */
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

  const std::string log_file = out_file + ".mpirun.log";
  const std::string command = "/bin/sh -c '" + strip_mpi_env
                              + "exec timeout -k 10 "
                              + num_to_str(timeout_seconds)
                              + " mpirun --oversubscribe -n "
                              + num_to_str(n_procs)
                              + " ./femffusion.exe -f " + input_file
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

