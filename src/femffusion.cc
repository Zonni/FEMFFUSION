/**
 *
 * @file  femfussion.cc
 * @brief Main file of FEMFFUSION.
 *
 */

#include <deal.II/base/parameter_handler.h>
#include <deal.II/lac/petsc_vector.h>

#include "../include/femffusion.h"
#include "../include/static_diffusion.h"
#include "../include/static_spn.h"
#include "../include/static_sdpn.h"
#include "../include/test.h"
#include "../include/performance.h"
#include "../include/noise/noise_diffusion.h"
#include "../include/noise/noise_spn.h"
#include "../include/noise/noise_full_spn.h"
#include "../include/time_computation.h"
#include "../include/time_computation_spn.h"
#include "../include/rom/rom_kinetics.h"
#include "../include/rom/rom_static.h"
#include "../include/rom/rom_noise.h"

#include <cstdlib>
#include <omp.h>

// Weak symbol for OpenBLAS thread control. The pthreads build of OpenBLAS
// (Ubuntu default) ignores OMP_NUM_THREADS and requires this call directly.
extern "C" void openblas_set_num_threads (int) __attribute__((weak));

/**
 * Print the FEMFFUSION logo.
 */
void print_logo (std::ostream &out)
{
  out << "\n";
  out << "      ___  ___  _   _  ___  ___  _ _  __  _  _  _  _ \n";
  out << "     | __|| __|| \\_/ || __|| __|| | |/ _|| |/ \\| \\| |\n";
  out << "     | _| | _| | \\_/ || _| | _| | U |\\_ \\| ( o ) \\\\ |\n";
  out << "     |_|  |___||_| |_||_|  |_|  |___||__/|_|\\_/|_|\\_|\n";
  out << "\n";
  out << "                  VERSION   1.0               \n";
  out << "\n";
}

/**
 *  Declare all the entries defined in the prm file.
 */
void prm_declare_entries (ParameterHandler &prm)
{
  prm.declare_entry("Dimension", "3", Patterns::Integer(1, 3),
    "Dimension of the problem (1, 2 or 3)");
  prm.declare_entry("N_Eigenvalues", "1", Patterns::Integer(1, 50),
    "Number of eigenvalues computed");
  prm.declare_entry("N_Refinements", "0", Patterns::Integer(0, 10),
    "Number cell refinements performed");
  prm.declare_entry("N_Refs_Radial", "0", Patterns::Integer(0, 10),
    "Number radial refinements performed");
  prm.declare_entry("N_Refs_Axial", "0", Patterns::Integer(0, 10),
    "Number axial refinements performed");
  prm.declare_entry("FE_Degree", "3", Patterns::Integer(1, 5),
    "Finite element degree");

  prm.declare_entry("Mapping_Degree", "1", Patterns::Integer(1, 3),
    "Degree of the geometric mapping. 1 draws every cell with straight edges,\n"
    "the historical behaviour. Above 1 the fuel boundary of a Composed pin is\n"
    "drawn as a polynomial curve of this degree, and the pin radius is\n"
    "corrected so that the discretised fuel area still equals pi*r^2.");

  // Other Transport approximations
  prm.declare_entry("Transport_Appr", "Diffusion",
    Patterns::Selection("Diffusion | SPN | Full_SPN | SDPN"),
    "Transport Approximation used (Diffusion | SPN | Full_SPN | SDPN)");
  prm.declare_entry("SPDN_Type", "Damian", Patterns::Selection("Damian | Nazari"),
    "SDPN Type (Damian | Nazari)");
  prm.declare_entry("N_SPN", "3", Patterns::Integer(1, 7),
    "Order N of the approximation: 1, 3, 5 or 7 for SPN; 1, 2 or 3 for SDPN");

  // Geometry
  prm.declare_entry("Geometry_Type", "Rectangular",
    Patterns::Selection(
      "Rectangular | Hexagonal | Unstructured | Composed"),
    "Grid Type (Rectangular | Hexagonal | Unstructured | Composed)");
  prm.declare_entry("Mesh_Filename", "no.msh", Patterns::FileName(),
    ".msh File where it is the 2d mesh.");
  prm.declare_entry("Geometry_Filename", "", Patterns::FileName(),
    ".xml File where it is declared the mesh in a dream way");
  prm.declare_entry("Mesh_Size", "", Patterns::Anything(),
    "Number of cells per dimension");
  prm.declare_entry("Cell_Pitch_x", " ", Patterns::Anything(),
    "Pitch of the cells in x dimension");
  prm.declare_entry("Cell_Pitch_y", "", Patterns::Anything(),
    "Pitch of the cells in y dimension");
  prm.declare_entry("Cell_Pitch_z", "", Patterns::Anything(),
    "Pitch of the cells in z dimension");
  prm.declare_entry("Geometry_Points", "", Patterns::Anything(),
    "Set the first and last existing cell every row in the reactor plant");
  prm.declare_entry("Geometry_Matrix", "", Patterns::Anything(),
    "Declare the geometry of a the reactor \n"
      " Set a matrix where, 0 means no materials, 1 nuclear fuel and 2 reflector");
  prm.declare_entry("Boundary_Conditions", "", Patterns::Anything(),
    "Rectangular: one code per face, in the order x min (LEFT), x max (RIGHT),\n"
      " y min (BOTTOM), y max (TOP), z min (FRONT), z max (BACK).\n"
      "Hexagonal and Unstructured: one code per boundary indicator of the mesh\n"
      " file, starting at indicator 0; a mesh extruded to 3D has indicator 1 on\n"
      " all outer faces, so only the second code acts.\n"
      "Composed: set in the geometry file.\n"
      "(0 Zero flux) (1 Zero current, symmetry) (2 Vacuum, Marshak)\n"
      " (>= 3 Albedo, set code - 3 of Albedo_Factors)");
  prm.declare_entry("Albedo_Factors", "", Patterns::Anything(),
    "Albedo factors alpha for faces with Boundary_Conditions code >= 3, as used\n"
      " by Diffusion (other approximations are not described here): one value per\n"
      " energy group in each set (code 3 is set 0), and the face condition\n"
      " -D n.grad(phi_g) = alpha phi_g (alpha = 0.5: code 2 vacuum)");
  prm.declare_entry("Refinement_Model", "local", Patterns::Anything(),
    "Refinement model for the Composed geometry case, available options are\n"
      "Local | Uniform");

  // Static
  prm.declare_entry("Spatial_Modes", "lambda",
    Patterns::Selection("lambda | alpha | gamma"),
    "Type of modes equation: lambda, alpha or gamma (alpha and gamma are\n"
    "Diffusion only)");

  // Output
  prm.declare_entry("Output_Filename", "out", Patterns::FileName(),
    "Filename where will be written the output");
  prm.declare_entry("Output_Flag", "false", Patterns::Bool(),
    "True/false - Make a .vtk file with the output ");
  prm.declare_entry("Print_Grid_Flag", "false", Patterns::Bool(),
    "True/false - Print the grid");
  prm.declare_entry("Out_Refinements", "1", Patterns::Integer(),
    "Number of Refinements per cell in the .vtk output");
  prm.declare_entry("Out_Interval", "1", Patterns::Integer(),
    "Every this number of steps we will create a .vtk file");
  prm.declare_entry("Output_To_Noise", "false", Patterns::Bool(),
    "True/false - Output static values to noise");

  // Time Step
  // Time_Delta and Time_End are declared with the rest of the time domain
  // options below. Time_Step used to be declared here and read nowhere, and
  // Time_End was declared twice, the second one silently winning.
  prm.declare_entry("Transient", "false", Patterns::Bool(),
    "True/false - Compute the time-dependent computation");

  // Solver Options
  prm.declare_entry("Solver_Type", "bifpam",
    Patterns::Selection(
      "power_it | bifpam | slepc_2g | gd | newton | hybrid"),
    "Solver Type (power_it | bifpam | slepc_2g | gd | newton | hybrid)");
  prm.declare_entry("Precond_Type", "default",
    Patterns::Selection(
      "default | gs-cgilu | gs-cgamg | gs-cgcheb | gs-preconly | gmresnone"),
    "Preconditioner for the within-group solves inside the eigenvalue solver.\n"
    "  default   picks gs-cgilu, or gs-cgcheb when Matrix_Free_Type is\n"
    "            full_matrixfree\n"
    "  gs-cgamg  algebraic multigrid per group; much faster where the blocks\n"
    "            are hard, such as the pin-level multigroup cases, and slower\n"
    "            where they are not");

  prm.declare_entry("EPS_Tolerance", "1e-7", Patterns::Double(),
    "Relative tolerance of the Eigenvalue problem solver");
  prm.declare_entry("KSP_Tolerance", "1e-9", Patterns::Double(),
    "Relative tolerance of the linear system solver");
  prm.declare_entry("Static_KSP_Tolerance", "false", Patterns::Bool(),
    "True/false - Use an static tolerance for the associated linear systems");
  prm.declare_entry("Adjoint", "false", Patterns::Bool(),
    "True/false - Do the adjoint problem");
  prm.declare_entry("Matrix_Free_Type", "non_diagonal",
    Patterns::Selection(
      "full_allocated | non_diagonal | full_matrixfree"),
    "Type of the matrix-free methodology employed (full_allocated | non_diagonal | full_matrixfree)");
  prm.declare_entry("P_Init", "true", Patterns::Bool(),
    "True/false - Use FE_Degree=1 Initialization");

  // Cross Sections
  prm.declare_entry("XSEC_Type", "XS2G",
    Patterns::Selection("XS2G | XSEC | XML | Valkin"),
    "XS type file defined (XS2G | XSEC | XML | Valkin)");
  prm.declare_entry("XSECS_Filename", "XSECS", Patterns::FileName(),
    "Filename where it is stored the material cross section");
  prm.declare_entry("Energy_Groups", "2", Patterns::Integer(1, 120),
    "Set the number of neutron energy groups defined in the calculation");
  prm.declare_entry("Precursors_Flag", "true", Patterns::Bool(),
    "true/false - Select if it is considered the precursors");
  prm.declare_entry("PREC_Filename", "none", Patterns::FileName(),
    "Filename where it is stored the precursors data");

  // Frequency Domain Noise Calculation
  prm.declare_entry("Noise_Calculation", "false", Patterns::Bool(),
    "True/false - Activate Noise Calculation");
  prm.declare_entry("DS_Filename", "", Patterns::FileName(),
    "Filename where it is stored the perturbation data");
  prm.declare_entry("DYN_Filename", "", Patterns::FileName(),
    "Filename where it is stored some dynamic data");
  prm.declare_entry("RESULTS_Filename", "", Patterns::FileName(),
    "Filename where the output results are stored in a Matlab .mat structure");
  prm.declare_entry("Perturbation_Type", "Cell_Wise",
    Patterns::Selection("Cell_Wise | Borders | BordersHex"),
    " Type of the perturbation (Cell_Wise or Borders)");
  prm.declare_entry("PC_Noise", "gauss_seidel", Patterns::Anything(),
    "Preconditioner used for the noise complex linear system solver");
  prm.declare_entry("KSP_Noise_Tolerance", "1e-6", Patterns::Double(),
    "Relative tolerance of the noise complex linear system solver");
  prm.declare_entry("PC_Noise_Block", "ilu", Patterns::Selection("ilu | amg"),
    "Preconditioner of the one-block solves inside the noise preconditioner. "
    "amg (BoomerAMG) pays off on large blocks, ilu on small ones");
  prm.declare_entry("KSP_Noise_Block_Tolerance", "1e-2", Patterns::Double(),
    "Relative tolerance of the one-block solves inside the noise preconditioner");

  // Time Domain Variables
  prm.declare_entry("Distributed_Time_Scheme", "Implicit-Exponential",
    Patterns::Selection(
      "Implicit-Exponential | Semi-Implicit-Exponential | Semi-Implicit-Euler | Backward-Euler"),
    "Time Scheme used to solve the distributed time equation. Backward-Euler is "
    "implicit Euler on flux and precursors together; Implicit-Exponential "
    "integrates the precursors exactly over the step");
  prm.declare_entry("Time_Delta", "0.01", Patterns::Double(),
    "Delta time of the iteration");
  prm.declare_entry("Time_End", "1.0", Patterns::Double(),
    "Final time of the computation");
  prm.declare_entry("Type_Time_Preconditioner", "fixed",
    Patterns::Selection("fixed | good-broyden | bad-broyden "),
    "Time Preconditioner defined fixed | good-broyden | bad-broyden");
  prm.declare_entry("Initial_Time_Preconditioner", "gs-cgilu",
    Patterns::Selection("gs-cgilu | diagonal | multilevel | chebyshev"),
    "Base preconditioner of the time solver: gs-cgilu (block Gauss-Seidel with\n"
      "CG/ILU block solves) or diagonal. multilevel and chebyshev are refused at\n"
      "run time: their Chebyshev smoother needs a symmetric operator and diverges\n"
      "on the transient one. Pair either with Type_Time_Preconditioner");
  prm.declare_entry("Print_Time_Dependent_Data", "false", Patterns::Bool(),
    "True/ false - Print Radial Output data each time step");

  // Perturbations
  prm.declare_entry("Frequency", "1.0", Patterns::Double(),
    "Frequency of the vibration in Hz");
  prm.declare_entry("Amplitude", "0.0", Patterns::Double(),
    "Amplitude of the Mechanical_Vibration displacement, an absolute amount in cm");
  prm.declare_entry("Amplitudes", "", Patterns::Anything(),
    "Amplitudes of the Sinus perturbation with XS_Name all and of Noise_7g,"
      " absolute amounts in 1/cm");
  prm.declare_entry("Out_Phase", "3.141592653589793", Patterns::Double(),
    "Phase for the out of phase");
  prm.declare_entry("Slope_Up", "0.0", Patterns::Anything(),
    "Slope for the ramp perturbation");
  prm.declare_entry("Slope_Down", "0.0", Patterns::Anything(),
    "Slope for the ramp perturbation");
  prm.declare_entry("Cut_Time", "100.0", Patterns::Anything(),
    "Cut Time for the ramp perturbation");
  prm.declare_entry("Material_Changing", "", Patterns::Anything(),
    "Material where the instability is inserted");
  prm.declare_entry("Group_Changing", "0", Patterns::Integer(),
    "Energy group perturbed (1-based); 0 perturbs all groups");
  prm.declare_entry("XS_Name", "Sigma_f", Patterns::Anything(),
    "Cross Section where the Sigma_f/Sigma_a...");
  prm.declare_entry("Type_Perturbation", "None",
    Patterns::Selection(
      "Flux_Distributed | Single_Material | Out_Of_Phase | Ramp_Two_Mats | Step_Change_Material "
        "| Rods | AECL | Mechanical_Vibration | Read_XS_File | Read_XML_File | C5G7-TD1.1 | Random_XS| None"),
    "What is perturbed: Flux_Distributed | Single_Material | Out_Of_Phase |\n"
    "Ramp_Two_Mats | Step_Change_Material | Rods | AECL | Mechanical_Vibration |\n"
    "Read_XS_File | Read_XML_File | C5G7-TD1.1 | Random_XS | None");
  prm.declare_entry("Perturbation_Function", "Constant",
    Patterns::Selection("Constant | Ramp | Sinus | Ramp_hex | Noise_7g | 1D_UOX_FA"),
    "Time law of the perturbation: Constant, Ramp, Sinus, Ramp_hex, Noise_7g\n"
    "or 1D_UOX_FA");
  prm.declare_entry("Bar_Filename", "no.bar", Patterns::FileName(),
    "Filename where it is defined the movement of the Rods");
  prm.declare_entry("Rod_Cusping_Method", "volhom",
    Patterns::Selection("volhom | fluxwei "),
    "Rod cusping method: volhom or fluxwei");
  // Perturbations -- More
  prm.declare_entry("Vibrating_Material", "0", Patterns::Integer(),
    "Material of the  assembly that is vibrating");
  prm.declare_entry("Static_Position", "", Patterns::Anything(),
    "Static position of the assembly that is vibrating (x_left x_right y_left y_right)");
  prm.declare_entry("Direction", "0", Patterns::Integer(),
    "Direction of the vibration (x=0, y=1, z=2)");
  prm.declare_entry("Read_XS_Filename", " ",
    Patterns::FileName(Patterns::FileName::FileType::input),
    "Filename where the XS of the read_xs_file perturbation.");
  prm.declare_entry("Read_XML_Filename", " ",
    Patterns::FileName(Patterns::FileName::FileType::input),
    "Filename where the XS of the read_xml_file perturbation.");
  prm.declare_entry("XS_Perturbation_Fraction", "0.0", Patterns::Double(),
    "ROM_Static: fraction f; each perturbed cross section x is sampled in\n"
      " [(1 - f) x, (1 + f) x] (IHS_XS snapshots and the N_Test random tests)");

  // Save/Load Time dependent Calculations
  prm.declare_entry("Save_Time", "false", Patterns::Bool(),
    "# True/false - Activate Save_Time");
  prm.declare_entry("Load_Time", "false", Patterns::Bool(),
    "# True/false - Activate Load_Time");
  prm.declare_entry("Reinit_File", "nofile", Patterns::FileName(),
    "# Filename where the reinit is saved/loaded");
  // Save Static Calculation
  prm.declare_entry("Save_Static", "false", Patterns::Bool(),
    "Save_Static");
  prm.declare_entry("STA_Filename", "none.sta", Patterns::FileName(),
    "Load Steady state calculation from a previous one.");

  // ROM variables
  prm.declare_entry("ROM_Static", "false", Patterns::Bool(),
    "# True/false - Activate ROM Static Calculation");
  prm.declare_entry("ROM_Transient", "false", Patterns::Bool(),
    "# True/false - Activate ROM Calculation");
  prm.declare_entry("ROM_Type_Snapshots", "", Patterns::Anything(),
    "Type of Snapshots used in ROM calculation");
  prm.declare_entry("ROM_Time_Break_Snapshots", "", Patterns::Anything(),
    "Time Break of Snapshots used in ROM calculation");
  prm.declare_entry("N_Snapshots", "2", Patterns::Integer(),
    "Number of snapshots for the ROM method");
  prm.declare_entry("N_Test", "50", Patterns::Integer(),
    "Number of test for the Static ROM Method");
  prm.declare_entry("ROM_Slope_Up", "0.0", Patterns::Anything(),
    "Slope for the ramp perturbation");
  prm.declare_entry("ROM_Slope_Down", "0.0", Patterns::Anything(),
    "Slope for the ramp perturbation");
  prm.declare_entry("ROM_Cut_Time", "100.0", Patterns::Anything(),
    "Cut Time for the ramp perturbation");
  prm.declare_entry("ROM_Noise", "false", Patterns::Bool(),
    "# True/false - Reduced-basis model of the diffusion or SPN noise problem over"
    " frequency, measured against full-order solves at N_Test frequencies."
    " Reads the noise input (DS_Filename, DYN_Filename) like Noise_Calculation");
  prm.declare_entry("ROM_Noise_Sampling", "log", Patterns::Anything(),
    "Rules choosing the snapshot frequencies, any of: log chebyshev greedy");
  prm.declare_entry("ROM_Noise_K_List", "2 4 6 8", Patterns::Anything(),
    "Numbers of snapshot frequencies at which the reduced model is measured");
  prm.declare_entry("ROM_Noise_K_Show", "4", Patterns::Integer(1),
    "Number of snapshot frequencies at which the error is written per frequency");
  prm.declare_entry("ROM_Noise_Frequency_Min", "0.01", Patterns::Double(0),
    "Lowest frequency (Hz) of the reduced noise model");
  prm.declare_entry("ROM_Noise_Frequency_Max", "100.0", Patterns::Double(0),
    "Highest frequency (Hz) of the reduced noise model");
  prm.declare_entry("ROM_Noise_N_Train", "200", Patterns::Integer(2),
    "Log-spaced candidate frequencies searched by the greedy rule");
  prm.declare_entry("ROM_Noise_Parameter", "frequency",
    Patterns::Selection("frequency | location | joint"),
    "What the reduced noise model is parametrised by: the frequency, the"
    " fuel assembly the perturbation sits in (at the DYN_Filename frequency),"
    " or both. location and joint are Diffusion only");
  prm.declare_entry("ROM_Perturbed_Assembly", "", Patterns::Anything(),
    "Frequency parameter only: 'row col' of the one assembly whose"
    " perturbation is the source, 1-based on the Geometry_Matrix. Empty takes"
    " the whole perturbation of DS_Filename");
  prm.declare_entry("ROM_Noise_Location_K_List", "8 16 32 64 128 0",
    Patterns::Anything(),
    "location and joint parameters: numbers of training assemblies, chosen by"
    " each rule of ROM_Noise_Location_Sampling; 0 or more than there are"
    " fissile assemblies takes all of them");
  prm.declare_entry("ROM_Noise_Location_Sampling", "lhs greedy",
    Patterns::Anything(),
    "location and joint parameters: rules choosing the training assemblies,"
    " any of: lhs (Latin hypercube on the core, nearest unused assembly),"
    " greedy (largest residual), uniform (evenly spaced)");
  prm.declare_entry("ROM_Noise_Greedy_Batch", "1", Patterns::Integer(1),
    "location and joint parameters: assemblies the greedy adds per step; above"
    " 1 it rebuilds the basis once per batch instead of once per assembly");
  prm.declare_entry("ROM_Noise_N_Test_Locations", "0", Patterns::Integer(0),
    "joint parameter: candidate assemblies the reduced models are measured at,"
    " a seeded random sample; 0 takes all of them");
  prm.declare_entry("ROM_Noise_Joint_K_Freq", "8", Patterns::Integer(1),
    "joint parameter: log-spaced training frequencies at which every training"
    " assembly is solved");
  prm.declare_entry("ROM_Group_Wise", "Monolithic",
    Patterns::Selection("Group_Wise | Monolithic"),
    "Type of Snapshots used in ROM calculation");
  prm.declare_entry("ROM_Banks", "", Patterns::Anything(),
                    "Rod banks for snapshots bank_swept separated by ';'.");
  prm.declare_entry("Delta_Time_Ts_Solver", "0.01", Patterns::Double(),
    "Delta time of the ROM TS time integration");


  // LUPOD
  prm.declare_entry("LUPOD_Type", "POD",
    Patterns::Selection("POD | LUPOD | LUPOD_ext | SOPT | Random | FEM1"),
    "Activate LUPOD or LUPOD_ext techniques to optimize ROM");
  prm.declare_entry("Epsilon_N", "0.0", Patterns::Double(0, 1.0),
    "LUPOD: tolerance of the selection of the retained rows (collocation points)");
  prm.declare_entry("Epsilon_M", "0.0", Patterns::Double(0, 1.0),
    "POD and LUPOD: truncation tolerance of the retained modes.\n"
    "ROM_Noise: relative singular-value cutoff of the basis (0 means 1e-12)");
  prm.declare_entry("N_LUPOD_Points", "0",
    Patterns::Integer(),
    "Number of LUPOD points retained in the cross products");
}

/**
 * @brief Declare prm entries for dynamic file.
 */
void prm_dyn_entries (ParameterHandler &prm)
{
  prm.declare_entry("Neutron_Velocities", "", Patterns::Anything(),
    "Per Group neutron Velocity");
  prm.declare_entry("Frequency", "0.0", Patterns::Double(0.0, 1e6),
    "Frequency of the perturbation and output");
  prm.declare_entry("Lambda_eff", "0.0", Patterns::Anything(),
    "Decay constant of the neutron precursors (1/s): one value, or one per"
    " precursor family");
  prm.declare_entry("Beta_eff", "0.0", Patterns::Anything(),
    "Delayed neutron fraction: one value, or one per precursor family,"
    " listed in the same order as Lambda_eff");
}

/**
 *  Main function.
 */
int main (int argc,
  char **argv)
{
  try
  {
    using namespace dealii;
    deallog.depth_console(0);

    // Disable hwloc's OpenGL plugin: it tries to open an X display during
    // MPI_Init and can hang on Wayland-only sessions (e.g. Ubuntu 26.04).
    setenv("HWLOC_COMPONENTS", "-gl", 0);

    // Default to a single thread to avoid unexpected CPU saturation.
    // Set OMP_NUM_THREADS or OPENBLAS_NUM_THREADS in the environment to use more threads.
    if (getenv("OMP_NUM_THREADS") == nullptr)
      omp_set_num_threads(1);
    // The pthreads build of OpenBLAS (Ubuntu default) ignores OMP_NUM_THREADS.
    if (getenv("OPENBLAS_NUM_THREADS") == nullptr && openblas_set_num_threads != nullptr)
      openblas_set_num_threads(1);

    bool verbose = false;
    bool silent = false;

    // Default input Filename
    std::string input_file = "InputFile.prm";

    // Parse command line in order to find the input_file
    // and remove this option in order not to raise a SLEPC Warning.
    for (int i = 0; i < argc; i++)
    {
      if (!strcmp("-f", argv[i]) or !strcmp("--file", argv[i]))
      {
        if (i + 1 >= argc)
        {
          std::cerr << "ERROR!: " << argv[i] << " needs a file name" << std::endl;
          return 1;
        }
        input_file = argv[i + 1];
        argv[i][0] = 0;
      }
      if (!strcmp("-v", argv[i]) or !strcmp("--verbose", argv[i]))
      {
        verbose = true;
        argv[i][0] = 0;
      }
      if (!strcmp("-s", argv[i]) or !strcmp("--silent", argv[i]))
      {
        silent = true;
        argv[i][0] = 0;
      }
      if (!strcmp("-t", argv[i]) or !strcmp("--test", argv[i]))
      {
        Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
        {
		// Mark -t/--test as used so PETSc does not warn about unused options.
		  PetscBool flg;
		  PetscOptionsHasName(NULL, NULL, "-t", &flg);
		  PetscOptionsHasName(NULL, NULL, "--test", &flg);

          run_tests();
          return 0;
        }
      }
      if (!strcmp("-p", argv[i]) or !strcmp("--performance", argv[i]))
      {
        Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
        {
          run_performance_matmult();
          return 0;
        }
      }
    }

    Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
    {
      if (not silent and Utilities::MPI::this_mpi_process(PETSC_COMM_WORLD) == 0)
        print_logo(std::cout);

      // Check if the input_file exists also in release mode
      if (fexists(input_file) == false)
      {
        if (Utilities::MPI::this_mpi_process(PETSC_COMM_WORLD) == 0)
        {
          std::cout << "ERROR!: Input File .prm Does NOT exist"
                    << std::endl;
          std::cout << "Use -f InputFilename.prm  option "
                    << std::endl;
          // Exit with error
          MPI_Finalize();
          exit(1);
        }
      }

      // ParameterHandler definition. The get of the parameters is done in the
      ParameterHandler prm;
      prm_declare_entries(prm);
      prm.parse_input(input_file);

      // get Dimension and fe_degree of the problem
      int dim = prm.get_integer("Dimension");
      unsigned int fe_degree = prm.get_integer("FE_Degree");
      std::string transport = prm.get("Transport_Appr");
      get_string_from_options("-transport", transport);
      lower_case(transport);
      get_uint_from_options("-fe_degree", fe_degree);

      // Get transient options
      bool transient = prm.get_bool("Transient");
      get_bool_from_options("-transient", transient);

      // Get Noise Calculation
      bool noise = prm.get_bool("Noise_Calculation");

      // Get ROM Calculation
      bool rom_transient = prm.get_bool("ROM_Transient");

      // Get ROM Calculation
      bool rom_static = prm.get_bool("ROM_Static");

      // Reduced model of the noise problem over frequency
      bool rom_noise = prm.get_bool("ROM_Noise");
      AssertRelease(not rom_noise or transport == "diffusion" or transport == "spn",
        "ROM_Noise is implemented for Diffusion and SPN only");
      AssertRelease(not rom_noise or transport == "diffusion"
                    or prm.get("ROM_Noise_Parameter") == "frequency",
        "ROM_Noise_Parameter = location and joint are implemented for Diffusion only");

      // The dispatch below has no branch for anything else, so a bad value
      // used to construct nothing and exit with status 0
      AssertRelease(dim >= 1 and dim <= 3,
        "Spatial dimension not valid,  dim = " + num_to_str(dim));
      AssertRelease(fe_degree >= 1 and fe_degree <= 5,
        "FE_Degree must be between 1 and 5, fe_degree = " + num_to_str(fe_degree));
      AssertRelease(transport == "diffusion" or transport == "spn"
                    or transport == "sdpn" or transport == "full_spn",
        "Transport_Appr must be Diffusion, SPN, SDPN or Full_SPN, not " + transport);

      // The template parameters must be a constant:
      // This way, we ensure the compilation of all the cases
      // and only create/run the good one
      /* ------------------------------------------------------ */
      /* --------------------    Diffusion  ------------------- */
      /* ------------------------------------------------------ */
      if (transport == "diffusion")
      {
        if (dim == 1)
        {
          if (fe_degree == 1)
          {
            StaticDiffusion<1, 1> static_prob(prm, input_file, verbose, silent, false);

            if (transient)
              TimeNeutronDiffusion<1, 1> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 1> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<1, 1> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<1, 1> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<1, 1> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticDiffusion<1, 2> static_prob(prm, input_file, verbose, silent, false);

            if (transient)
              TimeNeutronDiffusion<1, 2> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 2> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<1, 2> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<1, 2> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<1, 2> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticDiffusion<1, 3> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<1, 3> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 3> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<1, 3> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<1, 3> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<1, 3> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticDiffusion<1, 4> static_prob(prm, input_file, verbose, silent, false);

            if (transient)
              TimeNeutronDiffusion<1, 4> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 4> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<1, 4> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<1, 4> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<1, 4> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticDiffusion<1, 5> static_prob(prm, input_file, verbose, silent, false);

            if (transient)
              TimeNeutronDiffusion<1, 5> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 5> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<1, 5> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<1, 5> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<1, 5> rom_pro(prm, static_prob, verbose, silent);
          }
        }
        else if (dim == 2)
        {
          if (fe_degree == 1)
          {
            StaticDiffusion<2, 1> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<2, 1> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 1> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<2, 1> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<2, 1> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<2, 1> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticDiffusion<2, 2> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<2, 2> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 2> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<2, 2> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<2, 2> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<2, 2> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticDiffusion<2, 3> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<2, 3> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 3> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<2, 3> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<2, 3> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<2, 3> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticDiffusion<2, 4> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<2, 4> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 4> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<2, 4> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<2, 4> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<2, 4> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticDiffusion<2, 5> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<2, 5> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 5> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<2, 5> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<2, 5> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<2, 5> rom_pro(prm, static_prob, verbose, silent);
          }
        }
        else if (dim == 3)
        {
          if (fe_degree == 1)
          {
            StaticDiffusion<3, 1> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<3, 1> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 1> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<3, 1> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<3, 1> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<3, 1> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 2)
          {

            StaticDiffusion<3, 2> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<3, 2> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 2> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<3, 2> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<3, 2> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<3, 2> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticDiffusion<3, 3> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<3, 3> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 3> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<3, 3> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<3, 3> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<3, 3> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticDiffusion<3, 4> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<3, 4> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 4> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<3, 4> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<3, 4> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<3, 4> rom_pro(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticDiffusion<3, 5> static_prob(prm, input_file, verbose, silent, false);
            if (transient)
              TimeNeutronDiffusion<3, 5> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 5> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseDiffusion<3, 5> noise_prob(prm, static_prob, verbose, silent);
            else if (rom_transient)
              ROMKinetics<3, 5> rom_pro(prm, static_prob, verbose, silent);
            else if (rom_static)
              ROMStatic<3, 5> rom_pro(prm, static_prob, verbose, silent);
          }
        }
      }
      /* ------------------------------------------------------ */
      /* --------------------    SPN  ------------------------- */
      /* ------------------------------------------------------ */
      if (transport == "spn")
      {
        AssertRelease(rom_static == false, "ROM STATIC not implemented with SPN");
        if (dim == 1)
        {
          if (fe_degree == 1)
          {
            StaticSPN<1, 1> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<1, 1> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 1> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<1, 1> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticSPN<1, 2> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<1, 2> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 2> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<1, 2> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticSPN<1, 3> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<1, 3> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 3> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<1, 3> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticSPN<1, 4> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<1, 4> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 4> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<1, 4> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticSPN<1, 5> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<1, 5> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<1, 5> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<1, 5> noise_prob(prm, static_prob, verbose, silent);
          }
        }
        else if (dim == 2)
        {
          if (fe_degree == 1)
          {
            StaticSPN<2, 1> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<2, 1> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 1> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<2, 1> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticSPN<2, 2> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<2, 2> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 2> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<2, 2> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticSPN<2, 3> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<2, 3> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 3> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<2, 3> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticSPN<2, 4> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<2, 4> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 4> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<2, 4> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticSPN<2, 5> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<2, 5> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<2, 5> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<2, 5> noise_prob(prm, static_prob, verbose, silent);
          }
        }
        else if (dim == 3)
        {
          if (fe_degree == 1)
          {
            StaticSPN<3, 1> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<3, 1> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 1> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<3, 1> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticSPN<3, 2> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<3, 2> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 2> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<3, 2> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticSPN<3, 3> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<3, 3> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 3> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<3, 3> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticSPN<3, 4> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<3, 4> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 4> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<3, 4> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticSPN<3, 5> static_prob(prm, input_file, verbose, silent);
            if (transient)
              TimeNeutronSPN<3, 5> time_pro(prm, static_prob, verbose, silent);
            else if (rom_noise)
              ROMNoise<3, 5> rom_pro(prm, static_prob, verbose, silent);
            else if (noise)
              NoiseSPN<3, 5> noise_prob(prm, static_prob, verbose, silent);
          }
        }
      }
      /* ------------------------------------------------------ */
      /* ---------------  Simplified Double PN  --------------- */
      /* ------------------------------------------------------ */
      if (transport == "sdpn")
      {
        if (dim == 1)
        {
          if (fe_degree == 1)
          {
            StaticSDPN<1, 1> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticSDPN<1, 2> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticSDPN<1, 3> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticSDPN<1, 4> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticSDPN<1, 5> static_prob(prm, input_file, verbose, silent);
          }
        }
        else if (dim == 2)
        {
          if (fe_degree == 1)
          {
            StaticSDPN<2, 1> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticSDPN<2, 2> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticSDPN<2, 3> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticSDPN<2, 4> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticSDPN<2, 5> static_prob(prm, input_file, verbose, silent);
          }
        }
        else if (dim == 3)
        {
          if (fe_degree == 1)
          {
            StaticSDPN<3, 1> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticSDPN<3, 2> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticSDPN<3, 3> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticSDPN<3, 4> static_prob(prm, input_file, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticSDPN<3, 5> static_prob(prm, input_file, verbose, silent);
          }
        }
      }
      /* ----------------------------------------------------- */
      /* -----------------   FULL SPN  ----------------------- */
      /* ----------------------------------------------------- */
      if (transport == "full_spn")
      {
        AssertRelease(transient == false, "Transient in Full_SPN not Implemented yet.");
        if (dim == 1)
        {
          if (fe_degree == 1)
          {
            StaticFullSPN<1, 1> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<1, 1> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticFullSPN<1, 2> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<1, 2> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticFullSPN<1, 3> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<1, 3> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticFullSPN<1, 4> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<1, 4> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticFullSPN<1, 5> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<1, 5> noise_prob(prm, static_prob, verbose, silent);
          }
        }
        else if (dim == 2)
        {
          if (fe_degree == 1)
          {
            StaticFullSPN<2, 1> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<2, 1> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticFullSPN<2, 2> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<2, 2> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticFullSPN<2, 3> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<2, 3> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticFullSPN<2, 4> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<2, 4> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticFullSPN<2, 5> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<2, 5> noise_prob(prm, static_prob, verbose, silent);
          }
        }
        else if (dim == 3)
        {
          if (fe_degree == 1)
          {
            StaticFullSPN<3, 1> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<3, 1> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 2)
          {
            StaticFullSPN<3, 2> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<3, 2> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 3)
          {
            StaticFullSPN<3, 3> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<3, 3> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 4)
          {
            StaticFullSPN<3, 4> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<3, 4> noise_prob(prm, static_prob, verbose, silent);
          }
          else if (fe_degree == 5)
          {
            StaticFullSPN<3, 5> static_prob(prm, input_file, verbose, silent);
            if (noise)
              NoiseFullSPN<3, 5> noise_prob(prm, static_prob, verbose, silent);
          }
        }
      }
    }

    // If no exceptions are thrown,
    // then we tell the program to stop monkeying around and exit nicely:
    if (not silent and Utilities::MPI::this_mpi_process(PETSC_COMM_WORLD) == 0)
      std::cout << std::endl
                << "Job done."
                << std::endl;
  }

  // All the while, we are watching out if any exceptions should
  // have been generated. If that is so, we panic...
  catch (std::exception &exc)
  {
    std::cerr << std::endl
              << std::endl
              << "----------------------------------------------------"
              << std::endl;
    std::cerr << "Exception on processing: " << std::endl
              << exc.what()
              << std::endl
              << "Aborting!"
              << std::endl
              << "----------------------------------------------------"
              << std::endl;

    return 1;
  }
  catch (...)
  {
    std::cerr << std::endl
              << std::endl
              << "----------------------------------------------------"
              << std::endl;
    std::cerr << "Unknown exception!" << std::endl
              << "Aborting!"
              << std::endl
              << "----------------------------------------------------"
              << std::endl;
    return 1;
  }

  return 0;
}
