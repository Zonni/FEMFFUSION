#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_iterator_selector.h>

#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>

#include <cmath>
#include <random>
#include <algorithm>
#include <vector>
#include <map>
#include <typeinfo>
#include <string>

#include <iostream>
#include <fstream>
#include <sstream>

#include "../../include/io/perturbation.h"
#include "../../include/io/materials.h"
#include "../../include/io/input_mat.h"
#include "../../include/utils.h"

using namespace dealii;

/**
 * @brief Construct the perturbation object and read the perturbation settings
 *        (Type_Perturbation and its parameters) from the .prm file.
 */
template <int dim>
  Perturbation<dim>::Perturbation (ParameterHandler &prm,
    Materials &materials,
    const DoFHandler<dim> &dh,
    ConditionalOStream &verbose_cout) :
      prm(prm),
      materials(materials),
      dof_handler(dh),
      verbose_cout(
        verbose_cout)
  {

    // 	Time parameters
    type_perturbation = prm.get("Type_Perturbation");
    perturbation_function = prm.get("Perturbation_Function");
    frequency = prm.get_double("Frequency");
    xs_amplitude = prm.get_double("Amplitude");
    out_phase = prm.get_double("Out_Phase");

    parse_vector(prm.get("Material_Changing"), mat_changing);
    for (unsigned int i = 0; i < mat_changing.size(); i++)
      mat_changing[i] = mat_changing[i] - 1;
    group_changing = prm.get_integer("Group_Changing") - 1;
    xs_pert_name = prm.get("XS_Name");
    lower_case(xs_pert_name);
    rod_cusping_treat = prm.get("Rod_Cusping_Method");

    if (type_perturbation == "AECL")
      materials_no_bars = materials.get_materials_vector();

    if ((perturbation_function == "Sinus" and xs_pert_name == "all")
        or perturbation_function == "Noise_7g")
    {
      parse_vector(prm.get("Amplitudes"), amplitudes);
    }

    if (type_perturbation == "AECL")
      xs_pert_name = "sigma_a";

    if (type_perturbation == "Out_Of_Phase")
      perturbation_function = "Sinus";

    // if ramp perturbation
    if (perturbation_function == "Ramp")
    {
      parse_vector(prm.get("Slope_Up"), slope_up);
      parse_vector(prm.get("Slope_Down"), slope_down);
      parse_vector(prm.get("Cut_Time"), cut_time);
    }

    // vibration parameters
    direction = prm.get_integer("Direction");
    AssertRelease(direction < dim, "Invalid Direction");
    if (type_perturbation == "Mechanical_Vibration")
      parse_vector(prm.get("Static_Position"), vib_pos_static, 2 * dim);
    mat_vib = prm.get_integer("Vibrating_Material") - 1;

    // Bars
    n_bars = 0;
    bars_top_pos = 0.0;

    // Get Materials
    n_mats_init = materials.get_n_mats();

  }

/**
 * @brief Keep a copy of the unperturbed cross sections, so that a perturbation
 *        applied at one time step can be undone at the next.
 */
template <int dim>
  void Perturbation<dim>::save_initial_xsec ()
  {
    const unsigned int n_mats = materials.get_n_mats();
    const unsigned int n_groups = materials.get_n_groups();
    // Resize Initial XS
    init_sigma_tr.resize(n_groups, std::vector<double>(n_mats));
    init_sigma_t.resize(n_groups, std::vector<double>(n_mats));
    init_sigma_r.resize(n_groups, std::vector<double>(n_mats));
    init_nu_sigma_f.resize(n_groups, std::vector<double>(n_mats));
    init_chi.resize(n_groups, std::vector<double>(n_mats));
    init_sigma_f.resize(n_groups, std::vector<double>(n_mats));
    init_sigma_s.resize(n_groups,
      std::vector<std::vector<double> >(n_groups,
        std::vector<double>(n_mats)));

    // Copy XS
    for (unsigned int mat = 0; mat < n_mats; ++mat)
      for (unsigned int g = 0; g < n_groups; ++g)
      {
        init_sigma_tr[g][mat] = materials.get_sigma_tr(g, mat);
        init_sigma_t[g][mat] = materials.get_sigma_t(g, mat);
        init_sigma_r[g][mat] = materials.get_sigma_r(g, mat);
        init_nu_sigma_f[g][mat] = materials.get_nu_sigma_f(g, mat);
        init_chi[g][mat] = materials.get_chi(g, mat);
        init_sigma_f[g][mat] = materials.get_sigma_f(g, mat);
        for (unsigned int to_g = 0; to_g < n_groups; ++to_g)
          init_sigma_s[g][to_g][mat] = materials.get_sigma_s(g, to_g, mat);
      }

    materials_vector_init = materials.get_materials_vector();
  }

/*
 * This function initialize the perturbation class with the parameters
 */
template <int dim>
  void Perturbation<dim>::init_transient ()
  {

    //const unsigned int n_groups = materials.get_n_groups();

    save_initial_xsec();

    /*
     // Save the initial materials
     // FIXME REMOVE xsec_init and xsec_init_all from init_transient
     xsec_init.resize(n_groups);
     xsec_init_all.resize(4, std::vector<std::vector<double>>(n_groups));

     for (unsigned int ng = 0; ng < n_groups; ng++)
     {
     xsec_init[ng].resize(materials.get_n_mats());
     xsec_init_all[0][ng].resize(materials.get_n_mats());
     xsec_init_all[1][ng].resize(materials.get_n_mats());
     xsec_init_all[2][ng].resize(materials.get_n_mats());
     xsec_init_all[3][ng].resize(materials.get_n_mats());
     if (xs_pert_name == "sigma_f")
     xsec_init[ng] = materials.get_nu_sigma_f(ng);
     else if (xs_pert_name == "sigma_a")
     xsec_init[ng] = materials.get_sigma_r(ng);
     else if (xs_pert_name == "all")
     {
     xsec_init_all[0][ng] = materials.get_sigma_tr(ng);
     xsec_init_all[1][ng] = materials.get_sigma_r(ng);
     xsec_init_all[2][ng] = materials.get_sigma_f(ng);
     }
     }

     if (xs_pert_name == "all")
     {
     AssertRelease(n_groups == 2,
     "This perturbation is only implemented for 2 energy groups");
     xsec_init_all[3][0] = materials.get_sigma_s(0, 1);
     amplitudes[2] /= materials.keff;
     amplitudes[6] /= materials.keff;
     }

     if (type_perturbation == "Read_XML_File")
     {
     verbose_cout << "  get_read_xs_file... " << std::flush;
     std::string read_xml_filename = prm.get("Read_XML_Filename");
     read_xml_final_file(read_xml_filename);
     verbose_cout << "   Done!" << std::endl;
     }
     */

    // Read the table of cross sections against time. This call used to sit
    // inside the block above, so perturbed_times stayed empty and
    // move_read_xs_file() interpolated over nothing: the transient ran to
    // completion with the cross sections never perturbed, and a missing
    // Read_XS_Filename went unnoticed.
    if (type_perturbation == "Read_XS_File")
    {
      verbose_cout << "  get_read_xs_file... " << std::flush;
      std::string read_xs_filename = prm.get("Read_XS_Filename");
      trim(read_xs_filename);
      AssertRelease(!read_xs_filename.empty(),
        "Type_Perturbation = Read_XS_File needs a Read_XS_Filename");
      get_read_xs_file(read_xs_filename);
      verbose_cout << "   Done!" << std::endl;
    }

    // Read_XML_File names the cross sections the reactor ends the transient
    // with; the run interpolates linearly from the ones it started with. This
    // reader existed but nothing ever called it, so the perturbation aborted in
    // update_xsec() for want of a branch.
    if (type_perturbation == "Read_XML_File")
    {
      verbose_cout << "  read_xml_final_file... " << std::flush;
      std::string read_xml_filename = prm.get("Read_XML_Filename");
      trim(read_xml_filename);
      AssertRelease(!read_xml_filename.empty(),
        "Type_Perturbation = Read_XML_File needs a Read_XML_Filename");
      read_xml_final_file(read_xml_filename);

      // The final state is reached at the end of the run: there is no separate
      // parameter for it, and a transient that stopped short of its own final
      // cross sections would be a strange thing to ask for.
      xml_end_time = prm.get_double("Time_End");
      get_double_from_options("-t_end", xml_end_time);
      AssertRelease(xml_end_time > 0.0,
        "Type_Perturbation = Read_XML_File needs a positive Time_End");
      verbose_cout << "   Done!" << std::endl;
    }

    if (type_perturbation == "Random_XS")
      get_random_xs();

    get_parameters_from_command_line();
  }

template <int dim>
  void Perturbation<dim>::get_parameters_from_command_line ()
  {

    get_double_from_options("-frequency", frequency);
    get_double_from_options("-xs_amplitude", xs_amplitude);
    get_double_from_options("-out_phase", out_phase);
    get_string_from_options("-rod_cusping_treat", rod_cusping_treat);

  }

/**
 * @brief update cross sections depending on the perturbation type at sim_time.
 */
template <int dim>
  void Perturbation<dim>::update_xsec (double sim_time)
  {
    if (type_perturbation == "Flux_Distributed"
        or type_perturbation == "Single_Material"
        or type_perturbation == "Out_Of_Phase"
        or type_perturbation == "Ramp_Two_Mats")
    {
      verbose_cout << "Apply function to perturbed... " << std::flush;
      apply_function_to_perturb(sim_time);
      verbose_cout << " Done!" << std::endl;
    }
    else if (type_perturbation == "Rods")
    {
      verbose_cout << "Moving rods: time" << sim_time << std::flush;
      move_bars(sim_time);
      verbose_cout << " Done!" << std::endl;
    }
    else if (type_perturbation == "AECL")
    {
      verbose_cout << "Perturbed the AECL transient: " << std::flush;
      move_th(sim_time);
      verbose_cout << " Done!" << std::endl;
    }
    else if (type_perturbation == "Step_Change_Material")
    {
      verbose_cout << "Perturbed the Step_Change_Material: " << std::flush;
      step_change_material(sim_time);
      verbose_cout << " Done!" << std::endl;
    }
    else if (type_perturbation == "Mechanical_Vibration")
    {
      verbose_cout << "   move_vibrating... " << std::flush;
      move_vibrating(sim_time);
      verbose_cout << " Done!" << std::endl;
    }
    else if (type_perturbation == "C5G7-TD1.1")
    {
      verbose_cout << "Apply perturbation C5G7-TD1.1: " << std::endl;
      modify_xsec_c5g7_td11(sim_time);
      verbose_cout << " Done!" << std::endl;
    }
    else if (type_perturbation == "Read_XS_File")
    {
      verbose_cout << "   move_read_xs_file... " << std::flush;
      move_read_xs_file(sim_time);
      verbose_cout << " Done!" << std::endl;
    }
    else if (type_perturbation == "Read_XML_File")
    {
      verbose_cout << "   move_read_xml_file... " << std::flush;
      move_read_xml_file(sim_time);
      verbose_cout << " Done!" << std::endl;
    }
    else if (type_perturbation == "Random_XS")
    {
      verbose_cout << "   move_random_xs... " << std::flush;
      move_random_xs(sim_time);
      verbose_cout << " Done!" << std::endl;
    }
    else if (type_perturbation == "None")
    {
      // The declared default: the transient runs on the static cross
      // sections, so the power should stay at 1
    }
    else
    {
      AssertRelease(false, "Invalid type of perturbation");
    }
  }

/**
 * @brief C5G7-TD style perturbation: modulate the seven-group cross sections
 *        of material @p pert_mat sinusoidally in time with the given
 *        @p amplitudes.
 */
template <int dim>
  void Perturbation<dim>::modify_xsec_C5G7_7g (std::string xsec_type,
    double sim_time,
    std::vector<double> amplitudes,
    unsigned int pert_mat)
  {

    double frequency = 1.0;
    const unsigned int n_groups = materials.get_n_groups();

    if (xsec_type == "capture")
    {
      // Copy xsec
      for (unsigned int g = 0; g < n_groups; ++g)
      {

        double sigma_tr = init_sigma_tr[g][pert_mat]
                          + amplitudes[g] * sin(2 * M_PI * frequency * sim_time);
        materials.set_sigma_tr(sigma_tr, g, pert_mat);

        double sigma_t = init_sigma_t[g][pert_mat]
                         + amplitudes[g] * sin(2 * M_PI * frequency * sim_time);
        materials.set_sigma_t(sigma_t, g, pert_mat);

        double sigma_r = init_sigma_r[g][pert_mat]
                         + amplitudes[g] * sin(2 * M_PI * frequency * sim_time);
        materials.set_sigma_r(sigma_r, g, pert_mat);

      }
    }

    return;
  }

/**
 * @brief Values for XSEC perturbation in C5G7 TD 1.1 exercise defined in:
 * TODO Find Reference.
 */
template <int dim>
  void Perturbation<dim>::modify_xsec_c5g7_td11 (
    double sim_time)
  {
    const unsigned int n_groups = materials.get_n_groups();
    const unsigned int changing_mat = 7;
    const unsigned int rodded_mat = 8;

    if (sim_time < 1.0)
    {
      for (unsigned int g = 0; g < materials.get_n_groups(); ++g)
      {
        double sigma_tr = init_sigma_tr[g][changing_mat]
            + 0.01 * (init_sigma_tr[g][rodded_mat] - init_sigma_tr[g][changing_mat])
              * sim_time;
        materials.set_sigma_tr(sigma_tr, g, changing_mat);

        double sigma_t = init_sigma_t[g][changing_mat]
            + 0.01 * (init_sigma_t[g][rodded_mat] - init_sigma_t[g][changing_mat])
              * sim_time;
        materials.set_sigma_t(sigma_t, g, changing_mat);

        double sigma_r = init_sigma_r[g][changing_mat]
            + 0.01 * (init_sigma_r[g][rodded_mat] - init_sigma_r[g][changing_mat])
              * sim_time;
        materials.set_sigma_r(sigma_r, g, changing_mat);

        // TODO Init Velocities? Yo crec que está mal
        //velocities_vector[g][changing_mat] = velocities_vector[g][changing_mat]
        //    + 0.01 * (velocities_vector[g][rodded_mat]
        //              - velocities_vector[g][changing_mat])
        //      * sim_time;

        for (unsigned int g2 = 0; g2 < n_groups; g2++)
        {
          double sigma_s = init_sigma_s[g][g2][changing_mat]
                           + 0.01 * (init_sigma_s[g][g2][rodded_mat]
                                     - init_sigma_s[g][g2][changing_mat])
                             * sim_time;
          materials.set_sigma_s(sigma_s, g, g2, changing_mat);
        }
      }
    }

    else if (sim_time < 2.0)
    {
      for (unsigned int g = 0; g < n_groups; ++g)
      {

        double sigma_tr = init_sigma_tr[g][changing_mat]
            + 0.01 * (init_sigma_tr[g][rodded_mat] - init_sigma_tr[g][changing_mat])
              * (2.0 - sim_time);
        materials.set_sigma_tr(sigma_tr, g, changing_mat);

        double sigma_t = init_sigma_t[g][changing_mat]
            + 0.01 * (init_sigma_t[g][rodded_mat] - init_sigma_t[g][changing_mat])
              * (2.0 - sim_time);
        materials.set_sigma_t(sigma_t, g, changing_mat);

        double sigma_r = init_sigma_r[g][changing_mat]
            + 0.01 * (init_sigma_r[g][rodded_mat] - init_sigma_r[g][changing_mat])
              * (2.0 - sim_time);
        materials.set_sigma_r(sigma_r, g, changing_mat);

        // FIXME initi velocities
        //velocities_vector[g][changing_mat] = velocities_vector[g][changing_mat]
        //    + 0.01 * (velocities_vector[g][rodded_mat]
        //              - velocities_vector[g][changing_mat])
        //       * (2.0 - sim_time);

        for (unsigned int g2 = 0; g2 < n_groups; ++g2)
        {
          double sigma_s = init_sigma_s[g][g2][changing_mat]
                           + 0.01 * (init_sigma_s[g][g2][rodded_mat]
                                     - init_sigma_s[g][g2][changing_mat])
                             * (2.0 - sim_time);
          materials.set_sigma_s(sigma_s, g, g2, changing_mat);
        }
      }
    }
    else // Restore Initial XS
    {
      for (unsigned int g = 0; g < n_groups; ++g)
      {
        materials.set_sigma_tr(init_sigma_tr[g][changing_mat], g, changing_mat);
        materials.set_sigma_t(init_sigma_t[g][changing_mat], g, changing_mat);
        materials.set_sigma_r(init_sigma_r[g][changing_mat], g, changing_mat);
        //velocities_vector[g][changing_mat] = velocities_vector[g][changing_mat];

        for (unsigned int g2 = 0; g2 < n_groups; ++g2)
          materials.set_sigma_s(init_sigma_s[g][g2][changing_mat], g, g2, changing_mat);
      }
    }

    return;
  }

/**
 * @brief This Functions parses the Bar file completing
 *  bars_position vector
 *  bar_materials
 *  bar_points
 *  bars_top_pos
 */
template <int dim>
  void Perturbation<dim>::parse_bar_file (std::string BarFile)
  //
  {
    Assert(fexists(BarFile), ExcMessage("Bar file doesn't exist"));
    std::ifstream input(BarFile.c_str(), std::ios::in);
    std::string sub, keyword;

    verbose_cout << "parsing Move_Banks...  " << std::endl;

    // for every line
    for (std::string line; getline(input, line);)
    {
      std::istringstream iss(line);
      keyword.clear();
      iss >> keyword;

      if (keyword == "#" or keyword == "!" or keyword == "//") // Commentary
        continue;

      else if (keyword == "") //Blank line
        continue;

      // First definition Material and XSecs:
      else if (keyword == "Bank_Configuration")
      {
        bars_position.reserve(
          materials.n_assemblies / (materials.assem_per_dim[2])); // Reserve space for allocation
        parse_multiline_vector(input, materials.assem_per_dim[1],
          bars_position, true);

        if (verbose_cout.is_active())
          print_vector(bars_position);
      }
      else if (keyword == "Move_Banks")
      {
        verbose_cout << "parsing Move_Banks... ";

        unsigned int bar;
        std::string str;
        double time, height;
        unsigned int bar_mat;
        iss >> n_bars;
        Assert(!iss.fail(),
          ExcMessage("It must be defined the number of bars."));
        Assert(n_bars>0,
          ExcMessage("It must be defined the number of bars."));
        Assert(n_bars<1000,
          ExcMessage("It cannot be defined more than 1000 bars."));

        bar_materials.resize(n_bars);
        bar_points.resize(n_bars);

        for (unsigned int j = 0; j < n_bars; j++)
        {
          get_new_valid_line(input, line);
          std::istringstream iss(line);
          iss >> str;

          // Bar number
          bar = Utilities::string_to_int(str) - 1;
          Assert(bar == j, ExcMessage("Bars should be defined in order!"));

          // Bar Materials
          iss >> bar_mat;
          Assert(! iss.fail(),
            ExcMessage("There are not enough (well) bars specified"));
          Assert(bar_mat > 0,
            ExcMessage("There are not enough (well) bars specified"));
          bar_materials[bar] = bar_mat - 1;

          iss >> bar_mat;
          Assert(! iss.fail(),
            ExcMessage("There are not enough (well) bars specified"));
          Assert(bar_mat >= 2,
            ExcMessage("There are not enough (well) bars specified"));

          bar_points[bar].resize(bar_mat);

          for (unsigned int p = 0; p < bar_mat; p++)
          {
            // Bar height and times
            iss >> time;
            Assert(! iss.fail(),
              ExcMessage("There are not enough (well) bars specified"));
            iss >> height;
            Assert(! iss.fail(),
              ExcMessage("There are not enough (well) bars specified"));
            bar_points[bar][p] = std::make_pair(time, height);
          }
        }
      }
      else if (keyword == "BarsTopPosition")
      {
        double num;
        iss >> num;
        Assert(! iss.fail(),
          ExcMessage("There is not specified a valid BarsTopPosition"));
        bars_top_pos = num;
      }
      else if (keyword == "RadialBarPosition")
      {
        int num, bank_pos, bank_num;
        iss >> num;
        bank_num = num;
        iss >> num;
        bank_pos = num;

        bars_position.resize(
          materials.n_assemblies / (materials.assem_per_dim[2]));

        bars_position[bank_pos - 1] = bank_num;
        if (verbose_cout.is_active())
          print_vector(bars_position);
      }
      else
        // Error
        Assert(false, ExcMessage("Invalid Header in Bar_file: " + keyword));
    }

    Assert(bars_top_pos > 0.0,
      ExcMessage("There is not specified a valid BarsTopPosition"));
    verbose_cout << "Done!" << std::endl;

    for (unsigned int bar = 0; bar < bar_points.size(); bar++)
      for (unsigned int p = 0; p < bar_points[bar].size(); p++)
        verbose_cout << " bar time " << bar_points[bar][p].first
                     << " height  "
                     << bar_points[bar][p].second << std::endl;

    materials_no_bars = materials.get_materials_vector();

  }

/**
 * @brief Move control bars.
 */
template <int dim>
  void Perturbation<dim>::move_bars_static ()
  {
    unsigned int bar;
    double bar_pos = 0;
    for (unsigned int plant_pos = 0; plant_pos < bars_position.size(); ++plant_pos)
    {
      if (bars_position[plant_pos] > 0)
      {
        bar = bars_position[plant_pos] - 1;
        for (unsigned int p = 1; p < bar_points[bar].size(); p++)
        {
          bar_pos = bar_points[bar][p - 1].second;
          break;
        }
        Assert(bar_pos < 9e5,
          ExcMessage("Error in time of the bars definition"));
        verbose_cout << "  Bar " << bar + 1 << " in pos " << bar_pos << " cm "
                     << std::endl;

        move_bar_volume_homogenized(plant_pos, bar_pos, bar_materials[bar], bar);
      }
    }
  }

/**
 * @brief Move control bars.
 */
template <int dim>
  void Perturbation<dim>::mechanical_vibration_static ()
  {

    std::vector<unsigned int> indices_changed;
    std::vector<typename DoFHandler<dim>::active_cell_iterator> cells_changed;
    if (frequency > 0.0 and xs_amplitude > 0.0)
      move_volume_homogenized(vib_pos_static, mat_vib, indices_changed,
        cells_changed);

  }

/**
 * @brief Move control bars.
 */
template <int dim>
  void Perturbation<dim>::move_bars (double sim_time)
  {
    double bar_pos_z;
    unsigned int bar;

    std::vector<double> bar_pos_z_vec(n_bars);
    // Compute the new position and direction of movement of all the bars.
    for (unsigned int bar = 0; bar < n_bars; ++bar)
    {
      for (unsigned int p = 1; p < bar_points[bar].size(); p++)
      {
        if (bar_points[bar][p].first - sim_time > -1e-14)
        {
          AssertRelease(
            bar_points[bar][p].first - bar_points[bar][p - 1].first
            > 1e-10,
            "The times that define the bar position must be different");
          bar_pos_z_vec[bar] = bar_points[bar][p - 1].second
                               + (bar_points[bar][p].second
                                  - bar_points[bar][p - 1].second)
                                 / (bar_points[bar][p].first
                                    - bar_points[bar][p - 1].first)
                                 * (sim_time - bar_points[bar][p - 1].first);

          break;
        }
      }

      // If the simulation continues after the last time definition of the bar,
      // Stop the bar in the last position set.
      if (sim_time > bar_points[bar].back().first)
      {
        bar_pos_z_vec[bar] = bar_points[bar].back().second;
      }

      Assert(bar_points[bar][0].first == 0.0,
        ExcMessage("Error in initial time of the bars definition"));
      Assert(bar_pos_z_vec[bar] < 9e5,
        ExcMessage("Error in time of the bars definition"));
    }

    // Move the bars  one by one (by )
    for (unsigned int plant_pos = 0; plant_pos < bars_position.size();
        ++plant_pos)
    {
      if (bars_position[plant_pos] > 0)
      {
        bar = bars_position[plant_pos] - 1;
        bar_pos_z = bar_pos_z_vec[bar];

        verbose_cout << "  Bar " << bar + 1 << " in pos " << bar_pos_z
                     << " cm "
                     << std::endl;

        if (rod_cusping_treat == "volhom")
          move_bar_volume_homogenized(plant_pos, bar_pos_z,
            bar_materials[bar], bar);
        else if (rod_cusping_treat == "fluxwei")
          move_bar_flux_weighting(plant_pos, bar_pos_z,
            bar_materials[bar], bar);
        else
          AssertRelease(false, "Invalid type of rod_cusping method");
      }
    }
  }

/**
 * @brief
 */
template <int dim>
  void Perturbation<dim>::move_bar_volume_homogenized (unsigned int plant_pos,
    double bar_pos,
    unsigned int mat_bar,
    unsigned int)
  {
    const unsigned int move_dim = dim - 1;
    unsigned int n_assemblies_per_plane = materials.n_assemblies
                                          / materials.assem_per_dim[move_dim];
    Assert(n_assemblies_per_plane > 0, ExcMessage("n_assemblies cannot be 0"));

    const double tol = 1e-18;

    double maxp = 0.0;
    double minp = 0.0;
    unsigned int mat_no_bar;
    double frac;
    std::vector<bool> is_done(materials.n_assemblies, false);
    unsigned int averaged_mat = materials.get_n_mats();

    typename DoFHandler<dim>::active_cell_iterator cell =
                                                          dof_handler.begin_active(),
        endc = dof_handler.end();
    for (cell = dof_handler.begin_active(); cell != endc; ++cell)
    {
      // We only update each assembly material once
      // However we must iterate over all cells in order to get the z position
      // of the cells
      if (is_done[cell->user_index()] == false)
      {
        is_done[cell->user_index()] = true;
        if (plant_pos == cell->user_index() % n_assemblies_per_plane)
        {
          getMaxMinVertex(cell, move_dim, maxp, minp);
          // The bar_pos is in the middle of the cell.
          // We create a new material at the end of the defined materials
          // that has volume-averaged cross sections
          if ((bar_pos - minp > tol) and (maxp - bar_pos > tol))
          {
            Assert(
              (bars_top_pos - minp > tol and maxp - bars_top_pos > tol) == false,
              ExcNotImplemented());

            // Calculate the fraction of the cell occupied by the bar
            frac = (maxp - bar_pos) / (maxp - minp);

            mat_no_bar = materials_no_bars[cell->user_index()];
            materials.create_new_mixed_mat(averaged_mat, frac, mat_bar,
              mat_no_bar, cell->user_index());

          }

          // The bar occupy all the cell
          else if (bar_pos - minp < 1e-14 && maxp - bars_top_pos < 1e-14)
          //          else if (bar_pos - minp < 1e-8 )
          {
//            if (maxp - bars_top_pos>1e-8) {
//              mat_no_bar = materials_no_bars[cell->user_index()];
//              materials.create_new_mixed_mat(averaged_mat,
//                0.0,
//                mat_bar,
//                mat_no_bar,
//                cell->user_index());
//              averaged_mat++;
//            }
//            else
            materials.set_materials_id(cell->user_index(), mat_bar);

          }
          // The bar does no occupy any space in the cell
          else
          {
            mat_no_bar = materials_no_bars[cell->user_index()];
            materials.set_materials_id(cell->user_index(), mat_no_bar); //
          }

        }

      }

    }

    is_done.clear();
  }

/**
 * @brief
 */
template <int dim>
  void Perturbation<dim>::move_bar_flux_weighting (unsigned int plant_pos,
    double bar_pos,
    unsigned int mat_bar,
    unsigned int)
  {

    //	AssertRelease(false,
    //			"We must obtain the vectors volume_per_plane and power_axial");
    //std::cout << "move_bar_flux_weighting" << std::endl;

    const unsigned int move_dim = dim - 1;
    unsigned int n_assemblies_per_plane = materials.n_assemblies
                                          / materials.assem_per_dim[move_dim];
    Assert(n_assemblies_per_plane > 0, ExcMessage("n_assemblies cannot be 0"));

    const double tol = 1e-15;
    double maxp = 0.0;
    double minp = 0.0;
    unsigned int mat_no_bar;
    double frac;
    std::vector<bool> is_done(materials.n_assemblies, false);
    // Add the new material to the end
    unsigned int averaged_mat = materials.get_n_mats();
    double flux_bar = 1.0;
    double flux_nobar = 1.0;

    typename DoFHandler<dim>::active_cell_iterator cell =
                                                          dof_handler.begin_active(),
        endc = dof_handler.end();
    for (cell = dof_handler.begin_active(); cell != endc; ++cell)
    {

      // We only update each assembly material once
      // However we must iterate over all cells in order to get the z position
      // of the cells
      if (is_done[cell->user_index()] == false)
      {
        is_done[cell->user_index()] = true;
        if (plant_pos == cell->user_index() % n_assemblies_per_plane)
        {
          //std::cout<<"bar"<<bar<<"cell :"<<cell->user_index()<<std::endl;
          getMaxMinVertex(cell, move_dim, maxp, minp);
          // The bar_pos is in the middle of the cell.
          // We create a new material at the end of the defined materials
          // that has volume-averaged cross sections
          if ((bar_pos - minp > tol) and (maxp - bar_pos > tol))
          //          if ((bar_pos  > minp) and (maxp > bar_pos ) )
          {
            // Calculate the fraction of the cell occupied by the bar
            frac = (maxp - bar_pos) / (maxp - minp);

            unsigned int plane = cell->user_index()
                                 / n_assemblies_per_plane;

            // Compute flux_nobar
            if (plane > 0 and plane < volume_per_plane.size() - 1)
            {
              flux_nobar = (volume_per_plane[plane - 1]
                            * power_axial[plane - 1]
                            + (1 - frac) * volume_per_plane[plane]
                              * power_axial[plane])
                           / (volume_per_plane[plane - 1]
                              + (1 - frac) * volume_per_plane[plane]);

              flux_bar = (volume_per_plane[plane + 1]
                          * power_axial[plane + 1]
                          + frac * volume_per_plane[plane]
                            * power_axial[plane])
                         / (volume_per_plane[plane + 1]
                            + frac * volume_per_plane[plane]);

              mat_no_bar = materials_no_bars[cell->user_index()];

              materials.create_new_mixed_mat_flux(averaged_mat, frac,
                mat_bar, mat_no_bar, flux_bar, flux_nobar,
                cell->user_index());
            }
            else
            {
              // For plane==0 and the last plane flux wei cannot be applied
              frac = (maxp - bar_pos) / (maxp - minp);
              mat_no_bar = materials_no_bars[cell->user_index()];
              materials.create_new_mixed_mat(averaged_mat, frac, mat_bar,
                mat_no_bar, cell->user_index());
            }

            averaged_mat++;

          }
          // The bar occupy all the cell
          else if (bar_pos - minp < tol && maxp - bars_top_pos < tol)
          //            else if ((bar_pos <= minp ) )
          {
            materials.set_materials_id(cell->user_index(), mat_bar);
          }
          else
          {
            mat_no_bar = materials_no_bars[cell->user_index()];
            materials.set_materials_id(cell->user_index(), mat_no_bar);

          }

        }

      }
    }

    is_done.clear();
  }

/**
 * @brief
 */
template <int dim>
  void Perturbation<dim>::move_th (double sim_time)
  {
    const unsigned int n_groups = materials.get_n_groups();
    AssertRelease(n_groups == 2, "This is only implemented for 2 energy groups");

    std::vector<double> new_xsec(n_groups);
    for (int nmat = 0; nmat < 26; nmat++)
    {
      new_xsec[0] = xsec_init[0][nmat];
      new_xsec[1] = xsec_init[1][nmat];

      if (nmat == 4 or nmat == 5 or nmat == 9 or nmat == 10 or nmat == 16
          or nmat == 17
          or nmat == 21 or nmat == 22)
      {
        if (sim_time <= 0.4)
          new_xsec[1] += -1e-04 * sim_time;
        else if (sim_time > 0.4)
          new_xsec[1] += -1e-04 * 0.4 - 8.88889e-06 * (sim_time - 0.4);
      }

      materials.modify_xsec(xs_pert_name, nmat, new_xsec);
    }

    if (sim_time > 0.6)
    {

      double maxp = 0.0;
      double minp = 0.0;
      unsigned int mat_no_bar;
      double frac;
      unsigned int averaged_mat = materials.get_n_mats() - 1;
      double cte = 6.150e-04;

      double time_th = sim_time - 0.6;
      double bar_pos = 520 * time_th;

      typename DoFHandler<dim>::active_cell_iterator cell =
                                                            dof_handler.begin_active(),
          endc = dof_handler.end();
      for (cell = dof_handler.begin_active(); cell != endc; ++cell)
      {
        // We only update each assembly material once
        // However we must iterate over all cells in order to get the z position
        // of the cells

        unsigned mat_id = materials_no_bars[cell->user_index()];

        // This affect only to this cells
        if (mat_id == 1 or mat_id == 3 or mat_id == 6 or mat_id == 8
            or mat_id == 11
            or mat_id == 13 or mat_id == 15
            or mat_id == 17
            or mat_id == 18 or mat_id == 20
            or mat_id == 21
            or mat_id == 22 or mat_id == 23)
        {

          getMaxMinVertex(cell, 1, maxp, minp);

          // The bar_pos is in the middle of the cell.
          // We create a new material at the end of the defined materials
          // that has volume-averaged cross sections
          if ((bar_pos - minp > 1e-14) and (maxp - bar_pos > 1e-14))
          {
            averaged_mat++;
            // Calculate the fraction of the cell occupied by the bar
            frac = (maxp - bar_pos) / (maxp - minp);

            materials.create_new_added_mat(averaged_mat, frac, cte,
              mat_id, cell->user_index());

          }
          // The bar occupy all the cell
          else if (bar_pos - maxp > -1e-14 && maxp - 780 < 1e-16)
          {
            averaged_mat++;
            materials.create_new_added_mat(averaged_mat, 1.0, cte,
              mat_id, cell->user_index());
          }
          // The bar does no occupy any space in the cell
          else
          {
            mat_no_bar = materials_no_bars[cell->user_index()];
            materials.set_materials_id(cell->user_index(), mat_no_bar);
          }

        }
      }
    }
  }

/**
 * @brief
 */
template <int dim>
  void Perturbation<dim>::step_change_material (double sim_time)
  {

    if (sim_time > 0.0)
      materials.change_mat_value(mat_changing);

  }

/**
 * @brief Perturbate a xsec with a function
 */
template <int dim>
  void Perturbation<dim>::apply_function_to_perturb (double sim_time)
  {
    if (type_perturbation == "Flux_Distributed") // FIXME no es Flux ditributed es a todos los materiales?
    {
      mat_changing.resize(materials.get_n_mats());
      for (unsigned int nmat = 0; nmat < materials.get_n_mats(); nmat++)
        mat_changing[nmat] = nmat;

      modify_xsec(sim_time, mat_changing);
    }
    else if (type_perturbation == "Single_Material"
             or type_perturbation == "Out_Of_Phase"
             or type_perturbation == "Ramp_Two_Mats")
    {
      modify_xsec(sim_time, mat_changing);
    }

  }

/**
 * @brief Perturbate a xsec with a function
 */
template <int dim>
  void Perturbation<dim>::modify_xsec (
    double sim_time,
    std::vector<unsigned int> mat_chan)
  {
    const unsigned int n_groups = materials.get_n_groups();

    if (perturbation_function == "Sinus" and xs_pert_name != "all")
    {
      // One named cross section oscillating about its initial value with
      // Amplitude and Frequency, in the group given by Group_Changing or in all
      // of them. This is the form the single-cross-section inputs use; the
      // branch below, driven by the Amplitudes list, moves every cross section
      // of a material at once.
      AssertRelease(xs_pert_name == "sigma_f" or xs_pert_name == "sigma_a",
        "Sinus perturbation of a single cross section is implemented for "
        "XS_Name = sigma_f or sigma_a, not " + xs_pert_name);
      const std::vector<std::vector<double> > &base =
          (xs_pert_name == "sigma_f") ? init_nu_sigma_f : init_sigma_r;

      const double sin_t = sin(2 * M_PI * frequency * sim_time);

      std::vector<double> new_xsec(n_groups);
      for (unsigned int nm = 0; nm < mat_chan.size(); nm++)
      {
        const unsigned int pert_mat = mat_chan[nm];
        for (unsigned int ng = 0; ng < n_groups; ng++)
        {
          new_xsec[ng] = base[ng][pert_mat];
          if (group_changing == static_cast<unsigned int>(-1) or ng == group_changing)
            new_xsec[ng] += xs_amplitude * sin_t;
        }
        materials.modify_xsec(xs_pert_name, pert_mat, new_xsec);
      }
    }
    else if (perturbation_function == "Sinus")
    {
      AssertRelease(group_changing == static_cast<unsigned int>(-1),
        "Sinus Perturbation only implemented for group_changing == -1");
      AssertRelease(mat_chan.size() == 1,
        "For Sinus perturbation only one material can be selected");

      // Amplitudes are listed group by group: for each group its Sigma_tr,
      // Sigma_a and nuSigma_f, followed by the scattering to the next group for
      // every group but the last, so 4 * n_groups - 1 entries in all. For two
      // groups that is the layout this perturbation has always used,
      //
      //  0           1        2          3         4          5        6
      //  Sigma_tr1 Sigma_a1 nuSigma_f1 Sigma_12 Sigma_tr2 Sigma_a2 nuSigma_f2
      //
      // and it generalises to any number of groups unchanged.
      const unsigned int n_amplitudes = 4 * n_groups - 1;
      AssertRelease(amplitudes.size() == n_amplitudes,
        "Sinus perturbation needs " + num_to_str(n_amplitudes)
        + " Amplitudes for " + num_to_str(n_groups) + " energy groups, got "
        + num_to_str(static_cast<unsigned int>(amplitudes.size())));

      const unsigned int pert_mat = mat_chan[0];
      const double sin_t = sin(2 * M_PI * frequency * sim_time);

      // Index of the first amplitude of group g, and of the scattering out of
      // it. Each group contributes 4 entries except the last, which has no
      // group to scatter down into.
      auto first_of = [](const unsigned int g)
      { return 4 * g;};

      for (unsigned int g = 0; g < n_groups; g++)
      {
        const double d_sigma_tr = amplitudes[first_of(g) + 0];
        const double d_sigma_a = amplitudes[first_of(g) + 1];
        const double d_nu_sigma_f = amplitudes[first_of(g) + 2];
        // Removal is absorption plus whatever scatters out of this group.
        const double d_sigma_s = (g + 1 < n_groups) ?
                                 amplitudes[first_of(g) + 3] : 0.0;

        // sigma_t and sigma_tr move together; only SPN of order 3 and above
        // reads sigma_t.
        materials.set_sigma_t(init_sigma_t[g][pert_mat] + d_sigma_tr * sin_t, g,
          pert_mat);
        materials.set_sigma_tr(init_sigma_tr[g][pert_mat] + d_sigma_tr * sin_t,
          g, pert_mat);

        materials.set_sigma_r(
          init_sigma_r[g][pert_mat] + (d_sigma_a + d_sigma_s) * sin_t, g,
          pert_mat);

        // Before this function sigma_f and nu_sigma_f have been set to critical
        // values, so the amplitude of the oscillation is reduced by keff too.
        // We do not change sigma_f, only nu_sigma_f, to leave the postprocess
        // untouched.
        materials.set_nu_sigma_f(
          init_nu_sigma_f[g][pert_mat] + d_nu_sigma_f / materials.keff * sin_t,
          g, pert_mat);

        // Only the scattering to the next group is perturbed; the remaining
        // entries of sigma_s are not defined for these cases.
        if (g + 1 < n_groups)
          materials.set_sigma_s(
            init_sigma_s[g][g + 1][pert_mat] + d_sigma_s * sin_t, g, g + 1,
            pert_mat);
      }
    }

    else if (perturbation_function == "Constant")
    {
      // A step: the cross section named by XS_Name jumps by Amplitude at t > 0
      // and stays there. Amplitude is an absolute increment, the same meaning
      // it has in the 1D_UOX_FA perturbation, so it carries the units of the
      // cross section being moved. Either one energy group (Group_Changing) or
      // all of them, in every perturbed material.
      AssertRelease(xs_pert_name == "sigma_f" or xs_pert_name == "sigma_a",
        "Constant perturbation implemented for XS_Name = sigma_f or sigma_a");
      const std::vector<std::vector<double> > &base =
          (xs_pert_name == "sigma_f") ? init_nu_sigma_f : init_sigma_r;

      const double step = (sim_time > 0.0) ? xs_amplitude : 0.0;

      std::vector<double> new_xsec(n_groups);
      for (unsigned int nm = 0; nm < mat_chan.size(); nm++)
      {
        const unsigned int pert_mat = mat_chan[nm];
        for (unsigned int ng = 0; ng < n_groups; ng++)
        {
          new_xsec[ng] = base[ng][pert_mat];
          if (group_changing == static_cast<unsigned int>(-1) or ng == group_changing)
            new_xsec[ng] += step;
        }
        materials.modify_xsec(xs_pert_name, pert_mat, new_xsec);
      }
    }
    else if (perturbation_function == "Ramp")
    {
      // Linear ramp on the cross section named by XS_Name, relative to its
      // initial value: up with Slope_Up until Cut_Time, then down with
      // Slope_Down. Either one energy group (Group_Changing) or all of them.
      // One slope/cut entry per perturbed material; a shorter list is
      // reused for the remaining materials.
      AssertRelease(xs_pert_name == "sigma_f" or xs_pert_name == "sigma_a",
        "Ramp perturbation implemented for XS_Name = sigma_f or sigma_a");
      const std::vector<std::vector<double> > &base =
          (xs_pert_name == "sigma_f") ? init_nu_sigma_f : init_sigma_r;

      std::vector<double> new_xsec(n_groups);
      for (unsigned int nm = 0; nm < mat_chan.size(); nm++)
      {
        const unsigned int pert_mat = mat_chan[nm];
        const double up = slope_up[std::min<std::size_t>(nm, slope_up.size() - 1)];
        const double down = slope_down[std::min<std::size_t>(nm, slope_down.size() - 1)];
        const double cut = cut_time[std::min<std::size_t>(nm, cut_time.size() - 1)];
        const double ramp = (sim_time <= cut) ?
                            up * sim_time :
                            up * cut - down * (sim_time - cut);

        for (unsigned int ng = 0; ng < n_groups; ng++)
        {
          new_xsec[ng] = base[ng][pert_mat];
          if (group_changing == static_cast<unsigned int>(-1) or ng == group_changing)
            new_xsec[ng] += base[ng][pert_mat] * ramp;
        }
        materials.modify_xsec(xs_pert_name, pert_mat, new_xsec);
      }
    }
    else if (perturbation_function == "Ramp_hex")
    {
      // The 2D VVER-440 rod ejection and reinsertion: the thermal cross section
      // of the perturbed material falls from its rodded value to its unrodded
      // one over the first second, goes back over the second, and is then held.
      // The two endpoint values are the benchmark's own and are absolute, which
      // is why this perturbation has its own name rather than being a Ramp.
      AssertRelease(n_groups == 2,
        "Ramp_hex perturbation is defined for 2 energy groups");
      AssertRelease(xs_pert_name == "sigma_f" or xs_pert_name == "sigma_a",
        "Ramp_hex perturbation implemented for XS_Name = sigma_f or sigma_a");
      const std::vector<std::vector<double> > &base =
          (xs_pert_name == "sigma_f") ? init_nu_sigma_f : init_sigma_r;

      const double rodded = 0.118870;
      const double unrodded = 0.016917;

      double thermal;
      if (sim_time <= 1.0)
        thermal = rodded * (1.0 - sim_time) + unrodded * sim_time;
      else if (sim_time < 2.0)
        thermal = rodded * (sim_time - 1.0) + unrodded * (2.0 - sim_time);
      else
        thermal = rodded;

      std::vector<double> new_xsec(n_groups);
      for (unsigned int nm = 0; nm < mat_chan.size(); nm++)
      {
        const unsigned int pert_mat = mat_chan[nm];
        // The fast group keeps its initial value, only the thermal one moves.
        new_xsec[0] = base[0][pert_mat];
        new_xsec[1] = thermal;
        materials.modify_xsec(xs_pert_name, pert_mat, new_xsec);
      }
    }
    else if (perturbation_function == "Noise_7g")
    // Exact values for the C5G7 Noise Benchmark in Neutron Noise
    {
      for (unsigned int nm = 0; nm < mat_chan.size(); nm++)
        modify_xsec_C5G7_7g(xs_pert_name, sim_time, amplitudes, mat_chan[nm]);
    }
    else if (perturbation_function == "1D_UOX_FA")
    // Exact values for the 1D_UOX_FA Noise Benchmark
    {
      for (unsigned int nm = 0; nm < mat_chan.size(); nm++)
        perturbe_1D_UOX(sim_time, mat_chan[nm]);
    }
    else
    {
      AssertRelease(false, "Incorrect Perturbation_Function defined");
    }

  }

/*
 * @brief Move Vibrating
 */
template <int dim>
  void Perturbation<dim>::move_vibrating (double sim_time)
  {
//double vib_pos_min, vib_pos_max;
    std::vector<double> vib_pos = vib_pos_static;

// Compute the new position and direction of movement of all the bars.
    vib_pos[2 * direction] = vib_pos_static[2 * direction]
                             + xs_amplitude * sin(2 * M_PI * frequency * sim_time);
    vib_pos[2 * direction + 1] = vib_pos_static[2 * direction + 1]
                                 + xs_amplitude * sin(2 * M_PI * frequency * sim_time);
    cout << "   Assembly displacement:  "
         << round(xs_amplitude * sin(2 * M_PI * frequency * sim_time), 4)
         << " at time " << sim_time
         << " cm"
         << " assembly goes from "
         << round(vib_pos[2 * direction], 4)
         << " cm to "
         << round(vib_pos[2 * direction + 1], 4)
         << " cm." << std::endl;

    move_volume_homogenized(vib_pos, mat_vib, indices_changed, cells_changed);
//move_volume_homogenized(vib_pos_min, vib_pos_max, direction, mat_vib);
//std::cout << "materials_vector" << std::endl;
//print_vector(materials.get_materials_vector());
  }

/**
 * @brief Move volume homogenized
 * For dim == 1
 */
template <int dim>
  void Perturbation<dim>::move_volume_homogenized (
    const std::vector<double> &vib_pos,
    const unsigned int &mat_bar,
    std::vector<unsigned int> &indices_changed,
    std::vector<typename DoFHandler<dim>::active_cell_iterator> &cells_changed)
  {

    AssertRelease(dim == 1, "This function only works for dim==1");
    double maxp = 0.0;
    double minp = 0.0;
    unsigned int mat_no_bar;
    ConditionalOStream cell_cout(std::cout, false);

    const unsigned int n_mats = n_mats_init;
    const double eps = 1e-8;
    double frac;
    const int move_dim = 0; // vibration in x direction
    const double vib_pos_left = vib_pos[0];
    const double vib_pos_righ = vib_pos[1];
    unsigned int new_mat;
    unsigned int new_user_id = materials.n_assemblies;

    typename DoFHandler<dim>::active_cell_iterator cell =
                                                          dof_handler.begin_active(),
        endc = dof_handler.end();
    for (cell = dof_handler.begin_active(); cell != endc; ++cell)
    {
      // plant_bar_pos = cell->user_index() % n_assemblies_per_plane;
      //if (bar_in_position[plant_bar_pos] - 1 == bar)
      //{
      cell_cout << "Cell " << cell << std::flush;

      getMaxMinVertex(cell, move_dim, maxp, minp);

      // The vib_pos_left is in the middle of the cell.
      // We create a new material at the end of the defined materials
      // that has volume-averaged cross sections
      if ((vib_pos_left - minp > eps) and (maxp - vib_pos_left > eps))
      {
        // It is not implemented when
        // vib_pos_left and vib_pos_right are in the middle of the same cell
        Assert(
          (vib_pos_righ - minp > eps and maxp - vib_pos_righ > eps) == false,
          ExcNotImplemented());

        // Calculate the fraction of the cell occupied by the bar
        frac = (maxp - vib_pos_left) / (maxp - minp);

        mat_no_bar = materials.get_original_material_id<dim>(cell);
        new_mat = n_mats;
        indices_changed.push_back(cell->user_index());
        cells_changed.push_back(cell);
        cell->set_user_index(new_user_id);
        materials.create_new_mixed_mat(new_mat, frac, mat_bar,
          mat_no_bar, cell->user_index());

        cell_cout << " Left in the Middle";
        cell_cout << " User Index: " << cell->user_index();
        cell_cout << " vib_pos_left: " << vib_pos_left;
        cell_cout << " minp: " << minp;
        cell_cout << " maxp: " << maxp;
        cell_cout << " frac " << frac;
        cell_cout << " new_mat " << new_mat;
        cell_cout << " mat_bar " << mat_bar;
        cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
      }
      // The vib_pos_right is in the middle of the cell.
      // We create a new material at the end of the defined materials
      // that has volume-averaged cross sections
      else if ((vib_pos_righ - minp > eps) and (maxp - vib_pos_righ > eps))
      {
        // Calculate the fraction of the cell occupied by the bar
        frac = (vib_pos_righ - minp) / (maxp - minp);

        mat_no_bar = materials.get_original_material_id<dim>(cell);
        new_mat = n_mats + 1;
        indices_changed.push_back(cell->user_index());
        cells_changed.push_back(cell);
        cell->set_user_index(new_user_id + 1);
        materials.create_new_mixed_mat(new_mat, frac, mat_bar,
          mat_no_bar, cell->user_index());

        cell_cout << " Right in the Middle";
        cell_cout << " User Index: " << cell->user_index();
        cell_cout << " vib_pos_righ: " << vib_pos_righ;
        cell_cout << " minp: " << minp;
        cell_cout << " maxp: " << maxp;
        cell_cout << " frac " << frac;
        cell_cout << " new_mat " << new_mat;
        cell_cout << " mat_bar " << mat_bar;
        cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
      }
      // The bar occupy all the cell
      else if (vib_pos_left - minp < eps and maxp - vib_pos_righ < eps)
      {
        materials.set_materials_id(cell->user_index(), mat_bar);

        cell_cout << " The bar is here ";
        cell_cout << " User Index: " << cell->user_index();
        cell_cout << " mat_bar " << mat_bar << std::endl;

      }
      // The bar does no occupy any space in the cell
      else
      {
        mat_no_bar = materials.get_original_material_id<dim>(cell);
        materials.set_materials_id(cell->user_index(), mat_no_bar);

        cell_cout << " The bar is NOT here ";
        cell_cout << " User Index: " << cell->user_index();
        cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
      }
    }
    cell_cout << " Number of cells changed " << indices_changed.size()
              << std::endl;
  }

/**
 * @brief
 */
template <>
  void Perturbation<2>::move_volume_homogenized (
    const std::vector<double> &vib_pos,
    const unsigned int &mat_bar,
    std::vector<unsigned int> &indices_changed,
    std::vector<typename DoFHandler<2>::active_cell_iterator> &cells_changed)
  {

    std::vector<double> maxp(2);
    std::vector<double> minp(2);
    unsigned int mat_no_bar;
    unsigned int new_mat = n_mats_init;
    const double eps = 1e-8;
    double frac;
    unsigned int new_user_id = materials.n_assemblies;

    ConditionalOStream cell_cout(std::cout, false);
//auto cell = dof_handler.begin_active();
    auto endc = dof_handler.end();
    for (auto cell = dof_handler.begin_active(); cell != endc; ++cell)
    {
      // plant_bar_pos = cell->user_index() % n_assemblies_per_plane;
      //if (bar_in_position[plant_bar_pos] - 1 == bar)
      //{
      cell_cout << "Cell " << cell << std::flush;

      for (unsigned int d = 0; d < 2; d++)
        getMaxMinVertex(cell, d, maxp[d], minp[d]);

      // The vib_pos_left is in the middle of the cell.
      // We create a new material at the end of the defined materials
      // that has volume-averaged cross sections
      if ((vib_pos[0] - minp[0] > eps) and (maxp[0] - vib_pos[0] > eps))
      {
        // It is not implemented when
        // vib_pos_left and vib_pos_right are in the middle of the same cell
        Assert(
          (vib_pos[0] - minp[0] > eps and maxp[0] - vib_pos[1] > eps) == false,
          ExcNotImplemented());

        // vib_pos[2] in the middle of the cell
        if ((vib_pos[2] - minp[1] > eps) and (maxp[1] - vib_pos[2] > eps))
        {
          // Calculate the fraction of the cell occupied by the bar
          frac = (maxp[0] - vib_pos[0]) / (maxp[0] - minp[0])
                 * (maxp[1] - vib_pos[2])
                 / (maxp[1] - minp[1]);

          mat_no_bar = materials.get_original_material_id<2>(cell);
          indices_changed.push_back(cell->user_index());
          cells_changed.push_back(cell);
          cell->set_user_index(new_user_id);
          materials.create_new_mixed_mat(new_mat, frac, mat_bar,
            mat_no_bar, cell->user_index());

          cell_cout << " Left in the Middle, Down in the Middle ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " frac " << frac;
          cell_cout << " new_mat " << new_mat;
          cell_cout << " mat_bar " << mat_bar;
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
          new_mat++;
          new_user_id++;
        }
        // vib_pos[3] in the middle of the cell
        else if ((vib_pos[3] - minp[1] > eps)
                 and (maxp[1] - vib_pos[3] > eps))
        {
          // Calculate the fraction of the cell occupied by the bar
          frac = (maxp[0] - vib_pos[0]) / (maxp[0] - minp[0])
                 * (vib_pos[3] - minp[1])
                 / (maxp[1] - minp[1]);

          mat_no_bar = materials.get_original_material_id<2>(cell);
          indices_changed.push_back(cell->user_index());
          cells_changed.push_back(cell);
          cell->set_user_index(new_user_id);
          materials.create_new_mixed_mat(new_mat, frac, mat_bar,
            mat_no_bar, cell->user_index());

          cell_cout << " Left in the Middle, Up in the Middle ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " frac " << frac;
          cell_cout << " new_mat " << new_mat;
          cell_cout << " mat_bar " << mat_bar;
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
          new_mat++;
          new_user_id++;
        }
        // The bar occupy all the cell in y
        else if (vib_pos[2] - minp[1] < eps
                 and maxp[1] - vib_pos[3] < eps)
        {
          // Calculate the fraction of the cell occupied by the bar
          frac = (maxp[0] - vib_pos[0]) / (maxp[0] - minp[0]);

          mat_no_bar = materials.get_original_material_id<2>(cell);
          indices_changed.push_back(cell->user_index());
          cells_changed.push_back(cell);
          cell->set_user_index(new_user_id);
          materials.create_new_mixed_mat(new_mat, frac, mat_bar,
            mat_no_bar, cell->user_index());

          cell_cout << " Left in the Middle, bar here";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " frac " << frac;
          cell_cout << " new_mat " << new_mat;
          cell_cout << " mat_bar " << mat_bar;
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
          new_mat++;
          new_user_id++;
        }
        // The bar does no occupy any space in the cell
        else
        {
          mat_no_bar = materials.get_original_material_id<2>(cell);
          materials.set_materials_id(cell->user_index(), mat_no_bar);

          cell_cout << " The bar is NOT here ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
        }
      }
      // The vib_pos_right is in the middle of the cell.
      // We create a new material at the end of the defined materials
      // that has volume-averaged cross sections
      else if ((vib_pos[1] - minp[0] > eps)
               and (maxp[0] - vib_pos[1] > eps))
      {
        // vib_pos[2] in the middle of the cell
        if ((vib_pos[2] - minp[1] > eps) and (maxp[1] - vib_pos[2] > eps))
        {
          // Calculate the fraction of the cell occupied by the bar
          frac = (maxp[0] - vib_pos[1]) / (maxp[0] - minp[0])
                 * (maxp[1] - vib_pos[2])
                 / (maxp[1] - minp[1]);

          mat_no_bar = materials.get_original_material_id<2>(cell);
          indices_changed.push_back(cell->user_index());
          cells_changed.push_back(cell);
          cell->set_user_index(new_user_id);
          materials.create_new_mixed_mat(new_mat, frac, mat_bar,
            mat_no_bar, cell->user_index());

          cell_cout << " Right in the Middle, Down in the Middle ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " frac " << frac;
          cell_cout << " new_mat " << new_mat;
          cell_cout << " mat_bar " << mat_bar;
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
          new_mat++;
          new_user_id++;
        }
        else if ((vib_pos[3] - minp[1] > eps)
                 and (maxp[1] - vib_pos[3] > eps))
        {
          // Calculate the fraction of the cell occupied by the bar
          frac = (vib_pos[1] - minp[0]) / (maxp[0] - minp[0])
                 * (vib_pos[3] - minp[1])
                 / (maxp[1] - minp[1]);

          mat_no_bar = materials.get_original_material_id<2>(cell);
          indices_changed.push_back(cell->user_index());
          cells_changed.push_back(cell);
          cell->set_user_index(new_user_id);
          materials.create_new_mixed_mat(new_mat, frac, mat_bar,
            mat_no_bar, cell->user_index());

          cell_cout << " Right in the Middle, Up in the Middle ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " frac " << frac;
          cell_cout << " new_mat " << new_mat;
          cell_cout << " mat_bar " << mat_bar;
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
          new_mat++;
          new_user_id++;
        }
        // The bar occupy all the cell in y
        else if (vib_pos[2] - minp[1] < eps
                 and maxp[1] - vib_pos[3] < eps)
        {
          // Calculate the fraction of the cell occupied by the bar
          frac = (vib_pos[1] - minp[0]) / (maxp[0] - minp[0]);

          mat_no_bar = materials.get_original_material_id<2>(cell);
          indices_changed.push_back(cell->user_index());
          cells_changed.push_back(cell);
          cell->set_user_index(new_user_id);
          materials.create_new_mixed_mat(new_mat, frac, mat_bar,
            mat_no_bar, cell->user_index());

          cell_cout << " Right in the Middle, bar here";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " frac " << frac;
          cell_cout << " new_mat " << new_mat;
          cell_cout << " mat_bar " << mat_bar;
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
          new_mat++;
          new_user_id++;
        }
        // The bar does no occupy any space in the cell
        else
        {
          mat_no_bar = materials.get_original_material_id<2>(cell);
          materials.set_materials_id(cell->user_index(), mat_no_bar);

          cell_cout << " The bar is NOT here ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
        }
      }
      // The bar occupy all the cell in x direction
      else if (vib_pos[0] - minp[0] < eps and maxp[0] - vib_pos[1] < eps)
      {
        // vib_pos[2] in the middle of the cell
        if ((vib_pos[2] - minp[1] > eps) and (maxp[1] - vib_pos[2] > eps))
        {
          // Calculate the fraction of the cell occupied by the bar
          frac = (maxp[1] - vib_pos[2]) / (maxp[1] - minp[1]);

          mat_no_bar = materials.get_original_material_id<2>(cell);
          indices_changed.push_back(cell->user_index());
          cells_changed.push_back(cell);
          cell->set_user_index(new_user_id);
          materials.create_new_mixed_mat(new_mat, frac, mat_bar,
            mat_no_bar, cell->user_index());

          cell_cout << " Right in the Middle, Down in the Middle ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " frac " << frac;
          cell_cout << " new_mat " << new_mat;
          cell_cout << " mat_bar " << mat_bar;
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
          new_mat++;
          new_user_id++;
        }
        // vib_pos[3] in the middle of the cell
        else if ((vib_pos[3] - minp[1] > eps)
                 and (maxp[1] - vib_pos[3] > eps))
        {
          // Calculate the fraction of the cell occupied by the bar
          frac = (vib_pos[3] - minp[1]) / (maxp[1] - minp[1]);

          mat_no_bar = materials.get_original_material_id<2>(cell);
          indices_changed.push_back(cell->user_index());
          cells_changed.push_back(cell);
          cell->set_user_index(new_user_id);
          materials.create_new_mixed_mat(new_mat, frac, mat_bar,
            mat_no_bar, cell->user_index());

          cell_cout << " Right in the Middle, Up in the Middle ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " frac " << frac;
          cell_cout << " new_mat " << new_mat;
          cell_cout << " mat_bar " << mat_bar;
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
          new_mat++;
          new_user_id++;
        }
        // The bar occupy all the cell in y
        else if (vib_pos[2] - minp[1] < eps
                 and maxp[1] - vib_pos[3] < eps)
        {
          materials.set_materials_id(cell->user_index(), mat_bar);

          cell_cout << " The bar is here ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " mat_bar " << mat_bar << std::endl;

        }
        // The bar does not occupy any space in the cell
        else
        {
          mat_no_bar = materials.get_original_material_id<2>(cell);
          materials.set_materials_id(cell->user_index(), mat_no_bar);

          cell_cout << " The bar is NOT here ";
          cell_cout << " User Index: " << cell->user_index();
          cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
        }
      }
      // The bar does not occupy any space in the cell
      else
      {
        mat_no_bar = materials.get_original_material_id<2>(cell);
        materials.set_materials_id(cell->user_index(), mat_no_bar);

        cell_cout << " The bar is NOT here ";
        cell_cout << " User Index: " << cell->user_index();
        cell_cout << " mat_no_bar " << mat_no_bar << std::endl;
      }
    }
  }

template void Perturbation<1>::move_volume_homogenized (
  const std::vector<double> &vib_pos,
  const unsigned int &mat_bar,
  std::vector<unsigned int> &indices_changed,
  std::vector<typename DoFHandler<1>::active_cell_iterator> &cells_changed);

/*template void Perturbation<2>::move_volume_homogenized (
 const std::vector<double> &vib_pos,
 const unsigned int &mat_bar,
 std::vector<unsigned int> &indices_changed,
 std::vector<typename DoFHandler<2>::active_cell_iterator> &cells_changed);*/

template void Perturbation<3>::move_volume_homogenized (
  const std::vector<double> &vib_pos,
  const unsigned int &mat_bar,
  std::vector<unsigned int> &indices_changed,
  std::vector<typename DoFHandler<3>::active_cell_iterator> &cells_changed);

/**
 * @brief
 */
template <int dim>
  void Perturbation<dim>::get_read_xs_file (const std::string &xs_file)
  {
// perturbed_xs
    // These checks guard user input, so they have to be AssertRelease: the
    // deal.II Assert they replace is compiled out in Release, which is the only
    // configuration this code runs in, and a missing or malformed file then
    // left the tables empty and the transient unperturbed without a word.
    AssertRelease(fexists(xs_file),
      "The Read_XS_Filename does not exist: " + xs_file);
    std::ifstream input(xs_file.c_str(), std::ios::in);
    std::string str, keyword;
// unsigned int mat;

    // The interpolation below writes both energy groups by hand.
    AssertRelease(materials.get_n_groups() == 2,
      "Type_Perturbation = Read_XS_File is implemented for 2 energy groups");

    unsigned int n_perturbed_materials = 0, n_time_steps = 0;
    double dob;
    unsigned int uint;
    const unsigned int n_xsecs = 9;

// for every line
    for (std::string line; getline(input, line);)
    {
      std::istringstream iss(line);
      keyword.clear();
      iss >> keyword;

      if (is_commentary(keyword))
        continue;
      // First definition Material and XSecs:
      else if (keyword == "N_Perturbed_Materials")
      {
        verbose_cout << "    N_Perturbed_Materials " << std::flush;
        iss >> n_perturbed_materials;
        AssertRelease(!iss.fail(),
          "It must be defined the number N_Perturbed_Materials!");
        perturbed_xs.resize(n_perturbed_materials);
        perturbed_materials.resize(n_perturbed_materials);
        verbose_cout << n_perturbed_materials << "   Done! " << std::endl;
      }
      else if (keyword == "Perturbed_Materials")
      {
        verbose_cout << "    Perturbed_Materials " << std::flush;
        int number;
        for (unsigned int i = 0; i < n_perturbed_materials; i++)
        {
          iss >> number;
          AssertRelease(!iss.fail(),
            "Enough perturbed_materials must be defined!");
          perturbed_materials[i] = number - 1;
        }
        if (verbose_cout.is_active())
          print_vector(perturbed_materials, false);

        verbose_cout << " Done! " << std::endl;
      }
      else if (keyword == "N_Time_Steps")
      {
        verbose_cout << "    N_Time_Steps " << std::flush;
        iss >> n_time_steps;
        AssertRelease(!iss.fail(),
          "It must be defined the number N_Time_Steps!");
        AssertRelease(n_time_steps > 1,
          "N_Time_Steps must be at least 2 to interpolate between them");
        verbose_cout << n_time_steps << "   Done! " << std::endl;
        perturbed_times.resize(n_time_steps);
      }
      else if (keyword == "XSECS")
      {
        verbose_cout << "  parsing XSecs..." << std::endl;

        // Resize perturbed_materials
        perturbed_xs.resize(n_time_steps);
        for (unsigned int t = 0; t < n_time_steps; t++)
        {
          perturbed_xs[t].resize(n_perturbed_materials);
          for (unsigned int mat = 0; mat < n_perturbed_materials; mat++)
            perturbed_xs[t][mat].resize(n_xsecs);
        }

        for (unsigned int t = 0; t < n_time_steps; t++)
        {
          str = get_new_valid_line(input, line);
          std::istringstream iss(line);
          iss >> str;
          AssertRelease(str == "Time", "It is expected a Time");

          iss >> dob;
          AssertRelease(!iss.fail(), "Every Time entry must carry its time");
          // The message of an AssertRelease is built whether or not the
          // condition holds, so perturbed_times[t - 1] cannot appear in it
          // unless t is known to be positive.
          if (t > 0)
            AssertRelease(dob > perturbed_times[t - 1],
              "The Time entries must be strictly increasing, found "
              + num_to_str(dob) + " after "
              + num_to_str(perturbed_times[t - 1]));
          perturbed_times[t] = dob;
          verbose_cout << "      Time " << perturbed_times[t]
                       << std::endl;

          for (unsigned int mat = 0; mat < n_perturbed_materials; mat++)
          {
            str = get_new_valid_line(input, line);

            std::istringstream iss(line);
            iss >> uint;
            AssertRelease((uint - 1) == perturbed_materials[mat],
              "The line must begin by the perturbed material: "
              + num_to_str(uint));

            for (unsigned int xs = 0; xs < n_xsecs; xs++)
            {
              // sigma_tr1
              iss >> dob;
              AssertRelease(!iss.fail(),
                "Every perturbed material needs " + num_to_str(n_xsecs)
                + " cross sections at time "
                + num_to_str(perturbed_times[t]));
              perturbed_xs[t][mat][xs] = dob;
            }
            verbose_cout << "      ";
            if (verbose_cout.is_active())
              print_vector(perturbed_xs[t][mat]);
          }
        }
      }
    }

    // A file that parses but defines nothing would leave move_read_xs_file()
    // with an empty table, which is exactly the silent no-op this feature used
    // to be. Say so instead.
    AssertRelease(!perturbed_times.empty() and !perturbed_materials.empty(),
      "No perturbation was read from " + xs_file
      + ": it must define N_Perturbed_Materials, Perturbed_Materials,"
        " N_Time_Steps and an XSECS block");
  }

/**
 * @brief
 */
template <int dim>
  void Perturbation<dim>::read_xml_final_file (const std::string &xml_file)
  {
    verbose_cout << "parse_forest_xs...  " << xml_file << std::endl;
    AssertRelease(fexists(xml_file), "forest_file doesn't exist");
    unsigned int n_mats;
    XMLInput::InputMat input;
    input.load(xml_file);
    const unsigned int n_groups = materials.get_n_groups();
    AssertRelease(input.get_n_groups() == n_groups,
      "n_groups in xml file does not match " + num_to_str(n_groups)
      + " vs "
      + num_to_str(input.get_n_groups()));

// Resize containers
    n_mats = input.get_n_mat();
    verbose_cout << "n_mats: " << n_mats << std::endl;

// Resize Containers
    final_sigma_t.resize(n_groups, std::vector<double>(n_mats));
    final_sigma_tr.resize(n_groups, std::vector<double>(n_mats));
    final_sigma_s.resize(n_groups,
      std::vector<std::vector<double> >(n_groups,
        std::vector<double>(n_mats)));
//chi.resize(n_groups, std::vector<double>(n_mats));
    final_sigma_r.resize(n_groups, std::vector<double>(n_mats));
    final_nu_sigma_f.resize(n_groups, std::vector<double>(n_mats));
    final_sigma_f.resize(n_groups, std::vector<double>(n_mats));

    for (unsigned int mat = 0; mat < n_mats; ++mat)
    {
      verbose_cout << "  Material " << mat << std::endl;
      AssertRelease(input.xs[mat].id == mat, "Error in mat ids");
      for (unsigned int from_g = 0; from_g < n_groups; ++from_g)
      {
        verbose_cout << "    Group " << from_g + 1 << std::endl;
        AssertRelease(input.xs[mat].exist_sigma_t,
          "Sigma_t does not exist");
        AssertRelease(input.xs[mat].exist_sigma_s,
          "Sigma_s does not exist");
        AssertRelease(input.xs[mat].exist_chi, "Chi does not exist");
        AssertRelease(input.xs[mat].exist_nu_sigma_f,
          "Nu Sigma_f does not exist");

        // sigma_t
        final_sigma_t[from_g][mat] = input.xs[mat].sigma_tr[from_g];
        verbose_cout << "        sigma_t_" << from_g + 1 << " = "
                     << final_sigma_t[from_g][mat]
                     << std::endl;

        if (input.xs[mat].exist_sigma_tr)
          final_sigma_tr[from_g][mat] = input.xs[mat].sigma_tr[from_g];
        else
          final_sigma_tr[from_g][mat] = input.xs[mat].sigma_t[from_g];

        verbose_cout << "        sigma_tr_" << from_g + 1 << " = "
                     << final_sigma_tr[from_g][mat]
                     << std::endl;

        // nu_sigma_f
        final_nu_sigma_f[from_g][mat] = input.xs[mat].nu_sigma_f[from_g];
        verbose_cout << "        nu_sigma_fv_" << from_g + 1 << " = "
                     << final_nu_sigma_f[from_g][mat]
                     << std::endl;

        // sigma_r
        final_sigma_r[from_g][mat] = input.xs[mat].sigma_r[from_g];
        verbose_cout << "        nu_sigma_fv_" << from_g + 1 << " = "
                     << final_nu_sigma_f[from_g][mat]
                     << std::endl;

        // sigma_f
        // If sigma_f exists get it if not use nusigf instead
        if (!input.xs[mat].exist_sigma_f)
        {
          input.xs[mat].sigma_f = input.xs[mat].nu_sigma_f;
          input.xs[mat].exist_sigma_f = true;
        }
        final_sigma_f[from_g][mat] = input.xs[mat].sigma_f[from_g];
        verbose_cout << "        sigma_f_" << from_g + 1 << " = "
                     << final_sigma_f[from_g][mat]
                     << std::endl;

        // sigma_s
        for (unsigned int to_g = 0; to_g < n_groups; ++to_g)
        {
          // Be careful because in input.xs sigma_s is in a different way
          // Also be careful because we define sigma_s negative!
          final_sigma_s[from_g][to_g][mat] =
                                             input.xs[mat].sigma_s[to_g][from_g];

          verbose_cout << "        sigma_s_intergroup_" << from_g + 1
                       << "->"
                       << to_g + 1 << " = "
                       << final_sigma_s[from_g][to_g][mat]
                       << std::endl;
        }
      }
    }
  }

/**
 * @brief Interpolate every cross section from the value it started the
 *        transient with to the one read by read_xml_final_file().
 *
 * The move is linear over the whole run, so at Time_End the reactor sits
 * exactly on the cross sections of Read_XML_Filename.
 */
template <int dim>
  void Perturbation<dim>::move_read_xml_file (double sim_time)
  {
    AssertRelease(!final_sigma_r.empty(),
      "move_read_xml_file: no final cross sections were read");

    const unsigned int n_groups = materials.get_n_groups();
    const unsigned int n_mats = materials.get_n_mats();
    AssertRelease(final_sigma_r[0].size() >= n_mats,
      "The Read_XML_Filename defines " + num_to_str(
        static_cast<unsigned int>(final_sigma_r[0].size()))
      + " materials, fewer than the " + num_to_str(n_mats) + " of the reactor");

    // Clamped so that a step landing a few ulp past Time_End does not
    // extrapolate past the final state.
    double frac = sim_time / xml_end_time;
    frac = std::min(1.0, std::max(0.0, frac));

    verbose_cout << "Update XS towards the final XML...   t= " << sim_time
                 << ", " << frac << std::endl;


    for (unsigned int mat = 0; mat < n_mats; mat++)
      for (unsigned int g = 0; g < n_groups; g++)
      {
        materials.set_sigma_tr(
          (1.0 - frac) * init_sigma_tr[g][mat] + frac * final_sigma_tr[g][mat],
          g, mat);
        materials.set_sigma_t(
          (1.0 - frac) * init_sigma_t[g][mat] + frac * final_sigma_t[g][mat], g,
          mat);
        materials.set_sigma_r(
          (1.0 - frac) * init_sigma_r[g][mat] + frac * final_sigma_r[g][mat], g,
          mat);
        // make_critical() divided the fission cross sections by keff before
        // save_initial_xsec() recorded them, so the initial values are already
        // critical while the ones read from the XML are raw. Only the second
        // half of the blend carries the division.
        materials.set_sigma_f(
          (1.0 - frac) * init_sigma_f[g][mat]
          + frac * final_sigma_f[g][mat] / materials.keff, g, mat);
        materials.set_nu_sigma_f(
          (1.0 - frac) * init_nu_sigma_f[g][mat]
          + frac * final_nu_sigma_f[g][mat] / materials.keff, g, mat);

        for (unsigned int to_g = 0; to_g < n_groups; to_g++)
          if (g != to_g)
            materials.set_sigma_s(
              (1.0 - frac) * init_sigma_s[g][to_g][mat]
              + frac * final_sigma_s[g][to_g][mat], g, to_g, mat);
      }
  }

/**
 * @brief Draw the single random cross-section perturbation of Random_XS.
 *
 * Every material has seven of its cross sections moved by up to
 * XS_Perturbation_Fraction, the same seven and the same bound that ROMStatic
 * samples for its test configurations. The draw happens once, here, and is then
 * held for the whole transient, so the run is a randomised step rather than
 * noise. The seed is fixed so that the same input gives the same reactor twice.
 */
template <int dim>
  void Perturbation<dim>::get_random_xs ()
  {
    const unsigned int n_groups = materials.get_n_groups();
    AssertRelease(n_groups == 2,
      "Type_Perturbation = Random_XS is implemented for 2 energy groups");

    const double frac = prm.get_double("XS_Perturbation_Fraction");
    AssertRelease(frac > 0.0,
      "Type_Perturbation = Random_XS needs XS_Perturbation_Fraction > 0");

    const unsigned int n_mats = materials.get_n_mats();
    random_xs.resize(n_mats * 7);

    const unsigned int seed = 19;
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(1.0 - frac, 1.0 + frac);

    for (unsigned int mat = 0; mat < n_mats; mat++)
    {
      random_xs[mat * 7 + 0] = init_sigma_r[0][mat] * dist(gen);
      random_xs[mat * 7 + 1] = init_sigma_r[1][mat] * dist(gen);
      random_xs[mat * 7 + 2] = init_sigma_s[0][1][mat] * dist(gen);
      random_xs[mat * 7 + 3] = init_nu_sigma_f[0][mat] * dist(gen);
      random_xs[mat * 7 + 4] = init_nu_sigma_f[1][mat] * dist(gen);
      random_xs[mat * 7 + 5] = init_sigma_tr[0][mat] * dist(gen);
      random_xs[mat * 7 + 6] = init_sigma_tr[1][mat] * dist(gen);
    }

    verbose_cout << "  Random_XS: " << n_mats
                 << " materials perturbed by up to " << frac << std::endl;
  }

/**
 * @brief Apply the draw of get_random_xs() from t > 0 onwards.
 */
template <int dim>
  void Perturbation<dim>::move_random_xs (double sim_time)
  {
    AssertRelease(!random_xs.empty(),
      "move_random_xs: no random perturbation was drawn");

    const unsigned int n_mats = materials.get_n_mats();
    for (unsigned int mat = 0; mat < n_mats; mat++)
    {
      const bool on = (sim_time > 0.0);
      materials.set_sigma_r(
        on ? random_xs[mat * 7 + 0] : init_sigma_r[0][mat], 0, mat);
      materials.set_sigma_r(
        on ? random_xs[mat * 7 + 1] : init_sigma_r[1][mat], 1, mat);
      materials.set_sigma_s(
        on ? random_xs[mat * 7 + 2] : init_sigma_s[0][1][mat], 0, 1, mat);
      // No division by keff here: random_xs was drawn from init_nu_sigma_f,
      // which make_critical() had already scaled before save_initial_xsec()
      // recorded it.
      materials.set_nu_sigma_f(
        on ? random_xs[mat * 7 + 3] : init_nu_sigma_f[0][mat], 0, mat);
      materials.set_nu_sigma_f(
        on ? random_xs[mat * 7 + 4] : init_nu_sigma_f[1][mat], 1, mat);
      materials.set_sigma_tr(
        on ? random_xs[mat * 7 + 5] : init_sigma_tr[0][mat], 0, mat);
      materials.set_sigma_tr(
        on ? random_xs[mat * 7 + 6] : init_sigma_tr[1][mat], 1, mat);
      // Both readers take sigma_t = sigma_tr
      materials.set_sigma_t(
        on ? random_xs[mat * 7 + 5] : init_sigma_t[0][mat], 0, mat);
      materials.set_sigma_t(
        on ? random_xs[mat * 7 + 6] : init_sigma_t[1][mat], 1, mat);
    }
  }

/*
 * @brief
 */
template <int dim>
  void Perturbation<dim>::move_read_xs_file (double sim_time)
  {
    double frac;
    unsigned int pert_mat;
    double sigma_tr1, sigma_tr2, sigma_a1, sigma_a2;
    double nu_sigma_f1, nu_sigma_f2, sigma_f1, sigma_f2, sigma_12;

    // The last tabulated time closes the last interval rather than opening a
    // new one; the loop used to run to perturbed_times.size() and read one past
    // the end of the table.
    AssertRelease(!perturbed_times.empty(),
      "move_read_xs_file: no cross section table was read");

    // The transient accumulates its time step by step, so landing exactly on
    // the last tabulated time overshoots it by a few ulp. Allow that much
    // slack, but not a run that genuinely outlasts the table.
    const double span = perturbed_times.back() - perturbed_times.front();
    const double tol = 1e-9 * std::max(1.0, std::abs(span));
    AssertRelease(
      sim_time >= perturbed_times.front() - tol
      and sim_time <= perturbed_times.back() + tol,
      "The Read_XS_File table covers t = " + num_to_str(perturbed_times.front())
      + " to " + num_to_str(perturbed_times.back())
      + ", which does not reach t = " + num_to_str(sim_time));

    for (unsigned int st = 0; st + 1 < perturbed_times.size(); st++)
      if (sim_time >= perturbed_times[st] - tol
          and (sim_time < perturbed_times[st + 1]
               or st + 2 == perturbed_times.size()))
      {
        frac = (sim_time - perturbed_times[st])
               / (perturbed_times[st + 1] - perturbed_times[st]);
        frac = std::min(1.0, std::max(0.0, frac));
        verbose_cout << "Update XS...   t= " << sim_time << ", " << frac
                     << std::endl;
        for (unsigned int mat = 0; mat < perturbed_materials.size(); mat++)
        {
          // Group 1
          pert_mat = perturbed_materials[mat];
          sigma_tr1 = (1.0 - frac) * perturbed_xs[st][mat][0]
                      + frac * perturbed_xs[st + 1][mat][0];
          sigma_a1 = (1.0 - frac) * perturbed_xs[st][mat][1]
                     + frac * perturbed_xs[st + 1][mat][1];
          nu_sigma_f1 = (1.0 - frac) * perturbed_xs[st][mat][2]
                        + frac * perturbed_xs[st + 1][mat][2];
          sigma_f1 = (1.0 - frac) * perturbed_xs[st][mat][3]
                     + frac * perturbed_xs[st + 1][mat][3];
          sigma_12 = (1.0 - frac) * perturbed_xs[st][mat][4]
                     + frac * perturbed_xs[st + 1][mat][4];
          sigma_tr2 = (1.0 - frac) * perturbed_xs[st][mat][5]
                      + frac * perturbed_xs[st + 1][mat][5];
          sigma_a2 = (1.0 - frac) * perturbed_xs[st][mat][6]
                     + frac * perturbed_xs[st + 1][mat][6];
          nu_sigma_f2 = (1.0 - frac) * perturbed_xs[st][mat][7]
                        + frac * perturbed_xs[st + 1][mat][7];
          sigma_f2 = (1.0 - frac) * perturbed_xs[st][mat][8]
                     + frac * perturbed_xs[st + 1][mat][8];

          materials.set_sigma_tr(sigma_tr1, 0, pert_mat);
          materials.set_sigma_tr(sigma_tr2, 1, pert_mat);
          // Both readers take sigma_t = sigma_tr
          materials.set_sigma_t(sigma_tr1, 0, pert_mat);
          materials.set_sigma_t(sigma_tr2, 1, pert_mat);
          materials.set_sigma_r(sigma_a1 + sigma_12, 0, pert_mat);
          materials.set_sigma_r(sigma_a2, 1, pert_mat);
          materials.set_nu_sigma_f(nu_sigma_f1 / materials.keff, 0, pert_mat);
          materials.set_nu_sigma_f(nu_sigma_f2 / materials.keff, 1, pert_mat);
          materials.set_sigma_f(sigma_f1 / materials.keff, 0, pert_mat);
          materials.set_sigma_f(sigma_f2 / materials.keff, 1, pert_mat);
          materials.set_sigma_s(sigma_12, 0, 1, pert_mat);
        }
      }
  }

/*
 * @brief Restore the user indices.
 */
template <int dim>
  void Perturbation<dim>::restore_indices ()
  {

    for (unsigned int i = 0; i < indices_changed.size(); i++)
    {
      cells_changed[i]->set_user_index(indices_changed[i]);
    }

    cells_changed.clear();
    indices_changed.clear();
  }

/**
 * @brief Exact perturbation for 1D_UOX_FA defined in:
 *  Carreño, A., Vidal-Ferràndiz, A., Ginestar, D., & Verdú, G. (2022).
 *  Frequency-domain models in the SPN approximation for neutron noise calculations.
 *  Progress in Nuclear Energy, 148, 104233.
 *  https://doi.org/10.1016/j.pnucene.2022.104233
 */
template <int dim>
  void Perturbation<dim>::perturbe_1D_UOX (
    const double sim_time,
    const unsigned int pert_mat)
  {

    /*    cout << "  perturbe 1D_UOX_ex2 at " << sim_time
     << " s with freq "
     << frequency
     << "   pert_mat  "
     << pert_mat
     << " materials.keff  "
     << materials.keff
     << std::endl;*/

// Absolute Values of deltaXS
// The phase is impose by the sin() -> -1j -> 90 deg
//double delta_Sigma_tr1 = 1.51160000e-03;
//double delta_Sigma_tr2 = 2.20256000e-03;
    double delta_Sigma_tr1 = 0.0;
    double delta_Sigma_tr2 = 0.0;
    double delta_Sigma_a1 = 3.14307000e-04;
    double delta_Sigma_a2 = 8.67176000e-04;
    double delta_nuSigma_f1 = 2.98814213e-05 / materials.keff;
    double delta_nuSigma_f2 = 5.50364059e-04 / materials.keff;
    double delta_Sigma_s12 = 2.94001400e-06;
//double delta_nuSigma_f2 = 5.50364059e-04/ materials.keff;
//double delta_nuSigma_f1 = 0.0/ materials.keff;
//double delta_Sigma_t1 = 0.0;
//double delta_Sigma_t2 = 0.0;
//double delta_Sigma_a1 = 0.0;
//double delta_Sigma_a2 = 0.0;
//double delta_nuSigma_f1 = 0.0;
//double delta_nuSigma_f2 = 0.0;
//double delta_Sigma_s12 = 0.0;

    double delta_Sigma_r1 = delta_Sigma_a1 + delta_Sigma_s12;
    double delta_Sigma_r2 = delta_Sigma_a2;

    const double sin_t = sin(2 * M_PI * frequency * sim_time);

// only used in SPN >= 3
    double sigma_t1 = init_sigma_t[0][pert_mat] + delta_Sigma_tr1 * sin_t;
    materials.set_sigma_t(sigma_t1, 0, pert_mat);
    double sigma_t2 = init_sigma_t[1][pert_mat] + delta_Sigma_tr2 * sin_t;
    materials.set_sigma_t(sigma_t2, 1, pert_mat);

    double sigma_tr1 = init_sigma_tr[0][pert_mat] + delta_Sigma_tr1 * sin_t;
    materials.set_sigma_tr(sigma_tr1, 0, pert_mat);
    double sigma_tr2 = init_sigma_tr[1][pert_mat] + delta_Sigma_tr2 * sin_t;
    materials.set_sigma_tr(sigma_tr2, 1, pert_mat);

    double sigma_r1 = init_sigma_r[0][pert_mat] + delta_Sigma_r1 * sin_t;
    materials.set_sigma_r(sigma_r1, 0, pert_mat);
    double sigma_r2 = init_sigma_r[1][pert_mat] + delta_Sigma_r2 * sin_t;
    materials.set_sigma_r(sigma_r2, 1, pert_mat);

// Before this function sigma_f and nu_sigma_f has been set to critical values
// This way, the  amplitude oscillation is also reduced by keff.
// We do not change sigma_f, only nu_sigma_f to not change the postprocess in any way.
//sigma_f = init_sigma_f[gr][pert_mat]
//        + frac_f * sin_t * init_sigma_f[gr][pert_mat];
//materials.set_sigma_f(sigma_f, gr, pert_mat);
    double nu_sigma_f1 = init_nu_sigma_f[0][pert_mat] + delta_nuSigma_f1 * sin_t;
    materials.set_nu_sigma_f(nu_sigma_f1, 0, pert_mat);
    double nu_sigma_f2 = init_nu_sigma_f[1][pert_mat] + delta_nuSigma_f2 * sin_t;
    materials.set_nu_sigma_f(nu_sigma_f2, 1, pert_mat);

// We only change sigma_s1->2 (the other values of sigma_s are not defined)
    double sigma_s12 = init_sigma_s[0][1][pert_mat] + delta_Sigma_s12 * sin_t;
    materials.set_sigma_s(sigma_s12, 0, 1, pert_mat);

//    std::cout  << std::scientific << std::setprecision(10)  << std::endl;
//    std::cout << " delta_sigma_r1 " << delta_Sigma_r1 << std::endl;
//    std::cout << " sigma_r1 " << sigma_r1 << std::endl;
//    std::cout << " init_sigma_r[0][pert_mat] " <<     init_sigma_r[0][pert_mat] << std::endl;

//std::cout << " suma " << sigma_s12 +  << std::endl;

//std::cout << std::setprecision(10) << " init_nu_sigma_f2 "
//          << init_nu_sigma_f[1][pert_mat] << std::endl;
//std::cout << " delta_nusigma_f2 " << delta_nuSigma_f2 << std::endl;
    /*
     std::cout << std::scientific << std::setprecision(7) << std::endl;
     std::cout << " delta_sigma_t1 " << delta_Sigma_t1 << std::endl;
     std::cout << " delta_sigma_t2 " << delta_Sigma_t2 << std::endl;
     std::cout << " delta_sigma_r1 " << delta_Sigma_r1 << std::endl;
     std::cout << " delta_sigma_r2 " << delta_Sigma_r2 << std::endl;
     std::cout << " delta_nusigma_f1 " << delta_nuSigma_f1 << std::endl;
     std::cout << " delta_nusigma_f2 " << delta_nuSigma_f2 << std::endl;
     std::cout << " delta_sigma_s12 " << delta_Sigma_s12 << std::endl;
     */
  }

/**
 * @brief Apply XS perturbation for a given amplitude factor alpha in [-range, range].
 *        Equivalent to modify_xsec (Sinus) with sin_t = alpha.
 *        Used for parametric snapshot generation without time integration.
 */
template <int dim>
void Perturbation<dim>::apply_xs_amplitude (double alpha)
{
  AssertRelease(mat_changing.size() == 1,
    "apply_xs_amplitude: only one perturbed material supported");
  AssertRelease(materials.get_n_groups() == 2,
    "apply_xs_amplitude: only implemented for 2 energy groups");
  AssertRelease(xs_pert_name == "all",
    "apply_xs_amplitude: only implemented for xs_pert_name == all");

  const unsigned int pert_mat = mat_changing[0];

  // Same amplitude decomposition as modify_xsec / Sinus
  const double delta_Sigma_r1 = amplitudes[1] + amplitudes[3];
  const double delta_Sigma_r2 = amplitudes[5];

  // --- Group 1 (fast) ---
  materials.set_sigma_t (init_sigma_t [0][pert_mat] + amplitudes[0] * alpha, 0, pert_mat);
  materials.set_sigma_tr(init_sigma_tr[0][pert_mat] + amplitudes[0] * alpha, 0, pert_mat);
  materials.set_sigma_r (init_sigma_r [0][pert_mat] + delta_Sigma_r1 * alpha, 0, pert_mat);
  materials.set_nu_sigma_f(init_nu_sigma_f[0][pert_mat]
                           + amplitudes[2] / materials.keff * alpha, 0, pert_mat);

  // --- Group 2 (thermal) ---
  materials.set_sigma_t (init_sigma_t [1][pert_mat] + amplitudes[4] * alpha, 1, pert_mat);
  materials.set_sigma_tr(init_sigma_tr[1][pert_mat] + amplitudes[4] * alpha, 1, pert_mat);
  materials.set_sigma_r (init_sigma_r [1][pert_mat] + delta_Sigma_r2 * alpha, 1, pert_mat);
  materials.set_nu_sigma_f(init_nu_sigma_f[1][pert_mat]
                           + amplitudes[6] / materials.keff * alpha, 1, pert_mat);

  // --- Scattering group 1 -> 2 ---
  materials.set_sigma_s(init_sigma_s[0][1][pert_mat]
                        + amplitudes[3] * alpha, 0, 1, pert_mat);
}

// Explicit instantiations (al final del fichero, junto a las demás)
// template class Perturbation<1>; etc. ya están

template class Perturbation<1> ;
template class Perturbation<2> ;
template class Perturbation<3> ;
