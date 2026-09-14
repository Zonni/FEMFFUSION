/**
 * @file   materials.h
 * @brief  InputMat class template Materials
 */

#ifndef MATERIALS_H
#define MATERIALS_H

#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/table.h>
#include <deal.II/lac/vector.h>
#include <deal.II/base/exceptions.h>

#include <deal.II/grid/tria_accessor.h>
#include <deal.II/grid/tria_iterator.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_accessor.h>

#include <iostream>
#include <fstream>
#include <sstream>

// This is for the .xml parser from boost
#include <map>
#include <string>
#include <vector>
#include <utility>

#include <slepceps.h>
#include <petscksp.h>
#include <petscdm.h>

#include <deal.II/lac/lapack_full_matrix.h>
#include <deal.II/lac/lapack_templates.h>
#include <deal.II/lac/lapack_support.h>

#include "../../include/femffusion.h"

using namespace dealii;

/**
 * @class Materials
 *
 * @brief Class for the cross sections.
 *
 *
 */
class Materials
{
  public:

  Materials (ConditionalOStream &verbose_cout);

  /**
   * @brief Read the cross sections from @p xsec_file and size every table.
   * This is the main entry point: it dispatches on @p xsec_type (XS2G, XSEC,
   * XML, Valkin), builds the geometry matrix from @p geo_ps and optionally
   * reads the delayed-neutron precursor data from @p precursors_file.
   */
  void reinit (const std::string &xsec_file,
    const std::string &xsec_type,
    const unsigned int n_groups,
    const std::vector<unsigned int> &n_assemblies_per_dim,
    unsigned int &n_assemblies,
    bool listen_to_material_id = false,
    std::vector<unsigned int> geo_ps = std::vector<unsigned int>(),
    const std::string precursors_file = "none");

  /**
   * @brief Re-create the material tables in memory from cross sections that
   * were computed elsewhere, bypassing any file. @p _new_xsec holds the
   * non-scattering data and @p _new_xsec_s the group-to-group scattering.
   */
  void reinit (unsigned int _n_mats,
    unsigned int _n_groups,
    std::vector<unsigned int> _materials_vector,
    std::vector<std::vector<std::vector<double>> > _new_xsec,
    std::vector<std::vector<std::vector<double>> > _new_xsec_s);

  /**
   * @brief Get the number of energy groups.
   * @return n_groups
   */
  unsigned int get_n_groups () const;

  /**
   * @brief Get the number of materials defined.
   * @return n_mats
   */
  unsigned int get_n_mats () const;

  /**
   * @brief Get the number of assemblies
   */
  unsigned int get_n_assemblies () const;

  /**
   * @brief Get the number of precursors groups.
   * @return n_precursors
   */
  unsigned int get_n_precursors () const;

  /**
   * @brief Set the number of delayed-neutron precursor groups and resize the
   * precursor tables accordingly.
   */
  void set_n_precursors (const unsigned int n_prec);

  /**
   * @brief Set the neutron velocity of an energy group (cm/s).
   */
  void set_velocity (
    const unsigned int group,
    double vel);

  /**
   * @brief Set the decay constant of a delayed-neutron precursor group (1/s).
   */
  void set_lambda_prec (
    const unsigned int group,
    double lambda);

  /**
   * @brief Set the delayed-neutron fraction of a precursor group.
   */
  void set_beta_prec (
    const unsigned int group,
    double beta);

  /**
   * Set the default 2 group spectra: 1.0, 0.0
   */
  void set_default_spectra ();


  /**
   * @brief Get the total delayed-neutron fraction (beta effective) of every material.
   */
  std::vector<double> get_delayed_fraction_sum ();

  /**
   * @brief Get the total delayed-neutron fraction (beta effective) of one material.
   */
  double get_delayed_fraction_sum (unsigned int mat) const;

  /**
   * @brief Get the neutron velocity (cm/s) of a group in a material.
   */
  double get_velocity (const unsigned int mat,
    const unsigned int group) const;

  /**
   * @brief Whether the cross sections carried neutron velocities.
   *
   * They come from the Velocity block of a .xsec file or from the .dyn.prm of
   * a noise run, so a plain static library has none, and everything that needs
   * them has to say so rather than read past the end of an empty table.
   */
  bool has_velocities () const
  {
    return !velocities_vector.empty();
  }

  /**
   * @brief Get the decay constant lambda (1/s) of a precursor group in a material.
   */
  double get_delayed_decay_constant (
    const unsigned int mat,
    const unsigned int precursor) const;

  /**
   * @brief Get the delayed-neutron fraction beta of a precursor group in a material.
   */
  double get_delayed_fraction (
    const unsigned int mat,
    const unsigned int precursor) const;

  /**
   * @brief Get the delayed-neutron fission spectrum: the fraction of neutrons
   * from @p precursor that are born in energy group @p group.
   */
  double get_delayed_spectra (
    const unsigned int mat,
    const unsigned int precursor,
    const unsigned int group) const;

  /**
   * @brief Get the prompt fission spectrum, i.e. the fraction of prompt
   * neutrons born in energy group @p group.
   */
  double get_prompt_spectra (
    const unsigned int mat,
    const unsigned int group) const;

  /**
   * @brief Drop all delayed-neutron precursor data and set n_precursors to zero,
   * turning the problem into a prompt-only one.
   */
  void remove_precursors ();

  /**
   * @brief Get a constant reference to materials_vector.
   */
  const std::vector<unsigned int>& get_materials_vector () const;

  /**
   * @brief Get a constant reference to get_geometry_matrix
   */
  const std::vector<std::vector<unsigned int> >& get_geometry_matrix () const;

  /**
   * @brief Get the material id of a cell given by its reference.
   * @return material_id
   */
  template <int dim>
    unsigned int get_material_id (
      typename DoFHandler<dim>::cell_iterator &cell) const;

  /**
   * @brief Get the original (before any vibration) material id of a cell given by its reference.
   * @return material_id
   */
  template <int dim>
    unsigned int get_original_material_id (
      typename DoFHandler<dim>::active_cell_iterator &cell) const;

  /**
   * @brief Override the material id assigned to one cell, addressed by its
   * cell user index.
   */
  void set_materials_id (
    const unsigned int cell_user_index,
    const unsigned int mat_id);

  /**
   * @brief Build the dim-dimensional table of material ids used to attach a
   * material to every cell of a structured grid.
   */
  template <int dim>
    void get_materials_table (
      Table<dim, types::material_id> &materials_table,
      const std::vector<unsigned int> &n_assemblies_per_dim);

  /**
   * @brief Return the plane number where the cell_index pertains
   */
  unsigned int plane (int cell_index) const;

  /**
   * @brief Set geometry_matrix from the  geometry_points structure.
   */
  void set_geometry_matrix (
    const std::vector<unsigned int> &assem_per_dim,
    const std::vector<unsigned int> &geo_ps);

  /**
   * @brief Set geometry_matrix from a string (from the input file)
   */
  void set_geometry_matrix (
    const std::vector<unsigned int> &assem_per_dim,
    const std::string &str);

  /**
   * @brief Get the transport cross section given energy group and the material id.
   * @return sigma_tr
   */
  double get_sigma_tr (
    const unsigned int group,
    const unsigned int mat) const;

  /**
   * @brief Get the total cross section given energy group and the material id.
   * @return sigma_t
   */
  double get_sigma_t (
    const unsigned int group,
    const unsigned int mat) const;

  /**
   * @brief Get the fission spectrum chi: the fraction of fission neutrons born
   * in energy group @p group.
   */
  double get_chi (
    const unsigned int group,
    const unsigned int mat) const;

  /**
   * @brief Get the fission production term chi(to_group) * nu_sigma_f(from_group),
   * i.e. the contribution of fissions induced in @p from_group to the
   * neutron source in @p to_group.
   */
  double get_xi_nu_sigma_f (
    const unsigned int from_group,
    const unsigned int to_group,
    const unsigned int mat) const;

  /**
   * @brief Get the fission production cross section nu*sigma_f (1/cm).
   */
  double get_nu_sigma_f (
    const unsigned int group,
    const unsigned int mat) const;

  /**
   * @brief Get the fission cross section sigma_f (1/cm).
   */
  double get_sigma_f (
    const unsigned int from_group,
    const unsigned int mat) const;

  /**
   * @brief Get nu*sigma_f of an energy group for every material.
   */
  std::vector<double> get_nu_sigma_f (unsigned int group) const;

  /**
   * @brief Get chi(to_group) * nu_sigma_f(from_group) for every material.
   */
  std::vector<double> get_xi_nu_sigma_f (
    const unsigned int from_group,
    const unsigned int to_group) const;

  /**
   * @brief Get the scattering cross section from @p from_group to @p to_group (1/cm).
   */
  double get_sigma_s (
    const unsigned int from_group,
    const unsigned int to_group,
    const unsigned int mat) const;

  /**
   * @brief Get the removal cross section sigma_r (1/cm), i.e. absorption plus
   * out-scattering from @p group.
   */
  double get_sigma_r (
    const unsigned int group,
    unsigned int mat) const;

  /**
   * @brief Get the transport cross section of an energy group for every material.
   */
  std::vector<double> get_sigma_tr (unsigned int group) const;

  /**
   * @brief Get the removal cross section of an energy group for every material.
   */
  std::vector<double> get_sigma_r (unsigned int group) const;

  /**
   * @brief Get the fission cross section of an energy group for every material.
   */
  std::vector<double> get_sigma_f (const unsigned int group) const;

  /**
   * @brief Get the group_i -> group_j scattering cross section for every material.
   */
  std::vector<double> get_sigma_s (
    const unsigned int group_i,
    const unsigned int group_j) const;

  /**
   * @brief Get the diffusion coefficient D = 1 / (3 * sigma_tr) (cm).
   */
  double get_diffusion_coefficient (
    const unsigned int group,
    const unsigned int mat) const;

  // ***********************************************************************************//
  // SOME SETTERS

  /**
   * @brief Set the set_sigma_f cross section of a given energy group and a material id.
   */
  void set_sigma_f (
    const double sigma_f,
    const unsigned int group,
    const unsigned int mat);

  /**
   * @brief Set nu*sigma_f of an energy group in one material.
   */
  void set_nu_sigma_f (
    const double nu_sigma_f,
    const unsigned int group,
    const unsigned int mat);

  /**
   * @brief Set the @p from_group -> @p to_group scattering cross section of one material.
   */
  void set_sigma_s (
    const double set_sigma_s,
    const unsigned int from_group,
    const unsigned int to_group,
    const unsigned int mat);

  /**
   * @brief Set the removal cross section of an energy group in one material.
   */
  void set_sigma_r (
    const double sigma_r,
    unsigned int group,
    unsigned int mat);

  /**
   * @brief Set the transport cross section of an energy group in one material.
   */
  void set_sigma_tr (
    const double sigma_r,
    unsigned int group,
    unsigned int mat);

  /**
   * @brief Set the total cross section of an energy group in one material.
   */
  void set_sigma_t (
    const double sigma_r,
    unsigned int group,
    unsigned int mat);

  /**
   * @brief Step perturbation (Type_Perturbation = Step_Change_Material):
   * replace every occurrence of material old_material[0] by old_material[1]
   * in the material map. @p old_material must have exactly two entries.
   */
  void change_mat_value (
    std::vector<unsigned int> old_material);

  /**
   * @brief Volume-weighted rod cusping treatment (Rod_Cusping_Method = volhom).
   * Append, or overwrite, material @p new_mat with the linear mix
   * frac * mat_bar + (1 - frac) * mat_no_bar, and assign it to the cell with
   * user index @p user_index. Two energy groups only.
   */
  void create_new_mixed_mat (
    const unsigned int averaged_mat,
    const double frac,
    const unsigned int mat_bar,
    const unsigned int mat_no_bar,
    const unsigned int user_index);

  /**
   * @brief Flux-weighted rod cusping treatment (Rod_Cusping_Method = fluxwei).
   * Same as create_new_mixed_mat() but weights the two materials by the
   * local fluxes @p flux_bar and @p flux_nobar as well as by @p frac.
   * Two energy groups only.
   */

  void create_new_mixed_mat_flux (
    const unsigned int new_mat,
    const double frac,
    const unsigned int mat_bar,
    const unsigned int mat_no_bar,
    const double flux_bar,
    const double flux_nobar,
    const unsigned int user_index);

  /**
   * @brief Force the system critical by dividing every fission cross section by
   * @p keff. The value is kept in the member keff, which the transient and
   * noise solvers use as their steady-state reference.
   */
  void make_critical (const double &keff);

  /**
   * @brief Overwrite a cross section of one material with @p new_xsec (one value
   * per energy group). @p xsec_type is "sigma_f" or "sigma_a"; for
   * "sigma_f" nu is kept constant so that sigma_f follows nu_sigma_f.
   */
  void modify_xsec (
    std::string xsec_type,
    unsigned int mat,
    std::vector<double> &delta_xsec);

  /**
   * @brief Build material @p new_mat by adding frac * inc_xsec_r to the removal
   * cross section of @p mat_no_bar, and assign it to cell @p user_index.
   * Used for partially inserted absorbers. Two energy groups only.
   */
  void create_new_added_mat (
    const unsigned int new_mat,
    const double frac,
    double inc_xsec_r,
    const unsigned int mat_no_bar,
    const unsigned int user_index);

  /**
   * @brief Add @p delta_xsec (one value per energy group) to a cross section of
   *        material @p mat. @p xsec_type is "sigma_f" or "sigma_a"; for
   *        "sigma_f" nu is held constant so that sigma_f follows nu_sigma_f.
   */
  void add_perturbation_xsec (
    std::string xsec_type,
    unsigned int mat,
    std::vector<double> &delta_xsec);

  /**
   * @brief Add the same @p coeff to a cross section of every material and group.
   */
  void add_perturbation_xsec (
    std::string xsec_type,
    double &coeff);

  /**
   * @brief Add a per-group @p delta_xsec to a cross section of every material.
   */
  void add_perturbation_xsec (
    std::string xsec_type,
    std::vector<double> &delta_xsec);

  /**
   * @brief Undo the matching add_perturbation_xsec() on material @p mat,
   *        restoring the unperturbed cross sections.
   */
  void remove_perturbation_xsec (
    std::string xsec_type,
    unsigned int mat,
    std::vector<double> &delta_xsec);

  /**
   * @brief Undo the matching add_perturbation_xsec() on every material.
   */
  void remove_perturbation_xsec (
    std::string xsec_type,
    double &coeff);

  /**
   * @brief Undo the matching per-group add_perturbation_xsec() on every material.
   */
  void remove_perturbation_xsec (
    std::string xsec_type,
    std::vector<double> &delta_xsec);

  /**
   * @brief Return true if a cell exists at this position, i.e. the geometry
   * matrix entry is not 0 (0 marks a hole outside the reactor).
   */
  bool exist (
    const unsigned int idx_x,
    const unsigned int idx_y,
    const unsigned int idx_z) const;

  unsigned int n_total_assemblies;
  std::vector<unsigned int> assem_per_dim;
  unsigned int n_assemblies;

  double keff;

  bool transient;
  bool listen_to_material_id;

  private:

  /*
   * @brief Builds the deal.ii Table<dim, types::material_id> materials_table.
   */
  template <int dim>
    Table<dim, types::material_id> build_materials_table (
      const std::vector<std::vector<unsigned int> > &geometry_matrix,
      const std::vector<unsigned int> &n_cells_per_dim,
      const std::vector<unsigned int> &materials_vector);

  /**
   * @brief Parse a multigroup .xsec cross-section file (XSEC_Type = XSEC).
   */
  void parse_xsec (const std::string &xsec_file,
    const std::vector<unsigned int> &n_assemblies_per_dim,
    const unsigned int n_assemblies);

  /**
   * @brief Parse the delayed-neutron precursor file named by PREC_Filename:
   * decay constants, delayed fractions and the delayed/prompt spectra.
   */
  void parse_precursors_file (const std::string &prec_file);

  /**
   * @brief Parse a two-group .xs2g cross-section file (XSEC_Type = XS2G).
   */
  void parse_xsec_2g (const std::string &xsec_file,
    const std::vector<unsigned int> &n_assemblies_per_dim,
    const unsigned int n_assemblies);

  /**
   * @brief Parse a FOREST-style .xml cross-section file (XSEC_Type = XML).
   */
  void parse_forest_xs (const std::string &xml_file);

  /**
   * @brief Parse a Valkin-format cross-section file (XSEC_Type = Valkin).
   */
  void parse_Valkin_file (std::string xs_file,
    const std::vector<unsigned int> &n_assemblies_per_dim,
    const unsigned int n_assemblies,
    const std::vector<unsigned int> geo_ps);

  bool diffusions_coefficient_computed;

  unsigned int n_groups;
  unsigned int n_mats;
  unsigned int n_precursors;
  ConditionalOStream verbose_cout;

  // Cross Sections
  std::vector<std::vector<double> > nu_sigma_f, sigma_f, chi, sigma_r, sigma_tr, sigma_t; // XS[group][material]
  // Group-to-group assemblies  XS[from_group][to_group][material]
  std::vector<std::vector<std::vector<double> > > sigma_s;

  unsigned int n_prec_mat;
  std::vector<unsigned int> precursors_materials;
  std::vector<std::vector<double>> delayed_fractions, delayed_decay_constants;
  std::vector<std::vector<std::vector<double> > > delayed_spectra;
  std::vector<std::vector<double>> prompt_spectra;
  std::vector<double> delayed_fraction_sum;
  std::vector<std::vector<double>> velocities_vector;

  std::vector<unsigned int> materials_vector;

  std::vector<unsigned int> materials_vector_no_bar;
  std::vector<unsigned int> materials_vector_with_holes;

  // 2D map of fuel cells, reflector and dummy cells
  std::vector<std::vector<unsigned int> > geometry_matrix;

  // Number of assemblies per plane
  std::vector<unsigned int> assemblies_per_plane;

};

#endif
