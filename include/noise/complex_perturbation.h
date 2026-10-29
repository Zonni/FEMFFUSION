/**
 * @brief  Implementation of class Materials
 */

#ifndef COMPLEX_PERTURBATION_H_
#define COMPLEX_PERTURBATION_H_

#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/parameter_handler.h>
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
#include <complex>

#include <slepceps.h>
#include <petscksp.h>
#include <petscdm.h>

#include <deal.II/lac/lapack_full_matrix.h>
#include <deal.II/lac/lapack_templates.h>
#include <deal.II/lac/lapack_support.h>

#include "../../include/io/matlab_io.h"
#include "../../include/io/materials.h"

using namespace dealii;
typedef std::complex<double> complex;

/**
 * @class ComplexPerturbation
 *
 * @brief Class to store the Complex pertubation (Fourier Transformed)
 * on the .
 *
 *
 */
class ComplexPerturbation
{
  public:

  /**
   * @brief Constructor
   */
  ComplexPerturbation (const Materials &materials,
    const unsigned int dim,
    const bool verbose = false);

  /**
   * @brief Read the complex cross-section perturbations from @p dxs_file.
   *        @p xsec_type selects the file layout (XS2G, XSEC, ...) and
   *        @p pert_type how the entries are indexed (for instance "Cell_Wise"
   *        versus per material).
   */
  void reinit (const std::string &dxs_file,
    const std::string &xsec_type,
    const std::string &pert_type);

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
   * @brief Set the perturbation frequency in Hz. The noise solvers use it for
   *        the i*omega/v term, so it must be set before the operators are
   *        assembled.
   */
  void set_frequency (const double freq);

  /**
   * @brief Get the perturbation frequency in Hz.
   */
  double get_frequency () const;

  /**
   * @brief
   */
  unsigned int get_pertubation_face_id (const unsigned int mat_id,
    const unsigned int face,
    const unsigned int child,
    const unsigned int n_children) const;

  /**
   * @brief
   */
  unsigned int get_pertubation_face_id_hex (const unsigned int mat_id,
    const unsigned int face,
    const unsigned int quad_in_hex,
    const unsigned int child,
    const unsigned int n_children) const;

  /**
   * @brief
   */
  std::complex<double> get_delta_sigma_f (const unsigned int group,
    const unsigned int mat) const;

  /**
   * @brief TODO Change it to the real get_delta_nu_sigma_f
   */
  std::complex<double> get_delta_sigma_f (
    const unsigned int group_i,
    const unsigned int group_j,
    const unsigned int pert_mat,
    const unsigned int mat) const;

  /**
   * @brief TODO Change it to the real get_delta_sigma_tr
   */
  std::complex<double> get_delta_sigma_t (const unsigned int group,
    const unsigned int mat) const;

  /**
   * @brief
   */
  std::complex<double> get_delta_sigma_r (const unsigned int group,
    const unsigned int mat) const;

  /**
   * @brief Get the complex perturbation of the @p groupi -> @p groupj scattering
   *        cross section in material @p mat.
   */
  std::complex<double> get_delta_sigma_s (const unsigned int groupi,
    const unsigned int groupj,
    const unsigned int mat) const;

  /**
   * Perturbation Type
   */
  std::string pert_type;

  private:

  /**
   * @brief
   */
  void parse_dxs_file (const std::string &dxs_file);

  /**
   * @brief
   */
  void parse_dxs_XSEC (const std::string &dxs_file);

  /**
   * @brief
   */
  void parse_forest_dxs (const std::string &xml_file);

  /**
   * @brief
   */
  void parse_borders_file (const std::string &dxs_file);

  /**
   * @brief
   */
  void parse_borders_hex_file (const std::string &dxs_file);

  const Materials &materials;
  ConditionalOStream verbose_cout;
  const unsigned int dim;
  double freq;

  // Perturbation of Cross Sections
  // DXS[group][material]
  std::vector<std::vector<std::complex<double>> > delta_sigma_f,
       delta_sigma_r, delta_sigma_t;
  std::vector<std::vector<std::vector<std::complex<double>>>> delta_sigma_s;

  // Face Perturbation
  std::vector<std::vector<unsigned int> > faces_id;
  const unsigned int faces_map[3][2] =
                                         {
                                             { 2, 0 },
                                             { 1, 3 },
                                             { 5, 4 } };
};

/**
 * @brief Set the precursor data and the neutron velocities of @p materials
 *        from a parsed .dyn.prm file. Only used when the cross-section input
 *        brought no precursors of its own. Beta_eff and Lambda_eff are lists
 *        with one entry per precursor family, the same in every material,
 *        and every family emits into the first group.
 */
void set_kinetics_from_dyn (const ParameterHandler &prm_dyn,
  Materials &materials,
  const unsigned int n_groups);

#endif /* COMPLEX_PERTURBATION_H_ */
