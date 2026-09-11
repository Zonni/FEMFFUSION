/**
 * @file   input_geom.cc
 * @brief
 */

#ifndef PROB_GEOM_H
#define PROB_GEOM_H

// all include files you need here
#include <deal.II/base/types.h>
#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_accessor.h>
#include <deal.II/grid/tria_iterator.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/manifold_lib.h>

#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/grid_reordering.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/fe/fe_dgq.h>

#include <deal.II/base/parameter_handler.h>

#include <cmath>
#include <math.h>

#include "input_geom.h"

using namespace dealii;

/**
 * Overload of the function merge_triangulation to deal with
 * a vector of triangulations (not just two).
 */
template <int dim, int spacedim>
  void merge_triangulations (
    const std::vector<Triangulation<dim, spacedim> > &tria,
    Triangulation<dim, spacedim> &result);

/**
 * Here the pin function. We assume the pin cell is a square of
 * length @p pitch with a circular subdomain of radius
 * @p pin_radius, centered at @p center.
 */
template <int dim>
  void pin_cell (Triangulation<dim> & /* tria */,
    const Point<2> & /* center */,
    const double /* pitch */,
    const double /* effective_pin_radius */,
    const unsigned int /*inner_material*/,
    const unsigned int /*outer_material*/);

/**
 * @brief Attach a cylindrical manifold to every pin in @p tria so that the
 *        fuel/clad boundaries stay curved under refinement. Manifold ids are
 *        handed out from @p first_manifold onwards, one per pin type.
 */
template <int dim>
  void
  assign_pin_manifolds (Triangulation<dim> & tria,
    const std::vector<Point<2>> pin_center,
    const std::vector<double> & pin_radius,
    const std::vector<Pin_type> & pin_types,
    const unsigned int first_manifold = 10);

/**
 * @brief Refine an assembly triangulation @p n_ref times, either uniformly or
 *        only around the pin boundaries, according to @p refinement_model
 *        ("local" or "uniform").
 */
template <int dim>
  void
  refine_assembly (Triangulation<dim> & tria,
    const std::string refinement_model,
    const unsigned int n_ref = 0);

/**
 * @brief Calculate the effective radius to pass to the GridGenerator::pin_cell()
 * to maintain the fuel area.
 */
double calculate_effective_radius (
  const double radius,
  const unsigned int n_refinements,
  const unsigned int mapping_degree = 1,
  const std::string &refinement_model = "local");

/**
 * @brief Discretised fuel area of a pin of unit circumradius.
 */
double pin_area_coefficient (
  const unsigned int n_refinements,
  const unsigned int mapping_degree,
  const std::string &refinement_model);

/**
 * @brief Stack the 2D plane triangulations in @p tria_in into the 3D assembly
 *        @p tria_out, giving each plane the axial thickness listed in
 *        @p z_lengths.
 */
template <int dim>
  void create_assembly (Triangulation<dim> & tria_out,
    std::vector<Triangulation<2> > & tria_in,
    const std::vector<double> & z_lengths,
    const unsigned int n_assemblies_plane);

/**
 * @brief Attach the pin manifolds and then refine, in the order the two steps
 *        have to happen so that new vertices land on the curved boundaries.
 */
template <int dim>
  void set_manifold_and_refine (Triangulation<dim> & tria,
    const std::vector<Point<2> > & pin_center,
    const std::vector<Pin_type> & pin_types,
    const unsigned int n_ref,
    const unsigned int first_manifold,
    const std::string refinement_model,
    const unsigned int mapping_degree = 1);

/**
 * @brief Set the standard boundary ids on a rectangular triangulation spanning
 *        @p p1 to @p p2, so that the six faces can be given different boundary
 *        conditions. @p epsilon is the tolerance used to decide whether a face
 *        lies on a given side.
 */
template <int dim>
  void colorize_rectangular_triangulation (Triangulation<dim> & tria,
    const Point<dim> & p1,
    const Point<dim> & p2,
    double epsilon);

/**
 * @brief Reserved for a future extrusion helper; the declaration below is
 *        commented out and nothing uses it yet.
 */
//template <int dim>
//  void extrude (
//    const std::vector<Triangulation<2> > & /* tria_plane */,
//    Triangulation<dim> & /* tria_results */,
//    const std::vector<std::vector<double> > & /* z_lengths */);
/**
 * @brief Print the area of every pin in @p tria, used to check that
 *        calculate_effective_radius() preserved the fuel area after refinement.
 */
template <int dim>
  void pin_area (const Triangulation<dim> & tria,
    const unsigned int mapping_degree = 1);

/**
 * @brief Build the triangulation for a Composed geometry, assembling the
 *        planes and assemblies described by @p geom into @p tria.
 */
template <int dim>
  void make_composed_geometry (InputGeom & geom,
    Triangulation<dim> &tria,
    const unsigned int n_ref_radial,
    const unsigned int n_ref_axial,
    const std::string refinement_model = "local",
    const unsigned int mapping_degree = 1);

#endif
