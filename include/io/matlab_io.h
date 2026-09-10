/**
 * @file   matlab_io.h
 * @brief  Implementation to read and write variables in a .mat from matlab using matio.
 */

#ifndef MATLAB_IO_H_
#define MATLAB_IO_H_

#include <deal.II/lac/vector_operation.h>
#include <deal.II/lac/vector.h>
#include "../femffusion.h"

#ifdef MATIO
#include  <matio.h>

/**
 * @brief Read one complex cross-section perturbation array named @p xs_name
 *        from an open MATLAB file into @p dxs (@p size entries).
 */
void load_matlab_dxs (
                      mat_t *matfp,
                      const std::string xs_name,
                      const unsigned int size,
                      std::vector<std::complex<double> > &xs);

/**
 * @brief Write a real array to the open MATLAB file @p matfp under
 *        @p var_name, reshaped to @p dimensions.
 */
void write_matlab_matrix (
                          mat_t *&matfp,
                          const std::string &var_name,
                          const std::vector<unsigned int> &dimensions,
                          const Vector<double> &data);

/**
 * @brief Write a complex array to the open MATLAB file @p matfp under
 *        @p var_name, taking the real and imaginary parts from two separate
 *        vectors and reshaping to @p dimensions.
 */
void write_matlab_matrix (
                          mat_t *&matfp,
                          const std::string &var_name,
                          const std::vector<unsigned int> &dimensions,
                          const Vector<double> &data_real,
                          const Vector<double> &data_imag);

/**
 * @brief Write a single complex number to the open MATLAB file @p matfp under
 *        @p var_name.
 */
void write_matlab_number (
                          mat_t *&matfp,
                          const std::string &var_name,
                          const std::complex<double> &num);

/**
 * @brief Write a single real number to the open MATLAB file @p matfp under
 *        @p var_name.
 */
void write_matlab_number (
                          mat_t *&matfp,
                          const std::string &var_name,
                          const double &num);

#endif /* MATLAB_IO_H_ */
#endif /* MATIO */
