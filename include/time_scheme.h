/**
 * @file   time_scheme.h
 * @brief  Per-family precursor weights of the distributed time schemes.
 *
 * Every scheme advances the flux with implicit Euler. They differ in how the
 * precursor equation  dC/dt = -lambda C + S  is integrated over a step, with
 * the source S frozen at its end-of-step value:
 *
 *   implicit-exponential / semi-implicit-exponential : exact integration
 *       C^{n+1} = e^{-x} C^n + (1 - e^{-x}) / lambda * S^{n+1}
 *   backward-euler : implicit Euler on the precursors too
 *       C^{n+1} = C^n / (1 + x) + dt / (1 + x) * S^{n+1}
 *
 * with x = lambda * dt. Both agree to O(x^2). The decay factor multiplies the
 * old concentration, the production factor multiplies the new source; the
 * delayed source folded into the system matrix is lambda times the production
 * factor, and the explicit part of the right hand side is lambda times the
 * decay factor.
 */

#ifndef TIME_SCHEME_H_
#define TIME_SCHEME_H_

#include <cmath>
#include <string>

/** True for the schemes that fold the delayed production into the system
 *  matrix and keep the mass-weighted precursor PC_k = M C_k. */
inline bool is_implicit_precursor_scheme (const std::string &scheme)
{
  return scheme == "implicit-exponential" or scheme == "backward-euler";
}

/** Factor multiplying C^n in the precursor update. */
inline double precursor_decay_factor (const std::string &scheme,
  const double lambda,
  const double dt)
{
  if (scheme == "backward-euler")
    return 1.0 / (1.0 + lambda * dt);
  return std::exp(-lambda * dt);
}

/** Factor multiplying the end-of-step source in the precursor update. */
inline double precursor_production_factor (const std::string &scheme,
  const double lambda,
  const double dt)
{
  if (scheme == "backward-euler")
    return dt / (1.0 + lambda * dt);
  return (1.0 - std::exp(-lambda * dt)) / lambda;
}

#endif /* TIME_SCHEME_H_ */
