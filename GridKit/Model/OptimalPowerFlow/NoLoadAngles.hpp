/**
 * @file NoLoadAngles.hpp
 * @brief Bus voltage angles of a network at no load.
 */

#pragma once

#include <cstddef>
#include <vector>

#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /**
     * @brief Angle of each bus of `data`, in its order, in the linear network
     * at no load, with the first bus at zero
     *
     * Each bus balances \f$\sum (\theta_i - \theta_j - \phi_{ij}) / X_{ij}\f$
     * over its branches in service, so the angles are zero without a phase
     * shift and follow the phase shifts with one. They are zero for a network
     * that the first bus does not reach.
     */
    std::vector<double> noLoadAngles(const PhasorDynamics::SystemModelData<double, size_t>& data);
  } // namespace OptimalPowerFlow
} // namespace GridKit
