/**
 * @file TargetData.hpp
 * @brief Modeling data for optimal power flow targets.
 */

#pragma once

#include <string>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Data of a `Target`
    template <typename real_type>
    struct TargetData
    {
      std::string id;
      real_type   value{0.0}; ///< \f$\hat{h}\f$ Value to approach
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
