/**
 * @file LoadZIPEnzyme.cpp
 * @brief Optimal power flow load instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>

#include "LoadZIPImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    // Available template instantiations
    template class LoadZIP<double, size_t>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
