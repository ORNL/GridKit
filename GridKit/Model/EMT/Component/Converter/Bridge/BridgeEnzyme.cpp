/**
 * @file BridgeEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT two-level converter instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "BridgeImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the two-level converter with the series of its modulation as a constant.
    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = pwm_.evaluate(*this, [this](const auto& model)
                                           { return this->evaluateEnzymePartials(model); }))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Bridge<double, size_t>;
  } // namespace EMT
} // namespace GridKit
