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
    /**
     * @brief Add the residual to the system residual, at the current time.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::evaluateResidual()
    {
      return pwm_.evaluate(*this, [this](const auto& model)
                           { return this->ComponentT::evaluateResidual(model); });
    }

    /**
     * @brief Set the Jacobian entries with Enzyme at the current values.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::evaluateJacobian()
    {
      return pwm_.evaluate(*this, [this](const auto& model)
                           { return this->ComponentT::evaluateJacobian(model); });
    }

    // Available template instantiations
    template class Bridge<double, size_t>;
  } // namespace EMT
} // namespace GridKit
