/**
 * @file DcDcEnzyme.cpp
 * @brief Bidirectional DC-DC converter instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "DcDcImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::evaluateResidual()
    {
      return pwm_.evaluate(*this, [this](const auto& kernels)
                           { return this->ComponentT::evaluateResidual(kernels); });
    }

    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::evaluateJacobian()
    {
      return pwm_.evaluate(*this, [this](const auto& kernels)
                           { return this->ComponentT::evaluateJacobian(kernels); });
    }

    // Available template instantiations
    template class DcDc<double, size_t>;
  } // namespace EMT
} // namespace GridKit
