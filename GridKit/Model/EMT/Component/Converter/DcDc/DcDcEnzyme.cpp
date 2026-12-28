/**
 * @file DcDcEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT DC-DC converter instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "DcDcImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the DC-DC converter with the series of its modulation as a constant.
    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = pwm_.evaluate(*this, [this](const auto& model)
                                           { return this->evaluateEnzymePartials(model); }))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class DcDc<double, size_t>;
  } // namespace EMT
} // namespace GridKit
