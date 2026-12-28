/**
 * @file ReecbEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT REECB electrical controller instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "ReecbImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the REECB electrical controller.
    template <typename scalar_type, typename index_type>
    int Reecb<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Reecb<double, size_t>;
  } // namespace EMT
} // namespace GridKit
