/**
 * @file Ieeet1Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT IEEET1 exciter instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "Ieeet1Impl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the IEEET1 exciter.
    template <typename scalar_type, typename index_type>
    int Ieeet1<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Ieeet1<double, size_t>;
  } // namespace EMT
} // namespace GridKit
