/**
 * @file ReecaEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT REECA electrical controller instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "ReecaImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the REECA electrical controller.
    template <typename scalar_type, typename index_type>
    int Reeca<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Reeca<double, size_t>;
  } // namespace EMT
} // namespace GridKit
