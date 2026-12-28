/**
 * @file Tgov1Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT TGOV1 turbine governor instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "Tgov1Impl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the TGOV1 turbine governor.
    template <typename scalar_type, typename index_type>
    int Tgov1<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Tgov1<double, size_t>;
  } // namespace EMT
} // namespace GridKit
