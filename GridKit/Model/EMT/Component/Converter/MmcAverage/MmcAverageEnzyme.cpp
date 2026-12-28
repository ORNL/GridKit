/**
 * @file MmcAverageEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT modular multilevel converter with constant cell voltages instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "MmcAverageImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the modular multilevel converter with constant cell voltages.
    template <typename scalar_type, typename index_type>
    int MmcAverage<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class MmcAverage<double, size_t>;
  } // namespace EMT
} // namespace GridKit
