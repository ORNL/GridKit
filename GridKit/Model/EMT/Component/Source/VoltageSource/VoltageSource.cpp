/**
 * @file VoltageSource.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT voltage source instantiation with dependency-tracking derivatives.
 */

#include "VoltageSourceImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate the Jacobian entries of the source.
     *
     * The source is linear, so its partials are evaluated once per binding.
     * @return 0 on success or the status of the failed evaluation.
     */
    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::evaluateJacobian()
    {
      if (this->nnz() == 0)
      {
        const int status = this->evaluatePartials(*this);
        if (status != 0)
        {
          return status;
        }
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class VoltageSource<double, size_t>;
  } // namespace EMT
} // namespace GridKit
