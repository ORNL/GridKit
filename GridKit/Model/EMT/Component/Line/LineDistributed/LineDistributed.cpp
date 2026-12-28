/**
 * @file LineDistributed.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT distributed line instantiation with dependency-tracking derivatives.
 */

#include "LineDistributedImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate the Jacobian entries of the line.
     *
     * The line is linear, so its partials change only with the weights of the
     * delays, which are zero unless a step is longer than a delay.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::evaluateJacobian()
    {
      // The delays of the other direction have the same weights
      const bool weighted = std::ranges::any_of(delays1_, [&](const DelayT& delay)
                                                { return delay.implicit(time_); });

      if (this->nnz() == 0 || weighted || weighted_partials_)
      {
        weighted_partials_ = weighted;
        if (const int status = this->evaluatePartials(*this))
        {
          return status;
        }
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class LineDistributed<double, size_t>;
  } // namespace EMT
} // namespace GridKit
