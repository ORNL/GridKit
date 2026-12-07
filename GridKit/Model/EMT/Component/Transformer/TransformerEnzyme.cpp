/**
 * @file TransformerEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT transformer instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "TransformerImpl.hpp"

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
    int Transformer<scalar_type, index_type>::evaluateResidual()
    {
      return ComponentT::evaluateResidual(*this);
    }

    /**
     * @brief Set the Jacobian entries with Enzyme at the current values.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    /**
     * @brief Evaluate the outputs at the current values.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::evaluateOutputs()
    {
      return ComponentT::evaluateOutputs(*this);
    }

    // Available template instantiations
    template class Transformer<double, size_t>;
  } // namespace EMT
} // namespace GridKit
