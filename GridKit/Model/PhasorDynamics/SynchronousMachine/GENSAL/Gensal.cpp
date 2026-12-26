/**
 * @file Gensal.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a GENSAL generator model.
 */

#include "GensalImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Gensal: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateParameterJacobian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateHessian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    // Available template instantiations
    template class Gensal<double, long int>;
    template class Gensal<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
