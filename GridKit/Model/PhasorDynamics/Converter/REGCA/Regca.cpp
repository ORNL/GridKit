/**
 * @file Regca.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REGCA converter model.
 */

#include "RegcaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /**
       * @brief Report that a separate Jacobian is unavailable in the plain build.
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Regca: Jacobian evaluation is not implemented\n";
        return 0;
      }

      /**
       * @brief Adjoint integrand evaluation not implemented
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateAdjointIntegrand()
      {
        return Component<scalar_type, index_type>::evaluateAdjointIntegrand();
      }

      template class Regca<double, long int>;
      template class Regca<double, size_t>;
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
