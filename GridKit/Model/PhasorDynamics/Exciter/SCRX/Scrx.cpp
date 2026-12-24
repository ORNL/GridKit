/**
 * @file Scrx.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the SCRX exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ScrxImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /**
       * @brief Report that a separate Jacobian is unavailable in the plain build.
       *
       * @return Zero.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Scrx: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Scrx<double, long int>;
      template class Scrx<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Scrx, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
