/**
 * @file TapController.cpp
 * @brief Non-Enzyme instantiation for the tap controller model.
 */

#include "TapControllerImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /**
       * @brief Report that a separate Jacobian is unavailable in the plain-real build.
       */
      template <typename scalar_type, typename index_type>
      int TapController<scalar_type, index_type>::evaluateJacobian()
      {
        Utilities::Logger::misc() << "TapController: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class TapController<double, long int>;
      template class TapController<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
