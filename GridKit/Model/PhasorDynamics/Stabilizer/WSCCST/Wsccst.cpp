/**
 * @file Wsccst.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WSCCST stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WsccstImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Wsccst<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wsccst: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wsccst<double, long int>;
      template class Wsccst<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Wsccst, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
