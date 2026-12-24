/**
 * @file Bpainductionmotori.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAINDUCTIONMOTORI load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpainductionmotoriImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Bpainductionmotori: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Bpainductionmotori<double, long int>;
    template class Bpainductionmotori<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Bpainductionmotori, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
