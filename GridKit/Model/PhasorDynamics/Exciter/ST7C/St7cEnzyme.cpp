/**
 * @file St7cEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the ST7C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St7cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St7c<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class St7c<double, long int>;
      template class St7c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St7c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
