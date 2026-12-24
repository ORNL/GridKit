/**
 * @file Dc2cEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the DC2C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Dc2cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Dc2c<double, long int>;
      template class Dc2c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Dc2c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
