/**
 * @file WtgtrqaEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the WTGTRQA torque-control model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgtrqaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Wtgtrqa<double, long int>;
      template class Wtgtrqa<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wtgtrqa, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
