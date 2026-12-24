/**
 * @file GastwdairEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GASTWDAIR governor model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GastwdairImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gastwdair<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Gastwdair<double, long int>;
      template class Gastwdair<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Gastwdair, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
