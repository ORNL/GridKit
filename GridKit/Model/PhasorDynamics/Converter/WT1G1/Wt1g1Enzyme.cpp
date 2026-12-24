/**
 * @file Wt1g1Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the WT1G1 induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt1g1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Wt1g1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Wt1g1<double, long int>;
      template class Wt1g1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Wt1g1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
