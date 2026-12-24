/**
 * @file Wt2g1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WT2G1 induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt2g1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wt2g1<DependencyTracking::Variable, long int>;
      template class Wt2g1<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Wt2g1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
