/**
 * @file GensaeEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GENSAE machine model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GensaeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gensae<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Gensae<double, long int>;
    template class Gensae<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gensae, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
