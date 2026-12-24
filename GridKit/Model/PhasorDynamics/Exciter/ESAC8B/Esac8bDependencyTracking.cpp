/**
 * @file Esac8bDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ESAC8B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esac8bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esac8b<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Esac8b<DependencyTracking::Variable, long int>;
      template class Esac8b<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Esac8b, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
