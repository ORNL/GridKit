/**
 * @file Esac3aDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ESAC3A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esac3aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esac3a<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Esac3a<DependencyTracking::Variable, long int>;
      template class Esac3a<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Esac3a, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
