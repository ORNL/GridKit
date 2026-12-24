/**
 * @file Esac2a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESAC2A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esac2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esac2a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esac2a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esac2a<double, long int>;
      template class Esac2a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esac2a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
