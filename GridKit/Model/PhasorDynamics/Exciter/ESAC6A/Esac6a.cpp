/**
 * @file Esac6a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESAC6A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esac6aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esac6a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esac6a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esac6a<double, long int>;
      template class Esac6a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esac6a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
