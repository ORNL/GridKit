/**
 * @file Esac5a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESAC5A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esac5aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esac5a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esac5a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esac5a<double, long int>;
      template class Esac5a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esac5a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
