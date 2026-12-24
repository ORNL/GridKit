/**
 * @file Esac3a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESAC3A exciter model.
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
        Log::misc() << "Esac3a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esac3a<double, long int>;
      template class Esac3a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esac3a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
