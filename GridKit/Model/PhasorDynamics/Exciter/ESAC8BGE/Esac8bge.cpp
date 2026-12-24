/**
 * @file Esac8bge.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESAC8BGE exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esac8bgeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esac8bge<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esac8bge: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esac8bge<double, long int>;
      template class Esac8bge<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esac8bge, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
