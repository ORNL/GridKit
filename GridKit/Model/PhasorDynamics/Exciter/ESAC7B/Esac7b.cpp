/**
 * @file Esac7b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESAC7B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esac7bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esac7b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esac7b<double, long int>;
      template class Esac7b<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esac7b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
