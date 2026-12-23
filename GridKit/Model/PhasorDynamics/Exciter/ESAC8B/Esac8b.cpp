/**
 * @file Esac8b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESAC8B exciter model.
 */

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
        Log::misc() << "Esac8b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esac8b<double, long int>;
      template class Esac8b<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
