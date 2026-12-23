/**
 * @file Esac4a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESAC4A exciter model.
 */

#include "Esac4aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esac4a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esac4a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esac4a<double, long int>;
      template class Esac4a<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
