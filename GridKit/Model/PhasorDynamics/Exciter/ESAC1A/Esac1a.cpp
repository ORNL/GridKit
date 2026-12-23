/**
 * @file Esac1a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESAC1A exciter model.
 */

#include "Esac1aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esac1a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esac1a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esac1a<double, long int>;
      template class Esac1a<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
