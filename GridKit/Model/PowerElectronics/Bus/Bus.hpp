#pragma once

#include <GridKit/Model/PowerElectronics/NodeBase.hpp>

namespace GridKit
{
  namespace PowerElectronics
  {
    template <typename scalar_type, typename index_type>
    class Bus : public NodeBase<scalar_type, index_type>
    {
    private:
      using ScalarT = scalar_type;
      using IdxT    = index_type;

    public:
      Bus()
        : NodeBase<ScalarT, IdxT>(1, 0)
      {
      }
    };
  } // namespace PowerElectronics
} // namespace GridKit
