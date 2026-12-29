#pragma once

#include <GridKit/Model/PowerElectronics/NodeBase.hpp>

namespace GridKit
{
  namespace PowerElectronics
  {
    template <typename scalar_type, typename index_type>
    class GroundedBus : public NodeBase<scalar_type, index_type>
    {
      using NodeBase<scalar_type, index_type>::y_ext_;
      using NodeBase<scalar_type, index_type>::yp_ext_;
      using NodeBase<scalar_type, index_type>::f_ext_;

    private:
      using ScalarT = scalar_type;
      using IdxT    = index_type;

    public:
      GroundedBus(ScalarT voltage)
        : NodeBase<ScalarT, IdxT>(0, 1), voltage_(voltage)
      {
      }

      int allocate() final
      {
        if (int err_code = NodeBase<ScalarT, IdxT>::allocate())
          return err_code;

        this->setExternalConnectionNodes(0, ExternalConnection<ScalarT, IdxT>{.y_ = &voltage_, .yp_ = &dummy_, .f_ = &dummy_, .idx_ = INVALID_INDEX<IdxT>});

        return 0;
      }

    private:
      ScalarT voltage_;
      ScalarT dummy_ = 0;
    };
  } // namespace PowerElectronics
} // namespace GridKit
