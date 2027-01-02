/**
 * @file SignalOutlet.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Provider of a signal to a signal connector.
 */

#pragma once

#include <GridKit/Model/Signals/Port.hpp>

namespace GridKit
{
  namespace Signals
  {
    /// Port for sending a signal, making it available via a @ref SignalConnector.
    template <typename scalar_type, typename index_type>
    class SignalOutlet : public Port<scalar_type, index_type>
    {
    public:
      using ScalarT          = scalar_type;
      using IdxT             = index_type;
      using SignalConnectorT = SignalConnector<ScalarT, IdxT>;

      /// Link one variable or a contiguous block of variables and their indices.
      void link(ScalarT* signal_var, IdxT* global_index, IdxT size = 1)
      {
        assert(this->connected());
        this->signal_connector_->link(signal_var, global_index, size);
      }

    protected:
      void assign(SignalConnectorT* node) const override
      {
        node->setAssigned();
      }
    };
  } // namespace Signals
} // namespace GridKit
