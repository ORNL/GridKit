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

      /// A supplied operating point takes precedence over a value seeded by the consumer.
      ScalarT readInitialValue(const ScalarT& fallback) const
      {
        if (const auto value = this->initialValue())
        {
          return static_cast<ScalarT>(*value);
        }
        return fallback;
      }

      /// Link a signal variable, providing its index to the signal connector.
      void link(ScalarT* signal_var, IdxT* global_index)
      {
        assert(this->connected());
        this->signal_connector_->link(signal_var, global_index);
      }

    protected:
      void assign(SignalConnectorT* node) const override
      {
        node->setAssigned();
      }
    };
  } // namespace Signals
} // namespace GridKit
