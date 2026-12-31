/**
 * @file Port.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief A connection to a signal connector.
 */

#pragma once

#include <cassert>
#include <optional>

#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>

namespace GridKit
{
  namespace Signals
  {
    /// Representation of a connection to a @ref SignalConnector.
    template <typename scalar_type, typename index_type>
    class Port
    {
    public:
      using ScalarT          = scalar_type;
      using IdxT             = index_type;
      using SignalConnectorT = SignalConnector<ScalarT, IdxT>;
      using RealT            = typename SignalConnectorT::RealT;

      /// Connect a signal connector to this port.
      void connect(SignalConnectorT* node)
      {
        assert(node != nullptr);
        if (initial_value_)
        {
          node->setInitialValue(*initial_value_);
        }
        signal_connector_ = node;
        assign(node);
      }

      /// Overload indicating if a signal connector is connected to this port.
      operator bool() const noexcept
      {
        return connected();
      }

      /// Whether or not a signal connector is connected to this port.
      bool connected() const noexcept
      {
        return signal_connector_ != nullptr;
      }

      /// Whether or not the connected signal connector has been linked to an output
      /// port.
      bool linked() const noexcept
      {
        return connected() ? signal_connector_->linked() : false;
      }

      void setInitialValue(std::optional<RealT> value)
      {
        initial_value_ = value;
        if (connected() && value)
        {
          signal_connector_->setInitialValue(*value);
        }
      }

      std::optional<RealT> initialValue() const
      {
        return connected() ? signal_connector_->initialValue() : initial_value_;
      }

    protected:
      std::optional<RealT> initial_value_;

      virtual void assign([[maybe_unused]] SignalConnectorT*) const
      {
      }

      SignalConnectorT* signal_connector_{nullptr};
    };
  } // namespace Signals
} // namespace GridKit
