/**
 * @file Port.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief A connection to a signal connector.
 */

#pragma once

#include <cassert>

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

      /// Connect a signal connector to this port.
      void connect(SignalConnectorT* node) noexcept
      {
        assert(node != nullptr);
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

    protected:
      virtual void assign([[maybe_unused]] SignalConnectorT*) const
      {
      }

      SignalConnectorT* signal_connector_{nullptr};
    };
  } // namespace Signals
} // namespace GridKit
