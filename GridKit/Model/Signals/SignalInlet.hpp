/**
 * @file SignalInlet.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Receiver of a signal from a signal connector.
 */

#pragma once

#include <GridKit/Model/Signals/Port.hpp>

namespace GridKit
{
  namespace Signals
  {
    /// Port for receiving a signal from a @ref SignalConnector.
    template <typename scalar_type, typename index_type>
    class SignalInlet : public Port<scalar_type, index_type>
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;

      /// A supplied operating point is available before the source initializes.
      ScalarT readInitialValue(ScalarT fallback = ScalarT{0.0}) const
      {
        if (const auto value = this->initialValue())
        {
          return static_cast<ScalarT>(*value);
        }
        return this->connected() ? readSignal() : fallback;
      }

      /// Read the value of the signal connector if connected.
      const ScalarT& readSignal() const
      {
        assert(this->connected());
        return this->signal_connector_->read();
      }

      /// Retrieve the variable index of the connected signal connector.
      IdxT signalVariableIndex() const
      {
        assert(this->connected());
        return this->signal_connector_->getVariableIndex();
      }

      /// Write a value to the connected signal connector.
      ///
      /// @warning Use only during initialization as this violates assumptions.
      void writeValue(ScalarT value)
      {
        if (const auto initial = this->initialValue())
        {
          value = static_cast<ScalarT>(*initial);
        }
        this->signal_connector_->init(value);
      }
    };
  } // namespace Signals
} // namespace GridKit
