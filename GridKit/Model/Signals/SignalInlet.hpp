/**
 * @file SignalInlet.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Receiver of a signal from a signal connector.
 */

#pragma once

#include <format>
#include <span>
#include <stdexcept>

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

      /// Require a source with exactly one variable per input entry.
      std::span<const IdxT> signalVariableIndices(IdxT size) const
      {
        assert(this->connected());
        const auto& node = *this->signal_connector_;
        if (!node.linked())
        {
          throw std::invalid_argument(std::format("No source for signal {}", node.signalId()));
        }
        const auto indices = node.variableIndices();
        if (indices.size() != static_cast<size_t>(size))
        {
          throw std::invalid_argument(
              std::format("Signal {} has size {}, expected {}", node.signalId(), indices.size(), size));
        }
        return indices;
      }

      /// Write a value to the connected signal connector.
      ///
      /// @warning Use only during initialization as this violates assumptions.
      void writeValue(ScalarT value)
      {
        this->signal_connector_->init(value);
      }
    };
  } // namespace Signals
} // namespace GridKit
