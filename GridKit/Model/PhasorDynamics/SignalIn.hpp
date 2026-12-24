/**
 * @file SignalIn.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Receiver of a signal from a signal node.
 */

#pragma once

#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/Port.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Port for receiving a signal from a @ref SignalNode.
    ///
    /// An unconnected input keeps its initial value.
    template <typename scalar_type, typename index_type>
    class SignalIn : public Port<scalar_type, index_type>
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;

      /// Read the value of the signal node, or of this input if unconnected.
      const ScalarT& readSignal() const
      {
        if (this->connected())
        {
          return this->signal_node_->read();
        }
        return value_;
      }

      /// Retrieve the variable index of the signal node, or `INVALID_INDEX` if unconnected.
      IdxT signalVariableIndex() const
      {
        if (this->connected())
        {
          return this->signal_node_->getVariableIndex();
        }
        return INVALID_INDEX<IdxT>;
      }

      /// Set the value of this input. A connected input reads its signal node instead.
      void writeValue(ScalarT value)
      {
        value_ = value;
      }

    private:
      ScalarT value_{0.0};
    };
  } // namespace PhasorDynamics
} // namespace GridKit
