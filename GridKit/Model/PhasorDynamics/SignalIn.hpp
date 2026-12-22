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
    /// An unconnected input has a constant value, zero unless initialization sets it.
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

      /// Retrieve the variable index of the signal node, or of this input if unconnected.
      IdxT signalVariableIndex() const
      {
        if (this->connected())
        {
          return this->signal_node_->getVariableIndex();
        }
        return variable_index_;
      }

      /// Set the variable index of an unconnected input. A constant has none.
      void setVariableIndex(IdxT variable_index)
      {
        assert(!this->connected());
        variable_index_ = variable_index;
      }

      /// Write the value of the signal node, or of this input if unconnected.
      ///
      /// @warning Use only during initialization as this violates assumptions.
      void writeValue(ScalarT value)
      {
        if (this->connected())
        {
          this->signal_node_->init(value);
        }
        else
        {
          value_          = value;
          is_initialized_ = true;
        }
      }

      /// Set the constant value of an unconnected input that does not depend on
      /// the operating point.
      void setConstant(ScalarT value)
      {
        assert(!this->connected());
        value_ = value;
      }

      /// Whether initialization has set the value of this unconnected input
      bool isInitialized() const
      {
        return is_initialized_;
      }

    private:
      ScalarT value_{0.0};
      IdxT    variable_index_{INVALID_INDEX<IdxT>};
      bool    is_initialized_{false};
    };
  } // namespace PhasorDynamics
} // namespace GridKit
