/**
 * @file SignalIn.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Receiver of a signal from a signal node.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/Port.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Port for receiving a signal from a @ref SignalNode.
    template <typename scalar_type, typename index_type>
    class SignalIn : public Port<scalar_type, index_type>
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;

      /// Read the value of the signal node if connected.
      const ScalarT& readSignal() const
      {
        assert(this->connected());
        return this->signal_node_->read();
      }

      /// Retrieve the variable index of the connected signal node.
      IdxT signalVariableIndex() const
      {
        assert(this->connected());
        return this->signal_node_->getVariableIndex();
      }

      /// Enable before connecting an inlet that expands the signal Jacobian.
      void allowComputed()
      {
        assert(!this->connected());
        allow_computed_ = true;
      }

      auto derivatives() const
      {
        assert(this->connected());
        return this->signal_node_->derivatives();
      }

      /// Write a value to the connected signal node.
      ///
      /// @warning Use only during initialization as this violates assumptions.
      void writeValue(ScalarT value)
      {
        this->signal_node_->init(value);
      }

    private:
      void assign(SignalNode<ScalarT, IdxT>* node) const override
      {
        if (!allow_computed_)
        {
          node->requireDirect();
        }
      }

      bool allow_computed_{false};
    };
  } // namespace PhasorDynamics
} // namespace GridKit
