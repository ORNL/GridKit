/**
 * @file SignalOut.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Provider of a signal to a signal node.
 */

#pragma once

#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/Port.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Port for sending a signal, making it available via a @ref SignalNode.
    template <typename scalar_type, typename index_type>
    class SignalOut : public Port<scalar_type, index_type>
    {
    public:
      using ScalarT     = scalar_type;
      using IdxT        = index_type;
      using SignalNodeT = SignalNode<ScalarT, IdxT>;

      /// Link a signal variable, providing its index to the signal node if connected.
      void link(ScalarT* signal_var, IdxT* global_index)
      {
        variable_index_ = global_index;
        if (this->connected())
        {
          this->signal_node_->link(signal_var, global_index);
        }
      }

      /// Retrieve the index of the linked variable, or `INVALID_INDEX` before `link`.
      IdxT signalVariableIndex() const
      {
        if (variable_index_ == nullptr)
        {
          return INVALID_INDEX<IdxT>;
        }
        return *variable_index_;
      }

    protected:
      void assign(SignalNodeT* node) const override
      {
        node->setAssigned();
      }

    private:
      IdxT* variable_index_{nullptr};
    };
  } // namespace PhasorDynamics
} // namespace GridKit
