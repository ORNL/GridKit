/**
 * @file SignalOut.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Provider of a signal to a signal node.
 */

#pragma once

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

      /// Link the signal value and its assembly index.
      void link(ScalarT* signal, IdxT* index)
      {
        assert(this->connected());
        this->signal_node_->link(signal, index);
      }

    protected:
      void assign(SignalNodeT* node) const override
      {
        node->setAssigned();
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
