#pragma once

#include <cassert>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeData.hpp>
#include <GridKit/ScalarTraits.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /*!
     * @brief SignalNode model implementation base class.
     *
     * A signal node conceptually carries a signal (scalar value) from an
     * output port of one component to an input port of another component (or
     * multiple components).
     *
     * (Component):[SignalOut] -> {SignalNode} -> [SignalIn]:(Component)
     *
     * A SignalNode can be "connected" to a Port. When that port is an
     * SignalOut, the SignalNode is considered `assigned()` since it can be
     * connected to only one SignalOut. The SignalNode is considered `linked()`
     * when the actual signal (scalar variable) has been made available.
     *
     */
    template <typename scalar_type, typename index_type>
    class SignalNode
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename GridKit::ScalarTraits<ScalarT>::RealT;

      SignalNode()
      {
      }

      SignalNode(const SignalNodeData<RealT, IdxT>& data)
        : signal_id_(data.signal_id)
      {
      }

      virtual ~SignalNode() = default;

      [[gnu::always_inline]]
      IdxT signalId() const noexcept
      {
        return signal_id_;
      }

      [[gnu::always_inline]]
      void setAssigned() noexcept
      {
        assert(!assigned_);
        assigned_ = true;
      }

      [[gnu::always_inline]]
      bool assigned() const noexcept
      {
        return assigned_;
      }

      void link(ScalarT* signal_in, IdxT* global_index)
      {
        if (input_)
        {
          throw std::invalid_argument(std::format("Signal {} already has an input", signal_id_));
        }
        signal_         = signal_in;
        variable_index_ = global_index;
      }

      /// A time-dependent input is owned by the system and has no state index.
      void linkInput(ScalarT* value)
      {
        if (assigned() || linked())
        {
          throw std::invalid_argument(std::format("Signal {} already has a source", signal_id_));
        }
        setAssigned();
        signal_         = value;
        variable_index_ = &INVALID_INDEX<IdxT>;
        input_          = true;
      }

      [[gnu::always_inline]]
      bool linked() const noexcept
      {
        return (signal_) && (variable_index_);
      }

      [[gnu::always_inline]]
      const ScalarT& read() const noexcept
      {
        assert(signal_);
        return *signal_;
      }

      [[gnu::always_inline]]
      IdxT getVariableIndex() const noexcept
      {
        assert(variable_index_);
        return *variable_index_;
      }

      [[gnu::always_inline]]
      void init(ScalarT signal_in)
      {
        assert(signal_);
        if (input_)
        {
          const auto value     = static_cast<RealT>(*signal_);
          const auto requested = static_cast<RealT>(signal_in);
          const auto tolerance = std::sqrt(std::numeric_limits<RealT>::epsilon()) * (1 + std::abs(value));
          if (!(std::abs(requested - value) <= tolerance))
          {
            throw std::invalid_argument(std::format("Signal {} input {} conflicts with initial value {}",
                                                    signal_id_,
                                                    value,
                                                    requested));
          }
          return;
        }
        *signal_ = signal_in;
      }

    private:
      ScalarT*    signal_{nullptr};
      IdxT        signal_id_{0};
      const IdxT* variable_index_{nullptr};
      bool        assigned_{false};
      bool        input_{false};
    };

  } // namespace PhasorDynamics
} // namespace GridKit
