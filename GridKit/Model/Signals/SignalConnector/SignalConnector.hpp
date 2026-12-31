#pragma once

#include <cassert>
#include <format>
#include <optional>
#include <stdexcept>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorData.hpp>
#include <GridKit/ScalarTraits.hpp>

namespace GridKit
{
  namespace Signals
  {
    /*!
     * @brief SignalConnector model implementation base class.
     *
     * A signal connector conceptually carries a signal (scalar value) from an
     * output port of one component to an input port of another component (or
     * multiple components).
     *
     * (Component):[SignalOutlet] -> {SignalConnector} -> [SignalInlet]:(Component)
     *
     * A SignalConnector can be "connected" to a Port. When that port is an
     * SignalOutlet, the SignalConnector is considered `assigned()` since it can be
     * connected to only one SignalOutlet. The SignalConnector is considered `linked()`
     * when the actual signal (scalar variable) has been made available.
     *
     */
    template <typename scalar_type, typename index_type>
    class SignalConnector
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename GridKit::ScalarTraits<ScalarT>::RealT;

      SignalConnector()
      {
      }

      SignalConnector(const SignalConnectorData<RealT, IdxT>& data)
        : signal_id_(data.signal_id)
      {
      }

      virtual ~SignalConnector() = default;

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

      [[gnu::always_inline]]
      void link(ScalarT* signal_in, IdxT* global_index) noexcept
      {
        signal_         = signal_in;
        variable_index_ = global_index;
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
      void init(ScalarT signal_in) noexcept
      {
        assert(signal_);
        *signal_ = signal_in;
      }

      /// Connected ports must specify the same operating point.
      void setInitialValue(RealT value)
      {
        if (initial_value_ && *initial_value_ != value)
        {
          throw std::invalid_argument(std::format("Conflicting initial values for signal {}", signal_id_));
        }
        initial_value_ = value;
      }

      void clearInitialValue()
      {
        initial_value_.reset();
      }

      std::optional<RealT> initialValue() const
      {
        return initial_value_;
      }

    private:
      std::optional<RealT> initial_value_;
      ScalarT*             signal_{nullptr};
      IdxT                 signal_id_{0};
      IdxT*                variable_index_{nullptr};
      bool                 assigned_{false};
    };

  } // namespace Signals
} // namespace GridKit
