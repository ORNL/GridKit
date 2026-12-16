#pragma once

#include <cassert>
#include <cstddef>
#include <format>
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
     * when its variable or computed output is available.
     *
     */
    template <typename scalar_type, typename index_type>
    class SignalNode
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename GridKit::ScalarTraits<ScalarT>::RealT;

      /// A read-only signal evaluated at the current iterate by its producer.
      struct ComputedOutput
      {
        virtual ~ComputedOutput() = default;

        virtual const ScalarT& read() const = 0;

        /// Upper bound on the number of entries in this output's Jacobian row.
        virtual size_t maxNnz() const = 0;

        /// Write the row in global columns, preserving entries that become zero.
        virtual IdxT evaluateJacobian(IdxT* cols, RealT* vals) const = 0;
      };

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
      void setAssigned()
      {
        if (assigned_)
        {
          throw std::runtime_error(std::format("Signal {} has multiple producers", signal_id_));
        }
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
        computed_       = nullptr;
        signal_         = signal_in;
        variable_index_ = global_index;
      }

      /// Inlets using a single variable index must have a direct source.
      void requireDirect()
      {
        if (computed_)
        {
          throw std::runtime_error(std::format("Signal {} has an inlet that requires a direct source", signal_id_));
        }
        direct_required_ = true;
      }

      /// The producer owns the output and must outlive this connection.
      void link(const ComputedOutput& output)
      {
        if (direct_required_)
        {
          throw std::runtime_error(std::format("Signal {} has an inlet that requires a direct source", signal_id_));
        }
        computed_       = &output;
        signal_         = nullptr;
        variable_index_ = nullptr;
      }

      [[gnu::always_inline]]
      bool linked() const noexcept
      {
        return computed_ || (signal_ && variable_index_);
      }

      [[gnu::always_inline]]
      const ScalarT& read() const
      {
        if (computed_)
        {
          return computed_->read();
        }
        assert(signal_);
        return *signal_;
      }

      [[gnu::always_inline]]
      IdxT getVariableIndex() const
      {
        if (computed_)
        {
          throw std::logic_error("A computed signal has no single variable index");
        }
        assert(variable_index_);
        return *variable_index_;
      }

      size_t maxNnz() const
      {
        if (computed_)
        {
          return computed_->maxNnz();
        }
        return getVariableIndex() == INVALID_INDEX<IdxT> ? 0 : 1;
      }

      /// A direct variable contributes its own column with unit weight. Constants have none.
      IdxT evaluateJacobian(IdxT* cols, RealT* vals) const
      {
        if (computed_)
        {
          return computed_->evaluateJacobian(cols, vals);
        }
        const auto column = getVariableIndex();
        if (column == INVALID_INDEX<IdxT>)
        {
          return 0;
        }
        cols[0] = column;
        vals[0] = ONE<RealT>;
        return 1;
      }

      [[gnu::always_inline]]
      void init(ScalarT signal_in)
      {
        if (computed_)
        {
          throw std::logic_error("Cannot write to a computed signal");
        }
        assert(signal_);
        *signal_ = signal_in;
      }

    private:
      const ComputedOutput* computed_{nullptr};
      ScalarT*              signal_{nullptr};
      IdxT                  signal_id_{0};
      IdxT*                 variable_index_{nullptr};
      bool                  assigned_{false};
      bool                  direct_required_{false};
    };

  } // namespace PhasorDynamics
} // namespace GridKit
