/**
 * @file Signal.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT signal.
 */

#pragma once

#include <cstddef>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Signal/SignalData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Own the signal variables shared by EMT inputs.
     *
     * A constant signal holds its initial value. For a signal that follows
     * an output, the producer adds its output to the residual of `s`.
     * Readers can use both `s` and its time derivative in their residuals.
     *
     * In PhasorDynamics, `SignalNode` references a producer-owned variable.
     */
    template <typename scalar_type, typename index_type>
    class Signal final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT         = SignalData<RealT, IdxT>;
      using InternalVariablesT = SignalInternalVariables;
      using BusesT             = Utilities::EmptyEnum;
      using InputsT            = Utilities::EmptyEnum;
      using OutputsT           = Utilities::EmptyEnum;

      static constexpr std::string_view CLASS_NAME = SIGNAL_MANIFEST.class_name;

      explicit Signal(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        allocate() override;
      int                        tagDifferentiable() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      /// Whether the signals are constant
      bool constant() const
      {
        return constant_;
      }

    private:
      using InitialState = typename ComponentT::InitialState;
      int initializeSignals(std::span<InitialState> state) override;

      void setInitialValues(const ModelDataT& data);

      InitialValue<RealT> s_;

      IdxT num_signals_{0};  ///< Number of scalar signals
      IdxT s_offset_{0};     ///< First local index of `s`
      bool constant_{false}; ///< Whether the signals are constant
    };
  } // namespace EMT
} // namespace GridKit
