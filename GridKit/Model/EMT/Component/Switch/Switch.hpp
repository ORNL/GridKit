/**
 * @file Switch.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT switch.
 */

#pragma once

#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Switch/SwitchData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Ideal switch with an independent open command for each phase
    template <typename scalar_type, typename index_type>
    class Switch final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT         = SwitchData<RealT, IdxT>;
      using InternalVariablesT = SwitchInternalVariables;
      using BusesT             = SwitchBuses;
      using InputsT            = SwitchInputs;
      using OutputsT           = Utilities::EmptyEnum;

      /// A contact changes state at the zero crossing of its current
      static constexpr ZeroCrossing ZERO_CROSSING{SwitchInputs::open, SwitchInternalVariables::i12};

      static constexpr std::string_view CLASS_NAME = SWITCH_MANIFEST.class_name;

      explicit Switch(const ModelDataT& data);

      int                        initialize() override;
      Model::ConfigurationChecks verify() const override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        allocate() override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;

      void setInitialValues(const ModelDataT& data);
      int  initializeSignals(std::span<InitialState> state) override;

      InitialValue<RealT> i12_;
      InitialValue<RealT> open_;

      IdxT num_phases_{0};  ///< Number of phases
      IdxT i12_offset_{0};  ///< First local index of `i12`
      IdxT bus1_offset_{0}; ///< First external value of `bus1`
      IdxT bus2_offset_{0}; ///< First external value of `bus2`
      IdxT open_offset_{0}; ///< First external value of `open`
    };
  } // namespace EMT
} // namespace GridKit
