/**
 * @file Bus.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT bus.
 */

#pragma once

#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/BusData.hpp>
#include <GridKit/Model/EMT/Component.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Polyphase bus with one current balance per phase
    template <typename scalar_type, typename index_type>
    class Bus final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT         = BusData<RealT, IdxT>;
      using InternalVariablesT = BusInternalVariables;
      using BusesT             = Utilities::EmptyEnum;
      using InputsT            = Utilities::EmptyEnum;
      using OutputsT           = Utilities::EmptyEnum;

      static constexpr std::string_view CLASS_NAME = BUS_MANIFEST.class_name;

      explicit Bus(const ModelDataT& data);

      const InitialValue<RealT>& voltage() const
      {
        return v_;
      }

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

    private:
      using InitialState = typename ComponentT::InitialState;
      int initializeSignals(std::span<InitialState> state) override;

      void setInitialValues(const ModelDataT& data);

      InitialValue<RealT> v_;

      IdxT  num_phases_{0};                ///< Number of phases, typically three
      RealT base_voltage_kv_{ZERO<RealT>}; ///< Base voltage [kV]
    };
  } // namespace EMT
} // namespace GridKit
