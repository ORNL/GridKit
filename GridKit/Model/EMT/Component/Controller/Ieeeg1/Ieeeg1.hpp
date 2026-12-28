/**
 * @file Ieeeg1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT IEEEG1 turbine governor.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/Ieeeg1/Ieeeg1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ieeeg1/Ieeeg1Data.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// IEEEG1 turbine governor
    template <typename scalar_type, typename index_type>
    class Ieeeg1 final : public Device<scalar_type, index_type, Ieeeg1, Ieeeg1Data>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = Ieeeg1Data<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::Ieeeg1InternalVariables;
      using ExternalVariablesT = Model::Controller::Ieeeg1ExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::IEEEG1_MANIFEST;

      explicit Ieeeg1(const ModelDataT& data);
      ~Ieeeg1() override;

      Model::ConfigurationChecks verify() const override;

      /// Restore the saved state and open inputs before the system gathers connected signals.
      int initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::Ieeeg1<RealT>;
      using MonitorT   = Model::VariableMonitor<Ieeeg1, Ieeeg1Data>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> pmech_hp_;
      RealT                pmech_lp_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
