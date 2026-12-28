/**
 * @file Ieeet1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT IEEET1 exciter.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/Ieeet1/Ieeet1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ieeet1/Ieeet1Data.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// IEEET1 exciter
    template <typename scalar_type, typename index_type>
    class Ieeet1 final : public Device<scalar_type, index_type, Ieeet1, Ieeet1Data>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = Ieeet1Data<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::Ieeet1InternalVariables;
      using ExternalVariablesT = Model::Controller::Ieeet1ExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::IEEET1_MANIFEST;

      explicit Ieeet1(const ModelDataT& data);
      ~Ieeet1() override;

      Model::ConfigurationChecks verify() const override;

      /// Restore the saved state and open inputs before the system gathers connected signals.
      int initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::Ieeet1<RealT>;
      using MonitorT   = Model::VariableMonitor<Ieeet1, Ieeet1Data>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> efd_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
