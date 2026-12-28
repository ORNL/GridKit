/**
 * @file Hygov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT HYGOV turbine governor.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/Hygov/Hygov.hpp>
#include <GridKit/Model/EMT/Component/Controller/Hygov/HygovData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// HYGOV turbine governor
    template <typename scalar_type, typename index_type>
    class Hygov final : public Device<scalar_type, index_type, Hygov, HygovData>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = HygovData<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::HygovInternalVariables;
      using ExternalVariablesT = Model::Controller::HygovExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::HYGOV_MANIFEST;

      explicit Hygov(const ModelDataT& data);
      ~Hygov() override;

      Model::ConfigurationChecks verify() const override;

      /// Restore the saved state and open inputs before the system gathers connected signals.
      int initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::Hygov<RealT>;
      using MonitorT   = Model::VariableMonitor<Hygov, HygovData>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> pmech_;
      RealT                gate_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
