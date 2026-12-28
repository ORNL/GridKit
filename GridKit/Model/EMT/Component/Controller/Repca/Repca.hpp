/**
 * @file Repca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT REPCA plant controller.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/Repca/Repca.hpp>
#include <GridKit/Model/EMT/Component/Controller/Repca/RepcaData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// REPCA plant controller
    template <typename scalar_type, typename index_type>
    class Repca final : public Device<scalar_type, index_type, Repca, RepcaData>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = RepcaData<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::RepcaInternalVariables;
      using ExternalVariablesT = Model::Controller::RepcaExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::REPCA_MANIFEST;

      explicit Repca(const ModelDataT& data);
      ~Repca() override;

      Model::ConfigurationChecks verify() const override;
      /// Restore the saved state and open inputs before the system gathers connected signals.
      int                        initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::Repca<RealT>;
      using MonitorT   = Model::VariableMonitor<Repca, RepcaData>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> qext_;
      RealT                pext_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
