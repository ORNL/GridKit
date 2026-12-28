/**
 * @file Reeca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT REECA electrical controller.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/Reeca/Reeca.hpp>
#include <GridKit/Model/EMT/Component/Controller/Reeca/ReecaData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// REECA electrical controller
    template <typename scalar_type, typename index_type>
    class Reeca final : public Device<scalar_type, index_type, Reeca, ReecaData>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = ReecaData<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::ReecaInternalVariables;
      using ExternalVariablesT = Model::Controller::ReecaExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::REECA_MANIFEST;

      explicit Reeca(const ModelDataT& data);
      ~Reeca() override;

      Model::ConfigurationChecks verify() const override;
      /// Restore the saved state and open inputs before the system gathers connected signals.
      int                        initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::Reeca<RealT>;
      using MonitorT   = Model::VariableMonitor<Reeca, ReecaData>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> iqcmd_;
      RealT                ipcmd_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
