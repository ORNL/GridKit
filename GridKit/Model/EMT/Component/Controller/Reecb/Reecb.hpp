/**
 * @file Reecb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT REECB electrical controller.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/Reecb/Reecb.hpp>
#include <GridKit/Model/EMT/Component/Controller/Reecb/ReecbData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// REECB electrical controller
    template <typename scalar_type, typename index_type>
    class Reecb final : public Device<scalar_type, index_type, Reecb, ReecbData>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = ReecbData<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::ReecbInternalVariables;
      using ExternalVariablesT = Model::Controller::ReecbExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::REECB_MANIFEST;

      explicit Reecb(const ModelDataT& data);
      ~Reecb() override;

      Model::ConfigurationChecks verify() const override;
      /// Restore the saved state and open inputs before the system gathers connected signals.
      int                        initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::Reecb<RealT>;
      using MonitorT   = Model::VariableMonitor<Reecb, ReecbData>;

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
