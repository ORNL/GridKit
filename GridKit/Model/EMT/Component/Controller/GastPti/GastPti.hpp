/**
 * @file GastPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT GASTPTI turbine governor.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/GastPti/GastPti.hpp>
#include <GridKit/Model/EMT/Component/Controller/GastPti/GastPtiData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// GASTPTI turbine governor
    template <typename scalar_type, typename index_type>
    class GastPti final : public Device<scalar_type, index_type, GastPti, GastPtiData>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = GastPtiData<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::GastPtiInternalVariables;
      using ExternalVariablesT = Model::Controller::GastPtiExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::GASTPTI_MANIFEST;

      explicit GastPti(const ModelDataT& data);
      ~GastPti() override;

      Model::ConfigurationChecks verify() const override;

      /// Restore the saved state and open inputs before the system gathers connected signals.
      int initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::GastPti<RealT>;
      using MonitorT   = Model::VariableMonitor<GastPti, GastPtiData>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> pmech_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
