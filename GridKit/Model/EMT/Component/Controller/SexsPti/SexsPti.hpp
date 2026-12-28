/**
 * @file SexsPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT SEXS-PTI exciter.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/SexsPti/SexsPti.hpp>
#include <GridKit/Model/EMT/Component/Controller/SexsPti/SexsPtiData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// SEXS-PTI exciter
    template <typename scalar_type, typename index_type>
    class SexsPti final : public Device<scalar_type, index_type, SexsPti, SexsPtiData>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = SexsPtiData<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::SexsPtiInternalVariables;
      using ExternalVariablesT = Model::Controller::SexsPtiExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::SEXSPTI_MANIFEST;

      explicit SexsPti(const ModelDataT& data);
      ~SexsPti() override;

      Model::ConfigurationChecks verify() const override;

      /// Restore the saved state and open inputs before the system gathers connected signals.
      int initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::SexsPti<RealT>;
      using MonitorT   = Model::VariableMonitor<SexsPti, SexsPtiData>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> efd_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
