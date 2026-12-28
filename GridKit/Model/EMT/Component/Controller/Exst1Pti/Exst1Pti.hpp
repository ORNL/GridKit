/**
 * @file Exst1Pti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT EXST1-PTI exciter.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/Exst1Pti/Exst1Pti.hpp>
#include <GridKit/Model/EMT/Component/Controller/Exst1Pti/Exst1PtiData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// EXST1-PTI exciter
    template <typename scalar_type, typename index_type>
    class Exst1Pti final : public Device<scalar_type, index_type, Exst1Pti, Exst1PtiData>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = Exst1PtiData<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::Exst1PtiInternalVariables;
      using ExternalVariablesT = Model::Controller::Exst1PtiExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::EXST1PTI_MANIFEST;

      explicit Exst1Pti(const ModelDataT& data);
      ~Exst1Pti() override;

      Model::ConfigurationChecks verify() const override;

      /// Restore the saved state and open inputs before the system gathers connected signals.
      int initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::Exst1Pti<RealT>;
      using MonitorT   = Model::VariableMonitor<Exst1Pti, Exst1PtiData>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> efd_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
