/**
 * @file Esst4b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT ESST4B exciter.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/Esst4b/Esst4b.hpp>
#include <GridKit/Model/EMT/Component/Controller/Esst4b/Esst4bData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// ESST4B exciter
    template <typename scalar_type, typename index_type>
    class Esst4b final : public Device<scalar_type, index_type, Esst4b, Esst4bData>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = Esst4bData<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::Esst4bInternalVariables;
      using ExternalVariablesT = Model::Controller::Esst4bExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::ESST4B_MANIFEST;

      explicit Esst4b(const ModelDataT& data);
      ~Esst4b() override;

      Model::ConfigurationChecks verify() const override;

      /// Restore the saved state and open inputs before the system gathers connected signals.
      int initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::Esst4b<RealT>;
      using MonitorT   = Model::VariableMonitor<Esst4b, Esst4bData>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> efd_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
