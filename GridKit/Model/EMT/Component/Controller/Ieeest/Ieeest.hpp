/**
 * @file Ieeest.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT IEEEST stabilizer.
 */

#pragma once

#include <array>
#include <memory>
#include <optional>

#include <GridKit/Model/Controller/Ieeest/Ieeest.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ieeest/IeeestData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// IEEEST stabilizer
    template <typename scalar_type, typename index_type>
    class Ieeest final : public Device<scalar_type, index_type, Ieeest, IeeestData>
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = IeeestData<RealT, IdxT>;
      using InternalVariablesT = Model::Controller::IeeestInternalVariables;
      using ExternalVariablesT = Model::Controller::IeeestExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = Model::Controller::IEEEST_MANIFEST;

      explicit Ieeest(const ModelDataT& data);
      ~Ieeest() override;

      Model::ConfigurationChecks verify() const override;

      /// Restore the saved state and open inputs before the system gathers connected signals.
      int initialize() override;

      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      using EquationsT = Model::Controller::Ieeest<RealT>;
      using MonitorT   = Model::VariableMonitor<Ieeest, IeeestData>;

      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      EquationsT equations_;

      std::array<RealT, Utilities::enum_size<ExternalVariablesT>()> initial_inputs_{};

      std::optional<RealT> output_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
