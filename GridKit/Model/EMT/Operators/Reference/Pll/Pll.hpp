/**
 * @file Pll.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT phase-locked loop.
 */

#pragma once

#include <cstddef>
#include <memory>
#include <optional>

#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/PllData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Pll`
    enum class PllInternalVariables : size_t
    {
      THETA, ///< Angle [rad]
      X,     ///< Integrator state [rad/s]
      OMEGA, ///< Frequency [rad/s]
    };

    /// External variables of a `Pll`
    enum class PllExternalVariables : size_t
    {
      VA, ///< Voltage of phase a [V]
      VB, ///< Voltage of phase b [V]
      VC, ///< Voltage of phase c [V]
    };

    /// Synchronous-reference-frame phase-locked loop on a three-phase bus
    template <typename scalar_type, typename index_type>
    class Pll final : public Device<scalar_type, index_type, Pll, PllData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Device<scalar_type, index_type, Pll, PllData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = PllData<RealT, IdxT>;
      using InternalVariablesT = PllInternalVariables;
      using ExternalVariablesT = PllExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = PLL_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Pll, PllData>;

      static constexpr auto THETA = static_cast<size_t>(PllInternalVariables::THETA);
      static constexpr auto X     = static_cast<size_t>(PllInternalVariables::X);
      static constexpr auto OMEGA = static_cast<size_t>(PllInternalVariables::OMEGA);

      static constexpr auto VA = static_cast<size_t>(PllExternalVariables::VA);

    public:
      explicit Pll(const ModelDataT& data);
      ~Pll() override;

      Model::ConfigurationChecks verify() const override;

      void setInitialValues(const DeviceState<RealT>& state) override;
      int  initialize() override;
      int  setAbsoluteTolerance(RealT rel_tol) override;
      int  evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT kp_{0.0}; ///< Proportional gain [rad/(V s)]
      RealT ki_{0.0}; ///< Integral gain [rad/(V s^2)]

      std::optional<RealT> theta_;
      RealT                omega_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
