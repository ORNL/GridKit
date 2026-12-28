/**
 * @file Pmu.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT phasor measurement unit.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pmu/PmuData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Pmu`
    enum class PmuInternalVariables : size_t
    {
      VMS,   ///< Mean-square voltage [p.u.]
      P,     ///< Active power on the system base [p.u.]
      Q,     ///< Reactive power on the system base [p.u.]
      THETA, ///< Angle [rad]
      X,     ///< Integrator state [rad/s]
      VRMS,  ///< Line-to-line RMS voltage [p.u.]
      OMEGA, ///< Frequency [rad/s]
      FREQ,  ///< Frequency [p.u.]
    };

    /// External variables of a `Pmu`
    enum class PmuExternalVariables : size_t
    {
      VA, ///< Voltage of phase a [V]
      VB, ///< Voltage of phase b [V]
      VC, ///< Voltage of phase c [V]
      IA, ///< Measured current of phase a [A]
      IB, ///< Measured current of phase b [A]
      IC, ///< Measured current of phase c [A]
    };

    /// Phasor measurement unit on a three-phase bus
    template <typename scalar_type, typename index_type>
    class Pmu final : public Device<scalar_type, index_type, Pmu, PmuData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Device<scalar_type, index_type, Pmu, PmuData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = PmuData<RealT, IdxT>;
      using InternalVariablesT = PmuInternalVariables;
      using ExternalVariablesT = PmuExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = PMU_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Pmu, PmuData>;

      static constexpr auto VMS   = static_cast<size_t>(PmuInternalVariables::VMS);
      static constexpr auto P     = static_cast<size_t>(PmuInternalVariables::P);
      static constexpr auto Q     = static_cast<size_t>(PmuInternalVariables::Q);
      static constexpr auto THETA = static_cast<size_t>(PmuInternalVariables::THETA);
      static constexpr auto X     = static_cast<size_t>(PmuInternalVariables::X);
      static constexpr auto VRMS  = static_cast<size_t>(PmuInternalVariables::VRMS);
      static constexpr auto OMEGA = static_cast<size_t>(PmuInternalVariables::OMEGA);
      static constexpr auto FREQ  = static_cast<size_t>(PmuInternalVariables::FREQ);

      static constexpr auto VA = static_cast<size_t>(PmuExternalVariables::VA);
      static constexpr auto VB = static_cast<size_t>(PmuExternalVariables::VB);
      static constexpr auto VC = static_cast<size_t>(PmuExternalVariables::VC);
      static constexpr auto IA = static_cast<size_t>(PmuExternalVariables::IA);
      static constexpr auto IB = static_cast<size_t>(PmuExternalVariables::IB);
      static constexpr auto IC = static_cast<size_t>(PmuExternalVariables::IC);

    public:
      explicit Pmu(const ModelDataT& data);
      ~Pmu() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT kp_{0.0}; ///< Proportional gain of the phase-locked loop [rad/(V s)]
      RealT ki_{0.0}; ///< Integral gain of the phase-locked loop [rad/(V s^2)]

      InitialValue<RealT> i_;
      RealT               vrms_{0.0};
      RealT               theta_{0.0};
      RealT               omega_{0.0};
      RealT               freq_{0.0};
      RealT               p_{0.0};
      RealT               q_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
