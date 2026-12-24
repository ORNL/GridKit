/**
 * @file Motor1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the MOTOR1 motor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTOR1/Motor1Data.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Motor1`.
    enum class Motor1InternalVariables : size_t
    {
      E1R,   ///< \f$E_{1r}\f$ First cage flux voltage, real component
      E1I,   ///< \f$E_{1i}\f$ First cage flux voltage, imaginary component
      E2R,   ///< \f$E_{2r}\f$ Second cage flux voltage, real component
      E2I,   ///< \f$E_{2i}\f$ Second cage flux voltage, imaginary component
      OMEGA, ///< \f$\omega\f$ Speed deviation
      EMR,   ///< \f$E_{\mathrm{m}r}\f$ Air-gap voltage, real component
      EMI,   ///< \f$E_{\mathrm{m}i}\f$ Air-gap voltage, imaginary component
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    enum class Motor1ExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class Motor1CouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Squirrel-cage induction motor model with rotor flux dynamics and air-gap saturation.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Motor1 : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::freq_system_base_;
      using Component<scalar_type, index_type>::va_component_base_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT = typename Motor1Data<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Motor1, Motor1Data>;

      static constexpr auto E1R   = static_cast<size_t>(Motor1InternalVariables::E1R);
      static constexpr auto E1I   = static_cast<size_t>(Motor1InternalVariables::E1I);
      static constexpr auto E2R   = static_cast<size_t>(Motor1InternalVariables::E2R);
      static constexpr auto E2I   = static_cast<size_t>(Motor1InternalVariables::E2I);
      static constexpr auto OMEGA = static_cast<size_t>(Motor1InternalVariables::OMEGA);
      static constexpr auto EMR   = static_cast<size_t>(Motor1InternalVariables::EMR);
      static constexpr auto EMI   = static_cast<size_t>(Motor1InternalVariables::EMI);
      static constexpr auto Y_IR  = static_cast<size_t>(Motor1InternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(Motor1InternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(Motor1ExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(Motor1ExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(Motor1CouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(Motor1CouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = MOTOR1_MANIFEST;

      explicit Motor1(const ModelDataT& data);
      ~Motor1() override;

      int  initialize() override final;
      int  tagDifferentiable() override final;
      int  setIndices() override final;
      void gather() override final;
      void scatter() override final;
      int  evaluateResidual() override final;
      int  evaluateJacobian() override final;

      Model::ConfigurationChecks verify() const override final;

      BusPortsT& getBusPorts()
      {
        return bus_ports_;
      }

      const Model::VariableMonitorBase* getMonitor() const override;

      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f);

      __attribute__((always_inline)) inline int evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       h);

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();
      void setDerivedParameters();

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT speed_{ZERO<RealT>};
      RealT bsh_{ZERO<RealT>};
      RealT mva_{static_cast<RealT>(100.0)};
      RealT Ls_{static_cast<RealT>(3.6)};
      RealT Lp_{static_cast<RealT>(0.17)};
      RealT Ra_{static_cast<RealT>(0.0068)};
      RealT Tpo_{static_cast<RealT>(0.53)};
      RealT H_{static_cast<RealT>(0.5)};
      RealT D_{static_cast<RealT>(2.0)};
      RealT SE1_{static_cast<RealT>(0.03)};
      RealT SE2_{static_cast<RealT>(0.18)};
      RealT Lpp_{static_cast<RealT>(0.17)};
      RealT Ll_{static_cast<RealT>(0.1)};
      RealT Tppo_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT SA_{ZERO<RealT>};
      RealT SB_{ZERO<RealT>};
      RealT Lm_{ZERO<RealT>};
      RealT b1_{ZERO<RealT>};
      RealT b2_{ZERO<RealT>};
      RealT a1_{ZERO<RealT>};
      RealT a2_{ZERO<RealT>};
      RealT G_{ZERO<RealT>};
      RealT B_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
