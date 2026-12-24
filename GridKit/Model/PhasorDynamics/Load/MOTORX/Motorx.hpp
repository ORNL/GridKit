/**
 * @file Motorx.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the MOTORX load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORX/MotorxData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Motorx`.
    enum class MotorxInternalVariables : size_t
    {
      OMEGA, ///< \f$\omega\f$ Speed deviation
      EPR,   ///< \f$E'_r\f$ Transient voltage, real component
      EPI,   ///< \f$E'_i\f$ Transient voltage, imaginary component
      EKR,   ///< \f$E_{\mathrm{k},r}\f$ Second cage voltage, real component
      EKI,   ///< \f$E_{\mathrm{k},i}\f$ Second cage voltage, imaginary component
      MIR,   ///< \f$I_{\mathrm{m},r}\f$ Motor current, real component
      MII,   ///< \f$I_{\mathrm{m},i}\f$ Motor current, imaginary component
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    enum class MotorxExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class MotorxCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Single- or double-cage induction motor load model with circuit parameters.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Motorx : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::va_system_base_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT = typename MotorxData<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Motorx, MotorxData>;

      static constexpr auto OMEGA = static_cast<size_t>(MotorxInternalVariables::OMEGA);
      static constexpr auto EPR   = static_cast<size_t>(MotorxInternalVariables::EPR);
      static constexpr auto EPI   = static_cast<size_t>(MotorxInternalVariables::EPI);
      static constexpr auto EKR   = static_cast<size_t>(MotorxInternalVariables::EKR);
      static constexpr auto EKI   = static_cast<size_t>(MotorxInternalVariables::EKI);
      static constexpr auto MIR   = static_cast<size_t>(MotorxInternalVariables::MIR);
      static constexpr auto MII   = static_cast<size_t>(MotorxInternalVariables::MII);
      static constexpr auto Y_IR  = static_cast<size_t>(MotorxInternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(MotorxInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(MotorxExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(MotorxExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(MotorxCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(MotorxCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = MOTORX_MANIFEST;

      explicit Motorx(const ModelDataT& data);
      ~Motorx() override;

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
      RealT MBase_{ZERO<RealT>};
      RealT Rs_{static_cast<RealT>(0.013)};
      RealT Xs_{static_cast<RealT>(0.067)};
      RealT Xm_{static_cast<RealT>(3.8)};
      RealT R1_{static_cast<RealT>(0.009)};
      RealT X1_{static_cast<RealT>(0.17)};
      RealT R2_{ZERO<RealT>};
      RealT X2_{ZERO<RealT>};
      RealT H_{static_cast<RealT>(0.7)};
      RealT D_{static_cast<RealT>(2.0)};
      RealT pfact_{static_cast<RealT>(1.25)};

      /// Derived from the parameters and the initial operating point
      RealT dLp_{ZERO<RealT>};
      RealT dLpp_{ZERO<RealT>};
      RealT dLs_{ZERO<RealT>};
      RealT Lpp_{ZERO<RealT>};
      RealT tau1_{ZERO<RealT>};
      RealT tau2_{ZERO<RealT>};
      RealT c1_{ZERO<RealT>};
      RealT c2_{ZERO<RealT>};
      RealT g_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
