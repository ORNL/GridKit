/**
 * @file Cim5ptr.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CIM5PTR load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM5PTR/Cim5ptrData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Cim5ptr`.
    enum class Cim5ptrInternalVariables : size_t
    {
      OMEGA, ///< \f$\omega\f$ Speed deviation
      EPR,   ///< \f$E'_r\f$ Transient voltage, real component
      EPI,   ///< \f$E'_i\f$ Transient voltage, imaginary component
      EKR,   ///< \f$E_{\mathrm{k},r}\f$ Second cage voltage, real component
      EKI,   ///< \f$E_{\mathrm{k},i}\f$ Second cage voltage, imaginary component
      VM,    ///< \f$V_\mathrm{m}\f$ Measured terminal voltage
      FRAC,  ///< \f$\phi\f$ Connected fraction of the motors
      MIR,   ///< \f$I_{\mathrm{m},r}\f$ Motor current, real component
      MII,   ///< \f$I_{\mathrm{m},i}\f$ Motor current, imaginary component
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Cim5ptr`.
    enum class Cim5ptrExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class Cim5ptrCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Induction motor load model with progressive tripping and reconnecting.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Cim5ptr : public Component<scalar_type, index_type>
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
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename Cim5ptrData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Cim5ptr, Cim5ptrData>;

      static constexpr auto OMEGA = static_cast<size_t>(Cim5ptrInternalVariables::OMEGA);
      static constexpr auto EPR   = static_cast<size_t>(Cim5ptrInternalVariables::EPR);
      static constexpr auto EPI   = static_cast<size_t>(Cim5ptrInternalVariables::EPI);
      static constexpr auto EKR   = static_cast<size_t>(Cim5ptrInternalVariables::EKR);
      static constexpr auto EKI   = static_cast<size_t>(Cim5ptrInternalVariables::EKI);
      static constexpr auto VM    = static_cast<size_t>(Cim5ptrInternalVariables::VM);
      static constexpr auto FRAC  = static_cast<size_t>(Cim5ptrInternalVariables::FRAC);
      static constexpr auto MIR   = static_cast<size_t>(Cim5ptrInternalVariables::MIR);
      static constexpr auto MII   = static_cast<size_t>(Cim5ptrInternalVariables::MII);
      static constexpr auto Y_IR  = static_cast<size_t>(Cim5ptrInternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(Cim5ptrInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(Cim5ptrExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(Cim5ptrExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(Cim5ptrExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(Cim5ptrCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(Cim5ptrCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = CIM5PTR_MANIFEST;

      explicit Cim5ptr(const ModelDataT& data);
      ~Cim5ptr() override;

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

      SignalPortsT& getPorts()
      {
        return ports_;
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
      RealT freq_{ONE<RealT>};
      RealT LF_{static_cast<RealT>(0.8)};
      RealT MBase_{ZERO<RealT>};
      RealT Ra_{static_cast<RealT>(0.013)};
      RealT Xa_{static_cast<RealT>(0.067)};
      RealT Xm_{static_cast<RealT>(3.8)};
      RealT R1_{static_cast<RealT>(0.009)};
      RealT X1_{static_cast<RealT>(0.17)};
      RealT R2_{ZERO<RealT>};
      RealT X2_{ZERO<RealT>};
      RealT H_{static_cast<RealT>(0.7)};
      RealT Etrq_{static_cast<RealT>(2.0)};
      RealT Tv_{static_cast<RealT>(0.02)};
      RealT V1off_{static_cast<RealT>(0.7)};
      RealT V2off_{static_cast<RealT>(0.5)};
      RealT V1on_{static_cast<RealT>(0.7)};
      RealT V2on_{static_cast<RealT>(0.5)};
      RealT Frecon_{ONE<RealT>};
      RealT Tdelay_{static_cast<RealT>(0.1)};
      RealT Vtd_{static_cast<RealT>(0.3)};
      RealT Trecon_{static_cast<RealT>(0.5)};

      /// Derived from the parameters and the initial operating point
      RealT Teps_{ZERO<RealT>};
      RealT Vtw_{ZERO<RealT>};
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
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
