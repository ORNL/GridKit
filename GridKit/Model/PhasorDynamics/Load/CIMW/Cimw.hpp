/**
 * @file Cimw.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CIMW load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIMW/CimwData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Cimw`.
    enum class CimwInternalVariables : size_t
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

    enum class CimwExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class CimwCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Single- or double-cage induction motor load model with polynomial load torque.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Cimw : public Component<scalar_type, index_type>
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
      using ModelDataT = typename CimwData<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Cimw, CimwData>;

      static constexpr auto OMEGA = static_cast<size_t>(CimwInternalVariables::OMEGA);
      static constexpr auto EPR   = static_cast<size_t>(CimwInternalVariables::EPR);
      static constexpr auto EPI   = static_cast<size_t>(CimwInternalVariables::EPI);
      static constexpr auto EKR   = static_cast<size_t>(CimwInternalVariables::EKR);
      static constexpr auto EKI   = static_cast<size_t>(CimwInternalVariables::EKI);
      static constexpr auto MIR   = static_cast<size_t>(CimwInternalVariables::MIR);
      static constexpr auto MII   = static_cast<size_t>(CimwInternalVariables::MII);
      static constexpr auto Y_IR  = static_cast<size_t>(CimwInternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(CimwInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(CimwExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(CimwExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(CimwCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(CimwCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = CIMW_MANIFEST;

      explicit Cimw(const ModelDataT& data);
      ~Cimw() override;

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
      IdxT  IT_{1};
      RealT Ra_{static_cast<RealT>(0.013)};
      RealT Xa_{static_cast<RealT>(0.067)};
      RealT Xm_{static_cast<RealT>(3.8)};
      RealT R1_{static_cast<RealT>(0.009)};
      RealT X1_{static_cast<RealT>(0.17)};
      RealT R2_{ZERO<RealT>};
      RealT X2_{ZERO<RealT>};
      RealT E1_{ONE<RealT>};
      RealT SE1_{ZERO<RealT>};
      RealT E2_{static_cast<RealT>(1.2)};
      RealT SE2_{ZERO<RealT>};
      RealT Mbase_{ZERO<RealT>};
      RealT Pmult_{static_cast<RealT>(1.25)};
      RealT H_{static_cast<RealT>(0.7)};
      RealT A_{static_cast<RealT>(0.5)};
      RealT B_{static_cast<RealT>(0.2)};
      RealT D_{ZERO<RealT>};
      RealT E_{static_cast<RealT>(2.0)};

      /// Derived from the parameters and the initial operating point
      RealT SA_{ZERO<RealT>};
      RealT SB_{ZERO<RealT>};
      RealT X1p_{ZERO<RealT>};
      RealT X2p_{ZERO<RealT>};
      RealT R1p_{ZERO<RealT>};
      RealT R2p_{ZERO<RealT>};
      RealT dLp_{ZERO<RealT>};
      RealT dLpp_{ZERO<RealT>};
      RealT dLs_{ZERO<RealT>};
      RealT Lpp_{ZERO<RealT>};
      RealT tau1_{ZERO<RealT>};
      RealT tau2_{ZERO<RealT>};
      RealT c1_{ZERO<RealT>};
      RealT c2_{ZERO<RealT>};
      RealT g_{ZERO<RealT>};
      RealT C0_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
