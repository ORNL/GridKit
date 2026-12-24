/**
 * @file Indmot3pa.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the INDMOT3PA load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT3PA/Indmot3paData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Indmot3pa`.
    enum class Indmot3paInternalVariables : size_t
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

    /// External variables of a `Indmot3pa`.
    enum class Indmot3paExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class Indmot3paCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Three-phase induction motor load model without saturation.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Indmot3pa : public Component<scalar_type, index_type>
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
      using ModelDataT   = typename Indmot3paData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Indmot3pa, Indmot3paData>;

      static constexpr auto OMEGA = static_cast<size_t>(Indmot3paInternalVariables::OMEGA);
      static constexpr auto EPR   = static_cast<size_t>(Indmot3paInternalVariables::EPR);
      static constexpr auto EPI   = static_cast<size_t>(Indmot3paInternalVariables::EPI);
      static constexpr auto EKR   = static_cast<size_t>(Indmot3paInternalVariables::EKR);
      static constexpr auto EKI   = static_cast<size_t>(Indmot3paInternalVariables::EKI);
      static constexpr auto MIR   = static_cast<size_t>(Indmot3paInternalVariables::MIR);
      static constexpr auto MII   = static_cast<size_t>(Indmot3paInternalVariables::MII);
      static constexpr auto Y_IR  = static_cast<size_t>(Indmot3paInternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(Indmot3paInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(Indmot3paExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(Indmot3paExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(Indmot3paExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(Indmot3paCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(Indmot3paCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = INDMOT3PA_MANIFEST;

      explicit Indmot3pa(const ModelDataT& data);
      ~Indmot3pa() override;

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
      IdxT  Flag_{1};
      RealT Lfm_{static_cast<RealT>(0.8)};
      RealT Rs_{static_cast<RealT>(0.013)};
      RealT Xs_{static_cast<RealT>(0.067)};
      RealT Xm_{static_cast<RealT>(3.8)};
      RealT R1_{static_cast<RealT>(0.009)};
      RealT X1_{static_cast<RealT>(0.17)};
      RealT R2_{ZERO<RealT>};
      RealT X2_{ZERO<RealT>};
      RealT H_{static_cast<RealT>(0.7)};
      RealT Etrq_{static_cast<RealT>(2.0)};
      RealT Ftr1_{ZERO<RealT>};
      RealT Ftr2_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT fon_{ZERO<RealT>};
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
