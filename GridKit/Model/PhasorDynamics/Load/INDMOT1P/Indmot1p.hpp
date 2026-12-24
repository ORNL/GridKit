/**
 * @file Indmot1p.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the INDMOT1P load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT1P/Indmot1pData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Indmot1p`.
    enum class Indmot1pInternalVariables : size_t
    {
      OMEGA,  ///< \f$\omega\f$ Speed deviation
      PSIFR,  ///< \f$\psi_{fR}\f$ Forward rotor flux, real component
      PSIFI,  ///< \f$\psi_{fI}\f$ Forward rotor flux, imaginary component
      OMEGAD, ///< \f$\omega_\mathrm{d}\f$ Delayed speed deviation
      PSIBR,  ///< \f$\psi_{bR}\f$ Backward rotor flux, real component
      PSIBI,  ///< \f$\psi_{bI}\f$ Backward rotor flux, imaginary component
      IDR,    ///< \f$I_{dsR}\f$ Main winding current, real component
      IDI,    ///< \f$I_{dsI}\f$ Main winding current, imaginary component
      IQR,    ///< \f$I_{qsR}\f$ Auxiliary winding current, real component
      IQI,    ///< \f$I_{qsI}\f$ Auxiliary winding current, imaginary component
      IR,     ///< \f$I_r\f$ Terminal current, real component (system base)
      II,     ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Indmot1p`.
    enum class Indmot1pExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class Indmot1pCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Single-phase induction motor load model.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Indmot1p : public Component<scalar_type, index_type>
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
      using ModelDataT   = typename Indmot1pData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Indmot1p, Indmot1pData>;

      static constexpr auto OMEGA  = static_cast<size_t>(Indmot1pInternalVariables::OMEGA);
      static constexpr auto PSIFR  = static_cast<size_t>(Indmot1pInternalVariables::PSIFR);
      static constexpr auto PSIFI  = static_cast<size_t>(Indmot1pInternalVariables::PSIFI);
      static constexpr auto OMEGAD = static_cast<size_t>(Indmot1pInternalVariables::OMEGAD);
      static constexpr auto PSIBR  = static_cast<size_t>(Indmot1pInternalVariables::PSIBR);
      static constexpr auto PSIBI  = static_cast<size_t>(Indmot1pInternalVariables::PSIBI);
      static constexpr auto IDR    = static_cast<size_t>(Indmot1pInternalVariables::IDR);
      static constexpr auto IDI    = static_cast<size_t>(Indmot1pInternalVariables::IDI);
      static constexpr auto IQR    = static_cast<size_t>(Indmot1pInternalVariables::IQR);
      static constexpr auto IQI    = static_cast<size_t>(Indmot1pInternalVariables::IQI);
      static constexpr auto Y_IR   = static_cast<size_t>(Indmot1pInternalVariables::IR);
      static constexpr auto Y_II   = static_cast<size_t>(Indmot1pInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(Indmot1pExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(Indmot1pExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(Indmot1pExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(Indmot1pCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(Indmot1pCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = INDMOT1P_MANIFEST;

      explicit Indmot1p(const ModelDataT& data);
      ~Indmot1p() override;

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
      RealT psi_{ZERO<RealT>};
      RealT freq_{ONE<RealT>};
      RealT LF_{ONE<RealT>};
      RealT MBase_{ZERO<RealT>};
      RealT Rds_{static_cast<RealT>(0.0365)};
      RealT Xds_{static_cast<RealT>(0.1033)};
      RealT Rqs_{static_cast<RealT>(0.0729)};
      RealT Xqs_{static_cast<RealT>(0.1489)};
      RealT Xc_{static_cast<RealT>(-2.779)};
      RealT Xm_{static_cast<RealT>(2.28)};
      RealT n_{static_cast<RealT>(1.22)};
      RealT H_{static_cast<RealT>(0.048)};
      RealT Rr_{static_cast<RealT>(0.051)};
      RealT Xr_{static_cast<RealT>(2.33)};
      RealT E1_{ONE<RealT>};
      RealT E2_{static_cast<RealT>(1.2)};
      RealT SE1_{static_cast<RealT>(0.435)};
      RealT SE2_{static_cast<RealT>(1.284)};
      RealT A_{ZERO<RealT>};
      RealT B_{ZERO<RealT>};
      RealT C0_{ONE<RealT>};
      RealT D_{ZERO<RealT>};
      RealT E_{ZERO<RealT>};
      RealT Bpgas_{ZERO<RealT>};
      RealT Tpgas_{static_cast<RealT>(0.5)};

      /// Derived from the parameters and the initial operating point
      RealT Bsat_{ZERO<RealT>};
      RealT Asat_{ZERO<RealT>};
      RealT tau_{ZERO<RealT>};
      RealT kr_{ZERO<RealT>};
      RealT Xqc_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};
      RealT Bsh_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
