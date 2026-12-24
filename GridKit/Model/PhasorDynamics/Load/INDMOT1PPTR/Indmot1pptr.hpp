/**
 * @file Indmot1pptr.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the INDMOT1PPTR load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT1PPTR/Indmot1pptrData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Indmot1pptr`.
    enum class Indmot1pptrInternalVariables : size_t
    {
      OMEGA, ///< \f$\omega\f$ Speed deviation
      PSIFR, ///< \f$\psi_{fR}\f$ Forward rotor flux, real component
      PSIFI, ///< \f$\psi_{fI}\f$ Forward rotor flux, imaginary component
      VM,    ///< \f$V_\mathrm{m}\f$ Measured terminal voltage
      FRAC,  ///< \f$\phi\f$ Connected fraction of the motors
      PSIBR, ///< \f$\psi_{bR}\f$ Backward rotor flux, real component
      PSIBI, ///< \f$\psi_{bI}\f$ Backward rotor flux, imaginary component
      IDR,   ///< \f$I_{dsR}\f$ Main winding current, real component
      IDI,   ///< \f$I_{dsI}\f$ Main winding current, imaginary component
      IQR,   ///< \f$I_{qsR}\f$ Auxiliary winding current, real component
      IQI,   ///< \f$I_{qsI}\f$ Auxiliary winding current, imaginary component
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Indmot1pptr`.
    enum class Indmot1pptrExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class Indmot1pptrCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Single-phase induction motor load model with progressive tripping and reconnecting.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Indmot1pptr : public Component<scalar_type, index_type>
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
      using ModelDataT   = typename Indmot1pptrData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Indmot1pptr, Indmot1pptrData>;

      static constexpr auto OMEGA = static_cast<size_t>(Indmot1pptrInternalVariables::OMEGA);
      static constexpr auto PSIFR = static_cast<size_t>(Indmot1pptrInternalVariables::PSIFR);
      static constexpr auto PSIFI = static_cast<size_t>(Indmot1pptrInternalVariables::PSIFI);
      static constexpr auto VM    = static_cast<size_t>(Indmot1pptrInternalVariables::VM);
      static constexpr auto FRAC  = static_cast<size_t>(Indmot1pptrInternalVariables::FRAC);
      static constexpr auto PSIBR = static_cast<size_t>(Indmot1pptrInternalVariables::PSIBR);
      static constexpr auto PSIBI = static_cast<size_t>(Indmot1pptrInternalVariables::PSIBI);
      static constexpr auto IDR   = static_cast<size_t>(Indmot1pptrInternalVariables::IDR);
      static constexpr auto IDI   = static_cast<size_t>(Indmot1pptrInternalVariables::IDI);
      static constexpr auto IQR   = static_cast<size_t>(Indmot1pptrInternalVariables::IQR);
      static constexpr auto IQI   = static_cast<size_t>(Indmot1pptrInternalVariables::IQI);
      static constexpr auto Y_IR  = static_cast<size_t>(Indmot1pptrInternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(Indmot1pptrInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(Indmot1pptrExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(Indmot1pptrExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(Indmot1pptrExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(Indmot1pptrCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(Indmot1pptrCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = INDMOT1PPTR_MANIFEST;

      explicit Indmot1pptr(const ModelDataT& data);
      ~Indmot1pptr() override;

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
      RealT Etrq_{ZERO<RealT>};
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
      RealT tau_{ZERO<RealT>};
      RealT Teps_{ZERO<RealT>};
      RealT Vtw_{ZERO<RealT>};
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
