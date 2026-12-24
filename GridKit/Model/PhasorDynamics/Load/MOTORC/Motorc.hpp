/**
 * @file Motorc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the MOTORC load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORC/MotorcData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Motorc`.
    enum class MotorcInternalVariables : size_t
    {
      OMEGA, ///< \f$\omega\f$ Speed deviation
      PSIFR, ///< \f$\psi_{fR}\f$ Forward rotor flux, real component
      PSIFI, ///< \f$\psi_{fI}\f$ Forward rotor flux, imaginary component
      VM,    ///< \f$V_\mathrm{m}\f$ Measured terminal voltage
      PSIBR, ///< \f$\psi_{bR}\f$ Backward rotor flux, real component
      PSIBI, ///< \f$\psi_{bI}\f$ Backward rotor flux, imaginary component
      IDR,   ///< \f$I_{dsR}\f$ Main winding current, real component
      IDI,   ///< \f$I_{dsI}\f$ Main winding current, imaginary component
      IQR,   ///< \f$I_{qsR}\f$ Auxiliary winding current, real component
      IQI,   ///< \f$I_{qsI}\f$ Auxiliary winding current, imaginary component
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Motorc`.
    enum class MotorcExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class MotorcCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Single-phase induction motor load model with contactors.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Motorc : public Component<scalar_type, index_type>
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
      using ModelDataT   = typename MotorcData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Motorc, MotorcData>;

      static constexpr auto OMEGA = static_cast<size_t>(MotorcInternalVariables::OMEGA);
      static constexpr auto PSIFR = static_cast<size_t>(MotorcInternalVariables::PSIFR);
      static constexpr auto PSIFI = static_cast<size_t>(MotorcInternalVariables::PSIFI);
      static constexpr auto VM    = static_cast<size_t>(MotorcInternalVariables::VM);
      static constexpr auto PSIBR = static_cast<size_t>(MotorcInternalVariables::PSIBR);
      static constexpr auto PSIBI = static_cast<size_t>(MotorcInternalVariables::PSIBI);
      static constexpr auto IDR   = static_cast<size_t>(MotorcInternalVariables::IDR);
      static constexpr auto IDI   = static_cast<size_t>(MotorcInternalVariables::IDI);
      static constexpr auto IQR   = static_cast<size_t>(MotorcInternalVariables::IQR);
      static constexpr auto IQI   = static_cast<size_t>(MotorcInternalVariables::IQI);
      static constexpr auto Y_IR  = static_cast<size_t>(MotorcInternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(MotorcInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(MotorcExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(MotorcExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(MotorcExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(MotorcCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(MotorcCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = MOTORC_MANIFEST;

      explicit Motorc(const ModelDataT& data);
      ~Motorc() override;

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
      RealT Rds_{static_cast<RealT>(0.0365)};
      RealT Rqs_{static_cast<RealT>(0.0729)};
      RealT Xm_{static_cast<RealT>(2.28)};
      RealT Xc_{static_cast<RealT>(-2.779)};
      RealT Xds_{static_cast<RealT>(0.1033)};
      RealT Xqs_{static_cast<RealT>(0.1489)};
      RealT Xr_{static_cast<RealT>(2.33)};
      RealT Tpo_{static_cast<RealT>(0.1212)};
      RealT H_{static_cast<RealT>(0.048)};
      RealT D_{ONE<RealT>};
      RealT Asat_{static_cast<RealT>(5.6)};
      RealT Bsat_{static_cast<RealT>(0.7212)};
      RealT n_{static_cast<RealT>(1.22)};
      RealT Vc1off_{static_cast<RealT>(0.5)};
      RealT Vc2off_{static_cast<RealT>(0.4)};
      RealT Vc1on_{static_cast<RealT>(0.5)};
      RealT Vc2on_{static_cast<RealT>(0.4)};
      RealT Fuvr_{ZERO<RealT>};
      RealT Tv_{static_cast<RealT>(0.02)};
      RealT MBase_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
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
