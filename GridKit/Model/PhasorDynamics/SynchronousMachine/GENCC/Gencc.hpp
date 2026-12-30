/**
 * @file Gencc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GENCC machine model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENCC/GenccData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Gencc`.
    enum class GenccInternalVariables : size_t
    {
      DELTA, ///< \f$\delta\f$ Rotor angle
      OMEGA, ///< \f$\omega\f$ Speed deviation
      EQP,   ///< \f$E'_q\f$ Quadrature axis transient flux
      EQPP,  ///< \f$E''_q\f$ Quadrature axis sub-transient flux
      EDP,   ///< \f$E'_d\f$ Direct axis transient flux
      EDPP,  ///< \f$E''_d\f$ Direct axis sub-transient flux
      KSAT,  ///< \f$k_\mathrm{sat}\f$ Saturation coefficient
    };

    /// External variables of a `Gencc`.
    enum class GenccExternalVariables : size_t
    {
      PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power input on system base
      EFD,   ///< \f$E_\mathrm{fd}\f$ Field-voltage input
      VR,    ///< \f$V_r\f$ Terminal voltage, real component
      VI,    ///< \f$V_i\f$ Terminal voltage, imaginary component
    };

    /// Coupling terms of a `Gencc`.
    enum class GenccCouplingTerms : size_t
    {
      IR,    ///< \f$I_r\f$ Current into the bus, real component (system base)
      II,    ///< \f$I_i\f$ Current into the bus, imaginary component (system base)
      IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
      PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power output (system base)
    };

    /**
     * @brief GENCC is a sixth-order synchronous machine model for one shaft of a cross-compound unit, in which saturation scales the inductances.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Gencc : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::y_indices_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::freq_system_base_;
      using Component<scalar_type, index_type>::va_component_base_;
      using Component<scalar_type, index_type>::in_service_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename GenccData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Gencc, GenccData>;

      static constexpr auto DELTA = static_cast<size_t>(GenccInternalVariables::DELTA);
      static constexpr auto OMEGA = static_cast<size_t>(GenccInternalVariables::OMEGA);
      static constexpr auto EQP   = static_cast<size_t>(GenccInternalVariables::EQP);
      static constexpr auto EQPP  = static_cast<size_t>(GenccInternalVariables::EQPP);
      static constexpr auto EDP   = static_cast<size_t>(GenccInternalVariables::EDP);
      static constexpr auto EDPP  = static_cast<size_t>(GenccInternalVariables::EDPP);
      static constexpr auto KSAT  = static_cast<size_t>(GenccInternalVariables::KSAT);

      static constexpr auto PMECH = static_cast<size_t>(GenccExternalVariables::PMECH);
      static constexpr auto EFD   = static_cast<size_t>(GenccExternalVariables::EFD);
      static constexpr auto VR    = static_cast<size_t>(GenccExternalVariables::VR);
      static constexpr auto VI    = static_cast<size_t>(GenccExternalVariables::VI);

      static constexpr auto IR    = static_cast<size_t>(GenccCouplingTerms::IR);
      static constexpr auto II    = static_cast<size_t>(GenccCouplingTerms::II);
      static constexpr auto IFD   = static_cast<size_t>(GenccCouplingTerms::IFD);
      static constexpr auto PELEC = static_cast<size_t>(GenccCouplingTerms::PELEC);

    public:
      static constexpr const auto& manifest = GENCC_MANIFEST;

      explicit Gencc(const ModelDataT& data);
      ~Gencc() override;

      int  allocate() override final;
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

      /// Terminal quantities of the rotor frame on component base
      struct Stator
      {
        ScalarT sind;
        ScalarT cosd;
        ScalarT vd;
        ScalarT vq;
        ScalarT satd;
        ScalarT satq;
        ScalarT xd;
        ScalarT xq;
        ScalarT id;
        ScalarT iq;
      };

      __attribute__((always_inline)) inline Stator  stator(const ScalarT* y, const ScalarT* w) const;
      __attribute__((always_inline)) inline ScalarT fieldCurrent(ScalarT eqp, ScalarT eqpp, ScalarT satd) const;

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT speed_{ZERO<RealT>};
      RealT ifd_{ZERO<RealT>};
      RealT pelec_{ZERO<RealT>};
      RealT pmech_{ZERO<RealT>};
      RealT efd_{ZERO<RealT>};
      RealT H_{static_cast<RealT>(3.0)};
      RealT D_{ZERO<RealT>};
      RealT Ra_{ZERO<RealT>};
      RealT Tdop_{static_cast<RealT>(7.0)};
      RealT Tdopp_{static_cast<RealT>(0.04)};
      RealT Tqop_{static_cast<RealT>(0.75)};
      RealT Tqopp_{static_cast<RealT>(0.05)};
      RealT Xd_{static_cast<RealT>(2.1)};
      RealT Xdp_{static_cast<RealT>(0.2)};
      RealT Xdpp_{static_cast<RealT>(0.18)};
      RealT Xq_{static_cast<RealT>(2.0)};
      RealT Xqp_{static_cast<RealT>(0.5)};
      RealT Xqpp_{static_cast<RealT>(0.18)};
      RealT Xl_{static_cast<RealT>(0.15)};
      RealT S10_{ZERO<RealT>};
      RealT S12_{ZERO<RealT>};
      RealT mva_{static_cast<RealT>(100.0)};

      /// Derived from the parameters and the initial operating point
      RealT Xd1_{ZERO<RealT>};
      RealT Xq1_{ZERO<RealT>};
      RealT SA_{ZERO<RealT>};
      RealT SB_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
