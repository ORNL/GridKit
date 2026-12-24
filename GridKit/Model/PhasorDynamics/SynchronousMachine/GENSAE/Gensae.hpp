/**
 * @file Gensae.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GENSAE machine model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAE/GensaeData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Gensae`.
    enum class GensaeInternalVariables : size_t
    {
      DELTA,  ///< \f$\delta\f$ Rotor angle
      OMEGA,  ///< \f$\omega\f$ Speed deviation
      EQP,    ///< \f$E'_q\f$ Quadrature axis transient flux
      PSIDP,  ///< \f$\psi'_d\f$ Direct axis sub-transient flux
      PSIQPP, ///< \f$\psi''_q\f$ Total quadrature axis sub-transient flux
      PSIDPP, ///< \f$\psi''_d\f$ Total direct axis sub-transient flux
      KSAT,   ///< \f$k_\mathrm{sat}\f$ Saturation coefficient
      TE,     ///< \f$T_\mathrm{e}\f$ Electrical torque
      ID,     ///< \f$I_d\f$ Direct axis terminal current
      IQ,     ///< \f$I_q\f$ Quadrature axis terminal current
      IR,     ///< \f$I_r\f$ Terminal current, real component (system base)
      II,     ///< \f$I_i\f$ Terminal current, imaginary component (system base)
      IFD,    ///< \f$I_\mathrm{fd}\f$ Field current
      PE,     ///< \f$P_\mathrm{e}\f$ Terminal electrical power (system base)
    };

    /// External variables of a `Gensae`.
    enum class GensaeExternalVariables : size_t
    {
      PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power input on system base
      EFD,   ///< \f$E_\mathrm{fd}\f$ Field-voltage input
      VR,
      VI,
    };

    enum class GensaeCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Salient-pole synchronous machine model with exponential saturation.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Gensae : public Component<scalar_type, index_type>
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

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename GensaeData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Gensae, GensaeData>;

      static constexpr auto DELTA  = static_cast<size_t>(GensaeInternalVariables::DELTA);
      static constexpr auto OMEGA  = static_cast<size_t>(GensaeInternalVariables::OMEGA);
      static constexpr auto EQP    = static_cast<size_t>(GensaeInternalVariables::EQP);
      static constexpr auto PSIDP  = static_cast<size_t>(GensaeInternalVariables::PSIDP);
      static constexpr auto PSIQPP = static_cast<size_t>(GensaeInternalVariables::PSIQPP);
      static constexpr auto PSIDPP = static_cast<size_t>(GensaeInternalVariables::PSIDPP);
      static constexpr auto KSAT   = static_cast<size_t>(GensaeInternalVariables::KSAT);
      static constexpr auto TE     = static_cast<size_t>(GensaeInternalVariables::TE);
      static constexpr auto ID     = static_cast<size_t>(GensaeInternalVariables::ID);
      static constexpr auto IQ     = static_cast<size_t>(GensaeInternalVariables::IQ);
      static constexpr auto Y_IR   = static_cast<size_t>(GensaeInternalVariables::IR);
      static constexpr auto Y_II   = static_cast<size_t>(GensaeInternalVariables::II);
      static constexpr auto IFD    = static_cast<size_t>(GensaeInternalVariables::IFD);
      static constexpr auto PE     = static_cast<size_t>(GensaeInternalVariables::PE);

      static constexpr auto PMECH = static_cast<size_t>(GensaeExternalVariables::PMECH);
      static constexpr auto EFD   = static_cast<size_t>(GensaeExternalVariables::EFD);
      static constexpr auto VR    = static_cast<size_t>(GensaeExternalVariables::VR);
      static constexpr auto VI    = static_cast<size_t>(GensaeExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(GensaeCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(GensaeCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = GENSAE_MANIFEST;

      explicit Gensae(const ModelDataT& data);
      ~Gensae() override;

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
      RealT Tqopp_{static_cast<RealT>(0.05)};
      RealT Xd_{static_cast<RealT>(1.1)};
      RealT Xdp_{static_cast<RealT>(0.3)};
      RealT Xdpp_{static_cast<RealT>(0.2)};
      RealT Xq_{static_cast<RealT>(0.7)};
      RealT Xl_{static_cast<RealT>(0.15)};
      RealT S10_{ZERO<RealT>};
      RealT S12_{ZERO<RealT>};
      RealT mva_{static_cast<RealT>(100.0)};

      /// Derived from the parameters and the initial operating point
      RealT Xd1_{ZERO<RealT>};
      RealT Xd2_{ZERO<RealT>};
      RealT Xd3_{ZERO<RealT>};
      RealT Xd4_{ZERO<RealT>};
      RealT Xd5_{ZERO<RealT>};
      RealT nsat_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
