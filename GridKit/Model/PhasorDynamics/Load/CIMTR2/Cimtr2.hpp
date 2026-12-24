/**
 * @file Cimtr2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CIMTR2 motor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIMTR2/Cimtr2Data.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Cimtr2`.
    enum class Cimtr2InternalVariables : size_t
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

    enum class Cimtr2ExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class Cimtr2CouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Single- or double-cage induction motor model with rotor flux transients.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Cimtr2 : public Component<scalar_type, index_type>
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
      using ModelDataT = typename Cimtr2Data<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Cimtr2, Cimtr2Data>;

      static constexpr auto OMEGA = static_cast<size_t>(Cimtr2InternalVariables::OMEGA);
      static constexpr auto EPR   = static_cast<size_t>(Cimtr2InternalVariables::EPR);
      static constexpr auto EPI   = static_cast<size_t>(Cimtr2InternalVariables::EPI);
      static constexpr auto EKR   = static_cast<size_t>(Cimtr2InternalVariables::EKR);
      static constexpr auto EKI   = static_cast<size_t>(Cimtr2InternalVariables::EKI);
      static constexpr auto MIR   = static_cast<size_t>(Cimtr2InternalVariables::MIR);
      static constexpr auto MII   = static_cast<size_t>(Cimtr2InternalVariables::MII);
      static constexpr auto Y_IR  = static_cast<size_t>(Cimtr2InternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(Cimtr2InternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(Cimtr2ExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(Cimtr2ExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(Cimtr2CouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(Cimtr2CouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = CIMTR2_MANIFEST;

      explicit Cimtr2(const ModelDataT& data);
      ~Cimtr2() override;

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
      RealT Tp_{static_cast<RealT>(0.85)};
      RealT Tpp_{ZERO<RealT>};
      RealT H_{ONE<RealT>};
      RealT X_{static_cast<RealT>(3.9)};
      RealT Xp_{static_cast<RealT>(0.18)};
      RealT Xpp_{ZERO<RealT>};
      RealT Xl_{static_cast<RealT>(0.1)};
      RealT E1_{ONE<RealT>};
      RealT SE1_{static_cast<RealT>(0.03)};
      RealT E2_{static_cast<RealT>(1.2)};
      RealT SE2_{static_cast<RealT>(0.18)};
      RealT D_{static_cast<RealT>(2.0)};

      /// Derived from the parameters and the initial operating point
      RealT SA_{ZERO<RealT>};
      RealT SB_{ZERO<RealT>};
      RealT dXp_{ZERO<RealT>};
      RealT dXs_{ZERO<RealT>};
      RealT Xs_{ZERO<RealT>};
      RealT Tk_{ZERO<RealT>};
      RealT c1_{ZERO<RealT>};
      RealT c2_{ZERO<RealT>};
      RealT g_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
