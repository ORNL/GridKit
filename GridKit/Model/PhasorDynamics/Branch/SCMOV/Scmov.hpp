/**
 * @file Scmov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SCMOV branch model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Branch/SCMOV/ScmovData.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Scmov`.
    enum class ScmovInternalVariables : size_t
    {
      XV, ///< \f$x_V\f$ Multiple of the protective level current
      E,  ///< \f$E\f$ Varistor energy
      XE, ///< \f$x_E\f$ Normalized timer of the energy limit
      SE, ///< \f$s_E\f$ Permanent bypass command
      XM, ///< \f$x_M\f$ Normalized timer of the varistor current limit
      XC, ///< \f$x_C\f$ Normalized timer of the capacitor current limit
      XI, ///< \f$x_I\f$ Normalized timer of the reinsertion
      S,  ///< \f$s\f$ Bypass state
    };

    /// External variables of a `Scmov`.
    enum class ScmovExternalVariables : size_t
    {
      VR1, ///< \f$V_{r1}\f$ Terminal voltage, real component, bus 1
      VI1, ///< \f$V_{i1}\f$ Terminal voltage, imaginary component, bus 1
      VR2, ///< \f$V_{r2}\f$ Terminal voltage, real component, bus 2
      VI2, ///< \f$V_{i2}\f$ Terminal voltage, imaginary component, bus 2
    };

    /// Coupling terms of a `Scmov`.
    enum class ScmovCouplingTerms : size_t
    {
      IR1, ///< \f$I_{r1}\f$ Current into the bus, real component, bus 1 (system base)
      II1, ///< \f$I_{i1}\f$ Current into the bus, imaginary component, bus 1 (system base)
      IR2, ///< \f$I_{r2}\f$ Current into the bus, real component, bus 2 (system base)
      II2, ///< \f$I_{i2}\f$ Current into the bus, imaginary component, bus 2 (system base)
    };

    /**
     * @brief SCMOV is a series capacitor with a metal-oxide varistor and a bypass switch.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Scmov : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::va_system_base_;
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::in_service_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename ScmovData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Scmov, ScmovData>;

      static constexpr auto XV = static_cast<size_t>(ScmovInternalVariables::XV);
      static constexpr auto E  = static_cast<size_t>(ScmovInternalVariables::E);
      static constexpr auto XE = static_cast<size_t>(ScmovInternalVariables::XE);
      static constexpr auto SE = static_cast<size_t>(ScmovInternalVariables::SE);
      static constexpr auto XM = static_cast<size_t>(ScmovInternalVariables::XM);
      static constexpr auto XC = static_cast<size_t>(ScmovInternalVariables::XC);
      static constexpr auto XI = static_cast<size_t>(ScmovInternalVariables::XI);
      static constexpr auto S  = static_cast<size_t>(ScmovInternalVariables::S);

      static constexpr auto VR1 = static_cast<size_t>(ScmovExternalVariables::VR1);
      static constexpr auto VI1 = static_cast<size_t>(ScmovExternalVariables::VI1);
      static constexpr auto VR2 = static_cast<size_t>(ScmovExternalVariables::VR2);
      static constexpr auto VI2 = static_cast<size_t>(ScmovExternalVariables::VI2);

      static constexpr auto IR1 = static_cast<size_t>(ScmovCouplingTerms::IR1);
      static constexpr auto II1 = static_cast<size_t>(ScmovCouplingTerms::II1);
      static constexpr auto IR2 = static_cast<size_t>(ScmovCouplingTerms::IR2);
      static constexpr auto II2 = static_cast<size_t>(ScmovCouplingTerms::II2);

      /// Series element with a closed bypass and lag of the current measurement
      static constexpr RealT R_BYPASS    = static_cast<RealT>(1.0e-7);
      static constexpr RealT X_BYPASS    = static_cast<RealT>(1.0e-5);
      static constexpr RealT CURRENT_LAG = static_cast<RealT>(1.0e-3);

      /// Goldsworthy model of the conducting varistor
      static constexpr RealT CURRENT_MIN = static_cast<RealT>(0.94879);
      static constexpr RealT CURRENT_MAX = static_cast<RealT>(17.5684);
      static constexpr RealT KR0         = static_cast<RealT>(0.0745);
      static constexpr RealT KR1         = static_cast<RealT>(0.49);
      static constexpr RealT KR2         = static_cast<RealT>(35.0);
      static constexpr RealT KR3         = static_cast<RealT>(0.6);
      static constexpr RealT AR1         = static_cast<RealT>(0.243);
      static constexpr RealT AR2         = static_cast<RealT>(5.0);
      static constexpr RealT AR3         = static_cast<RealT>(1.4);
      static constexpr RealT KX0         = static_cast<RealT>(0.101);
      static constexpr RealT KX1         = static_cast<RealT>(0.005749);
      static constexpr RealT KX2         = static_cast<RealT>(2.088);
      static constexpr RealT AX2         = static_cast<RealT>(0.8566);

    public:
      static constexpr const auto& manifest = SCMOV_MANIFEST;

      explicit Scmov(const ModelDataT& data);
      ~Scmov() override;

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

      /// Admittances of the series element with its bypass and of the varistor
      struct Admittance
      {
        ScalarT g;
        ScalarT b;
        ScalarT gm;
        ScalarT bm;
      };

      RealT      ratedCurrent() const;
      Admittance presentAdmittance() const;
      ScalarT    branchCurrent(ScalarT g, ScalarT b) const;
      ScalarT    seriesResistance() const;
      ScalarT    seriesReactance() const;

      __attribute__((always_inline)) inline Admittance admittance(ScalarT xv, ScalarT s) const;
      __attribute__((always_inline)) inline ScalarT    currentTimer(ScalarT x, ScalarT p, ScalarT bypassed, RealT pickup, RealT delay) const;
      __attribute__((always_inline)) inline ScalarT    voltageSquared(const ScalarT* w) const;

      RealT ir1_{ZERO<RealT>};
      RealT ii1_{ZERO<RealT>};
      RealT ir2_{ZERO<RealT>};
      RealT ii2_{ZERO<RealT>};
      RealT energy_{ZERO<RealT>};
      RealT bypass_{ZERO<RealT>};
      RealT R_{ZERO<RealT>};
      RealT X_{static_cast<RealT>(-0.05)};
      RealT kv_{static_cast<RealT>(230.0)};
      RealT Icrated_{static_cast<RealT>(1000.0)};
      RealT Icappro_{ONE<RealT>};
      RealT Ithresh_{static_cast<RealT>(0.98)};
      RealT Daccel_{static_cast<RealT>(0.1)};
      RealT Enerlim_{static_cast<RealT>(135.7)};
      RealT Enerdly_{ONE<RealT>};
      RealT Imovlim_{static_cast<RealT>(2.0)};
      RealT Imovdly_{ONE<RealT>};
      RealT Icaplim_{static_cast<RealT>(1.1)};
      RealT Icapdly_{static_cast<RealT>(0.8)};
      RealT Operdly_{ZERO<RealT>};
      RealT Iinsert_{static_cast<RealT>(0.3)};
      RealT Tinsert_{static_cast<RealT>(2.0)};
      RealT ImovTup_{static_cast<RealT>(0.1)};
      RealT IcapTup_{static_cast<RealT>(0.2)};

      /// Derived from the parameters and the initial operating point
      RealT s_energy_{ZERO<RealT>};
      RealT s_imov_{ZERO<RealT>};
      RealT s_icap_{ZERO<RealT>};
      RealT energy_limit_{ONE<RealT>};
      RealT Gc_{ZERO<RealT>};
      RealT Bc_{ZERO<RealT>};
      RealT gain_i_{ZERO<RealT>};
      RealT gain_v_{ZERO<RealT>};
      RealT gain_m_{ZERO<RealT>};
      RealT gain_c_{ZERO<RealT>};
      RealT base_mw_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
