/**
 * @file Perc2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PERC2 load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC2/Perc2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Perc2`.
    enum class Perc2InternalVariables : size_t
    {
      PCTRL, ///< \f$x_1\f$ Active-power lead-lag state
      QCTRL, ///< \f$x_2\f$ Reactive-power lead-lag state
      DP,    ///< \f$x_P\f$ Active-power washout state
      DQ,    ///< \f$x_Q\f$ Reactive-power washout state
      WF,    ///< \f$\omega_\mathrm{f}\f$ Filtered frequency deviation
      VF,    ///< \f$V_\mathrm{f}\f$ Filtered terminal voltage
      IP,    ///< \f$I_p\f$ Active current (component base)
      IQ,    ///< \f$I_q\f$ Reactive current (component base)
      IPV,   ///< \f$I_{pv}\f$ Limited active current (component base)
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Perc2`.
    enum class Perc2ExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class Perc2CouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Aggregate power electronic load model with a total current limit.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Perc2 : public Component<scalar_type, index_type>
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
      using ModelDataT   = typename Perc2Data<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Perc2, Perc2Data>;

      static constexpr auto PCTRL = static_cast<size_t>(Perc2InternalVariables::PCTRL);
      static constexpr auto QCTRL = static_cast<size_t>(Perc2InternalVariables::QCTRL);
      static constexpr auto DP    = static_cast<size_t>(Perc2InternalVariables::DP);
      static constexpr auto DQ    = static_cast<size_t>(Perc2InternalVariables::DQ);
      static constexpr auto WF    = static_cast<size_t>(Perc2InternalVariables::WF);
      static constexpr auto VF    = static_cast<size_t>(Perc2InternalVariables::VF);
      static constexpr auto IP    = static_cast<size_t>(Perc2InternalVariables::IP);
      static constexpr auto IQ    = static_cast<size_t>(Perc2InternalVariables::IQ);
      static constexpr auto IPV   = static_cast<size_t>(Perc2InternalVariables::IPV);
      static constexpr auto Y_IR  = static_cast<size_t>(Perc2InternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(Perc2InternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(Perc2ExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(Perc2ExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(Perc2ExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(Perc2CouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(Perc2CouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = PERC2_MANIFEST;

      explicit Perc2(const ModelDataT& data);
      ~Perc2() override;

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
      RealT freq_{ONE<RealT>};
      RealT Lfm_{static_cast<RealT>(0.8)};
      RealT Tt_{static_cast<RealT>(0.02)};
      RealT Tv_{static_cast<RealT>(0.02)};
      RealT Tf_{static_cast<RealT>(0.02)};
      RealT Dbdl_{ZERO<RealT>};
      RealT Dbdh_{ZERO<RealT>};
      RealT Kdroop_{static_cast<RealT>(10.0)};
      RealT Kvp_{static_cast<RealT>(0.02)};
      RealT Tvp_{static_cast<RealT>(0.02)};
      RealT Kvq_{static_cast<RealT>(0.5)};
      RealT Tvq_{static_cast<RealT>(0.1)};
      RealT Tap_{ZERO<RealT>};
      RealT Tbp_{ZERO<RealT>};
      RealT Taq_{ZERO<RealT>};
      RealT Tbq_{ZERO<RealT>};
      RealT nP_{ZERO<RealT>};
      RealT nQ_{ONE<RealT>};
      RealT Ipmax_{ONE<RealT>};
      RealT Ipmin_{ZERO<RealT>};
      RealT Iqmax_{static_cast<RealT>(0.66)};
      RealT Iqmin_{static_cast<RealT>(-0.66)};
      RealT Imax_{static_cast<RealT>(2.0)};
      RealT Fcease_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT Lf_{ZERO<RealT>};
      RealT Gvp_{ZERO<RealT>};
      RealT Gvq_{ZERO<RealT>};
      RealT Tap1_{ZERO<RealT>};
      RealT Taq1_{ZERO<RealT>};
      RealT Imx_{ZERO<RealT>};
      RealT Iphi_{ZERO<RealT>};
      RealT Iplo_{ZERO<RealT>};
      RealT Vmin_{ZERO<RealT>};
      RealT Vfreq_{ZERO<RealT>};
      RealT Vinit_{ZERO<RealT>};
      RealT Pinit_{ZERO<RealT>};
      RealT Qinit_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
