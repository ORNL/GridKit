/**
 * @file Ldev1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LDEV1 load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDEV1/Ldev1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Ldev1`.
    enum class Ldev1InternalVariables : size_t
    {
      PCTRL, ///< \f$x_1\f$ Active-power lead-lag state
      QCTRL, ///< \f$x_2\f$ Reactive-power lead-lag state
      DP,    ///< \f$x_P\f$ Active-power washout state
      DQ,    ///< \f$x_Q\f$ Reactive-power washout state
      WF,    ///< \f$\omega_\mathrm{f}\f$ Filtered frequency deviation
      VF,    ///< \f$V_\mathrm{f}\f$ Filtered terminal voltage
      IPA,   ///< \f$I_{pA}\f$ Active current of path A before its fraction (component base)
      IQA,   ///< \f$I_{qA}\f$ Reactive current of path A before its fraction (component base)
      IPB,   ///< \f$I_{pB}\f$ Active current of path B before its fraction (component base)
      IQB,   ///< \f$I_{qB}\f$ Reactive current of path B before its fraction (component base)
      IPC,   ///< \f$I_{pC}\f$ Active current of path C before its fraction (component base)
      IQC,   ///< \f$I_{qC}\f$ Reactive current of path C before its fraction (component base)
      IPD,   ///< \f$I_{pD}\f$ Active current of path D before its fraction (component base)
      IQD,   ///< \f$I_{qD}\f$ Reactive current of path D before its fraction (component base)
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Ldev1`.
    enum class Ldev1ExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class Ldev1CouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Aggregate power electronic load model with four voltage exponents.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Ldev1 : public Component<scalar_type, index_type>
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
      using ModelDataT   = typename Ldev1Data<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Ldev1, Ldev1Data>;

      static constexpr auto PCTRL = static_cast<size_t>(Ldev1InternalVariables::PCTRL);
      static constexpr auto QCTRL = static_cast<size_t>(Ldev1InternalVariables::QCTRL);
      static constexpr auto DP    = static_cast<size_t>(Ldev1InternalVariables::DP);
      static constexpr auto DQ    = static_cast<size_t>(Ldev1InternalVariables::DQ);
      static constexpr auto WF    = static_cast<size_t>(Ldev1InternalVariables::WF);
      static constexpr auto VF    = static_cast<size_t>(Ldev1InternalVariables::VF);
      static constexpr auto IPA   = static_cast<size_t>(Ldev1InternalVariables::IPA);
      static constexpr auto IQA   = static_cast<size_t>(Ldev1InternalVariables::IQA);
      static constexpr auto IPB   = static_cast<size_t>(Ldev1InternalVariables::IPB);
      static constexpr auto IQB   = static_cast<size_t>(Ldev1InternalVariables::IQB);
      static constexpr auto IPC   = static_cast<size_t>(Ldev1InternalVariables::IPC);
      static constexpr auto IQC   = static_cast<size_t>(Ldev1InternalVariables::IQC);
      static constexpr auto IPD   = static_cast<size_t>(Ldev1InternalVariables::IPD);
      static constexpr auto IQD   = static_cast<size_t>(Ldev1InternalVariables::IQD);
      static constexpr auto Y_IR  = static_cast<size_t>(Ldev1InternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(Ldev1InternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(Ldev1ExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(Ldev1ExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(Ldev1ExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(Ldev1CouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(Ldev1CouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = LDEV1_MANIFEST;

      explicit Ldev1(const ModelDataT& data);
      ~Ldev1() override;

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
      RealT Tfltr_{static_cast<RealT>(0.02)};
      RealT Dbd_{ZERO<RealT>};
      RealT Kdroop_{ZERO<RealT>};
      RealT Kvp_{ZERO<RealT>};
      RealT Tvp_{static_cast<RealT>(0.1)};
      RealT Kvq_{ZERO<RealT>};
      RealT Tvq_{static_cast<RealT>(0.1)};
      RealT Ta_{ZERO<RealT>};
      RealT Tb_{static_cast<RealT>(0.02)};
      RealT FrA_{static_cast<RealT>(0.25)};
      RealT FrB_{static_cast<RealT>(0.25)};
      RealT FrC_{static_cast<RealT>(0.25)};
      RealT nPA_{ZERO<RealT>};
      RealT nQA_{ZERO<RealT>};
      RealT nPB_{ONE<RealT>};
      RealT nQB_{ONE<RealT>};
      RealT nPC_{static_cast<RealT>(2.0)};
      RealT nQC_{static_cast<RealT>(2.0)};
      RealT nPD_{ZERO<RealT>};
      RealT nQD_{ONE<RealT>};
      RealT FcA_{ZERO<RealT>};
      RealT FcB_{ZERO<RealT>};
      RealT FcC_{ZERO<RealT>};
      RealT Ipmax_{ONE<RealT>};
      RealT Ipmin_{ZERO<RealT>};
      RealT Iqmax_{static_cast<RealT>(0.66)};
      RealT Iqmin_{static_cast<RealT>(-0.66)};
      RealT Tnum_{static_cast<RealT>(0.02)};

      /// Derived from the parameters and the initial operating point
      RealT Lf_{ZERO<RealT>};
      RealT Gvp_{ZERO<RealT>};
      RealT Gvq_{ZERO<RealT>};
      RealT Tap1_{ZERO<RealT>};
      RealT FrD_{ZERO<RealT>};
      RealT Vmin_{ZERO<RealT>};
      RealT Vinit_{ZERO<RealT>};
      RealT Pinit_{ZERO<RealT>};
      RealT Qinit_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
