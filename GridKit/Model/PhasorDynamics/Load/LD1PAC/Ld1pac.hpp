/**
 * @file Ld1pac.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LD1PAC load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LD1PAC/Ld1pacData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Ld1pac`.
    enum class Ld1pacInternalVariables : size_t
    {
      VF,   ///< \f$V_\mathrm{f}\f$ Filtered terminal voltage
      FF,   ///< \f$f_\Delta\f$ Filtered frequency deviation
      TEMP, ///< \f$\theta\f$ Motor temperature
      IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
      II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Ld1pac`.
    enum class Ld1pacExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class Ld1pacCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Performance model of aggregate single-phase air conditioners without stalling.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Ld1pac : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::va_system_base_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename Ld1pacData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Ld1pac, Ld1pacData>;

      static constexpr auto VF   = static_cast<size_t>(Ld1pacInternalVariables::VF);
      static constexpr auto FF   = static_cast<size_t>(Ld1pacInternalVariables::FF);
      static constexpr auto TEMP = static_cast<size_t>(Ld1pacInternalVariables::TEMP);
      static constexpr auto Y_IR = static_cast<size_t>(Ld1pacInternalVariables::IR);
      static constexpr auto Y_II = static_cast<size_t>(Ld1pacInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(Ld1pacExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(Ld1pacExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(Ld1pacExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(Ld1pacCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(Ld1pacCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = LD1PAC_MANIFEST;

      explicit Ld1pac(const ModelDataT& data);
      ~Ld1pac() override;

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
      RealT TV_{static_cast<RealT>(0.02)};
      RealT Tf_{static_cast<RealT>(0.05)};
      RealT CompPF_{static_cast<RealT>(0.98)};
      RealT Rstall_{static_cast<RealT>(0.1)};
      RealT Xstall_{static_cast<RealT>(0.1)};
      RealT Tstall_{static_cast<RealT>(9999.0)};
      RealT LFadj_{ZERO<RealT>};
      RealT KP1_{ZERO<RealT>};
      RealT KP2_{static_cast<RealT>(12.0)};
      RealT NP1_{ONE<RealT>};
      RealT NP2_{static_cast<RealT>(3.2)};
      RealT KQ1_{static_cast<RealT>(6.0)};
      RealT KQ2_{static_cast<RealT>(11.0)};
      RealT NQ1_{static_cast<RealT>(2.0)};
      RealT NQ2_{static_cast<RealT>(2.5)};
      RealT Vbrk_{static_cast<RealT>(0.86)};
      RealT CmpKpf_{ONE<RealT>};
      RealT CmpKqf_{static_cast<RealT>(-3.3)};
      RealT Vc1off_{static_cast<RealT>(0.5)};
      RealT Vc2off_{static_cast<RealT>(0.4)};
      RealT Vc1on_{static_cast<RealT>(0.5)};
      RealT Vc2on_{static_cast<RealT>(0.4)};
      RealT Tth_{static_cast<RealT>(15.0)};
      RealT Th1t_{static_cast<RealT>(0.7)};
      RealT Th2t_{static_cast<RealT>(1.9)};
      RealT fuvr_{ZERO<RealT>};
      RealT MBase_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT Gst_{ZERO<RealT>};
      RealT Bst_{ZERO<RealT>};
      RealT Vbk_{ZERO<RealT>};
      RealT Po_{ZERO<RealT>};
      RealT Qo_{ZERO<RealT>};
      RealT Bsh_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
