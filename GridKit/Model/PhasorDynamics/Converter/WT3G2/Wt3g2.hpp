/**
 * @file Wt3g2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT3G2 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G2/Wt3g2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Wt3g2`.
      enum class Wt3g2InternalVariables : size_t
      {
        EQ,    ///< \f$E_q\f$ Internal voltage
        IP,    ///< \f$I_p\f$ Active-current state (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XPLL,  ///< \f$x_\mathrm{PLL}\f$ PLL integrator
        DELTA, ///< \f$\delta\f$ PLL angle
        IQX,   ///< \f$I_q^\mathrm{extra}\f$ Reactive current absorbed by the high-voltage logic (component base)
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Wt3g2`.
      enum class Wt3g2ExternalVariables : size_t
      {
        EQCMD, ///< \f$E_q^\mathrm{cmd}\f$ Internal voltage command
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command on system base
        VR,
        VI,
      };

      enum class Wt3g2CouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Type 3 wind turbine generator and converter model with low-voltage power logic.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt3g2 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt3g2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt3g2, Wt3g2Data>;

        static constexpr auto EQ    = static_cast<size_t>(Wt3g2InternalVariables::EQ);
        static constexpr auto IP    = static_cast<size_t>(Wt3g2InternalVariables::IP);
        static constexpr auto VM    = static_cast<size_t>(Wt3g2InternalVariables::VM);
        static constexpr auto XPLL  = static_cast<size_t>(Wt3g2InternalVariables::XPLL);
        static constexpr auto DELTA = static_cast<size_t>(Wt3g2InternalVariables::DELTA);
        static constexpr auto IQX   = static_cast<size_t>(Wt3g2InternalVariables::IQX);
        static constexpr auto Y_IR  = static_cast<size_t>(Wt3g2InternalVariables::IR);
        static constexpr auto Y_II  = static_cast<size_t>(Wt3g2InternalVariables::II);
        static constexpr auto PBR   = static_cast<size_t>(Wt3g2InternalVariables::PBR);
        static constexpr auto QBR   = static_cast<size_t>(Wt3g2InternalVariables::QBR);

        static constexpr auto EQCMD = static_cast<size_t>(Wt3g2ExternalVariables::EQCMD);
        static constexpr auto IPCMD = static_cast<size_t>(Wt3g2ExternalVariables::IPCMD);
        static constexpr auto VR    = static_cast<size_t>(Wt3g2ExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Wt3g2ExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Wt3g2CouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Wt3g2CouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = WT3G2_MANIFEST;

        explicit Wt3g2(const ModelDataT& data);
        ~Wt3g2() override;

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
        RealT pbranch_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT eqcmd_{ZERO<RealT>};
        RealT ipcmd_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tiqcmd_{static_cast<RealT>(0.02)};
        RealT Tipcmd_{static_cast<RealT>(0.02)};
        RealT Kpll_{static_cast<RealT>(30.0)};
        RealT Kipll_{ZERO<RealT>};
        RealT Pllmax_{static_cast<RealT>(0.1)};
        RealT VLVPL1_{static_cast<RealT>(0.5)};
        RealT VLVPL2_{static_cast<RealT>(0.9)};
        RealT GLVPL_{static_cast<RealT>(1.11)};
        RealT VHVRCR_{static_cast<RealT>(1.2)};
        RealT CurHVRCR_{static_cast<RealT>(2.0)};
        RealT RIP_LVPL_{static_cast<RealT>(5.0)};
        RealT T_LVPL_{static_cast<RealT>(0.02)};
        RealT Xeq_{static_cast<RealT>(0.8)};

        /// Derived from the parameters and the initial operating point
        RealT lvpl_on_{ZERO<RealT>};
        RealT pll_on_{ZERO<RealT>};
        RealT KL_{ZERO<RealT>};
        RealT VA0_{ZERO<RealT>};
        RealT VA1_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
