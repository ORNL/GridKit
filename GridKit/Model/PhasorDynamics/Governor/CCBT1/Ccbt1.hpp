/**
 * @file Ccbt1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CCBT1 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CCBT1/Ccbt1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Ccbt1`.
      enum class Ccbt1InternalVariables : size_t
      {
        PRH,   ///< \f$P_\mathrm{RH}\f$ Reheater power (component base)
        VALVE, ///< \f$V\f$ Valve position
        X1,    ///< \f$x_1\f$ Turbine pressure controller integral
        X2,    ///< \f$x_2\f$ Boiler pressure controller integral
        X3,    ///< \f$x_3\f$ Boiler load controller integral
        X4,    ///< \f$x_4\f$ Boiler fuel controller integral
        X5,    ///< \f$x_5\f$ Turbine load controller integral
        X6,    ///< \f$x_6\f$ Load turbine controller integral
        Y1,    ///< \f$y_1\f$ Turbine pressure controller output
        Y2,    ///< \f$y_2\f$ Boiler pressure controller output
        Y3,    ///< \f$y_3\f$ Boiler load controller output
        Y4,    ///< \f$y_4\f$ Boiler fuel controller output
        Y5,    ///< \f$y_5\f$ Turbine load controller output
        Y6,    ///< \f$y_6\f$ Load turbine controller output
        X7,    ///< \f$x_7\f$ Steam flow feedforward derivative state
        XF,    ///< \f$x_\mathrm{F}\f$ Fuel flow
        XW,    ///< \f$x_\mathrm{W}\f$ Steam generation
        PDRUM, ///< \f$p_\mathrm{D}\f$ Drum pressure
        XPLM,  ///< \f$x_\mathrm{PLM}\f$ Low steam pressure limiter state
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered electrical power (component base)
        XG,    ///< \f$x_\mathrm{G}\f$ Governor integral
        ROOT,  ///< \f$r_p\f$ Square root of the steam pressure
        FLOW,  ///< \f$m\f$ Steam flow
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Ccbt1`.
      enum class Ccbt1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Load reference on system base
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Governor speed reference, deviation from synchronous speed
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary load reference on system base
      };

      enum class Ccbt1CouplingTerms : size_t
      {
      };

      /**
       * @brief Steam plant boiler, turbine and governor model with coordinated controls.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ccbt1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Ccbt1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ccbt1, Ccbt1Data>;

        static constexpr auto PRH   = static_cast<size_t>(Ccbt1InternalVariables::PRH);
        static constexpr auto VALVE = static_cast<size_t>(Ccbt1InternalVariables::VALVE);
        static constexpr auto X1    = static_cast<size_t>(Ccbt1InternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(Ccbt1InternalVariables::X2);
        static constexpr auto X3    = static_cast<size_t>(Ccbt1InternalVariables::X3);
        static constexpr auto X4    = static_cast<size_t>(Ccbt1InternalVariables::X4);
        static constexpr auto X5    = static_cast<size_t>(Ccbt1InternalVariables::X5);
        static constexpr auto X6    = static_cast<size_t>(Ccbt1InternalVariables::X6);
        static constexpr auto Y1    = static_cast<size_t>(Ccbt1InternalVariables::Y1);
        static constexpr auto Y2    = static_cast<size_t>(Ccbt1InternalVariables::Y2);
        static constexpr auto Y3    = static_cast<size_t>(Ccbt1InternalVariables::Y3);
        static constexpr auto Y4    = static_cast<size_t>(Ccbt1InternalVariables::Y4);
        static constexpr auto Y5    = static_cast<size_t>(Ccbt1InternalVariables::Y5);
        static constexpr auto Y6    = static_cast<size_t>(Ccbt1InternalVariables::Y6);
        static constexpr auto X7    = static_cast<size_t>(Ccbt1InternalVariables::X7);
        static constexpr auto XF    = static_cast<size_t>(Ccbt1InternalVariables::XF);
        static constexpr auto XW    = static_cast<size_t>(Ccbt1InternalVariables::XW);
        static constexpr auto PDRUM = static_cast<size_t>(Ccbt1InternalVariables::PDRUM);
        static constexpr auto XPLM  = static_cast<size_t>(Ccbt1InternalVariables::XPLM);
        static constexpr auto PMEAS = static_cast<size_t>(Ccbt1InternalVariables::PMEAS);
        static constexpr auto XG    = static_cast<size_t>(Ccbt1InternalVariables::XG);
        static constexpr auto ROOT  = static_cast<size_t>(Ccbt1InternalVariables::ROOT);
        static constexpr auto FLOW  = static_cast<size_t>(Ccbt1InternalVariables::FLOW);
        static constexpr auto PMECH = static_cast<size_t>(Ccbt1InternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(Ccbt1ExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(Ccbt1ExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(Ccbt1ExternalVariables::PREF);
        static constexpr auto WREF  = static_cast<size_t>(Ccbt1ExternalVariables::WREF);
        static constexpr auto PAUX  = static_cast<size_t>(Ccbt1ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = CCBT1_MANIFEST;

        explicit Ccbt1(const ModelDataT& data);
        ~Ccbt1() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Evaluate the valve characteristic.
        __attribute__((always_inline)) inline ScalarT flowArea(ScalarT valve) const;

        RealT pmech_{ZERO<RealT>};
        RealT valve_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT wref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT Trate_{static_cast<RealT>(100.0)};
        IdxT  data_{0};
        RealT rvalve_{static_cast<RealT>(0.05)};
        RealT rpelec_{ZERO<RealT>};
        RealT tpelec_{ONE<RealT>};
        RealT tg_{static_cast<RealT>(0.2)};
        RealT kpgov_{static_cast<RealT>(10.0)};
        RealT kigov_{static_cast<RealT>(2.0)};
        RealT vmax_{ONE<RealT>};
        RealT vmin_{ZERO<RealT>};
        RealT ah_{static_cast<RealT>(0.3)};
        RealT trh_{static_cast<RealT>(8.0)};
        IdxT  ref_{0};
        RealT kp1_{ZERO<RealT>};
        RealT ki1_{ZERO<RealT>};
        RealT max1_{ONE<RealT>};
        RealT min1_{static_cast<RealT>(-1.0)};
        RealT rmax1_{static_cast<RealT>(0.5)};
        RealT rmin1_{static_cast<RealT>(-0.5)};
        RealT kp2_{static_cast<RealT>(2.0)};
        RealT ki2_{static_cast<RealT>(0.02)};
        RealT max2_{ONE<RealT>};
        RealT min2_{static_cast<RealT>(-1.0)};
        RealT rmax2_{static_cast<RealT>(0.5)};
        RealT rmin2_{static_cast<RealT>(-0.5)};
        RealT kp3_{ZERO<RealT>};
        RealT ki3_{ZERO<RealT>};
        RealT max3_{ONE<RealT>};
        RealT min3_{static_cast<RealT>(-1.0)};
        RealT rmax3_{static_cast<RealT>(0.5)};
        RealT rmin3_{static_cast<RealT>(-0.5)};
        RealT kp4_{ONE<RealT>};
        RealT ki4_{static_cast<RealT>(0.1)};
        RealT max4_{static_cast<RealT>(1.1)};
        RealT min4_{ZERO<RealT>};
        RealT rmax4_{static_cast<RealT>(0.5)};
        RealT rmin4_{static_cast<RealT>(-0.5)};
        RealT kp5_{static_cast<RealT>(0.01)};
        RealT ki5_{static_cast<RealT>(0.001)};
        RealT max5_{static_cast<RealT>(0.1)};
        RealT min5_{static_cast<RealT>(-0.1)};
        RealT rmax5_{static_cast<RealT>(0.5)};
        RealT rmin5_{static_cast<RealT>(-0.5)};
        RealT kp6_{ZERO<RealT>};
        RealT ki6_{ZERO<RealT>};
        RealT max6_{ONE<RealT>};
        RealT min6_{static_cast<RealT>(-1.0)};
        RealT rmax6_{static_cast<RealT>(0.5)};
        RealT rmin6_{static_cast<RealT>(-0.5)};
        RealT kp7_{ONE<RealT>};
        RealT kd7_{ZERO<RealT>};
        RealT max7_{static_cast<RealT>(1.1)};
        RealT min7_{ZERO<RealT>};
        RealT td7_{static_cast<RealT>(10.0)};
        RealT kplm_{ONE<RealT>};
        RealT plmref_{static_cast<RealT>(0.9)};
        RealT tf_{static_cast<RealT>(20.0)};
        RealT tw_{static_cast<RealT>(5.0)};
        RealT td_{static_cast<RealT>(100.0)};
        RealT kp_{static_cast<RealT>(0.1)};
        RealT kb_{static_cast<RealT>(20.0)};
        RealT dbd_{ZERO<RealT>};
        IdxT  flag_{0};
        RealT dref_{ZERO<RealT>};
        RealT gv1_{ZERO<RealT>};
        RealT gvb1_{ZERO<RealT>};
        RealT p0_{ONE<RealT>};
        RealT h1_{static_cast<RealT>(0.5)};
        RealT p1_{ONE<RealT>};
        RealT h2_{ONE<RealT>};
        RealT p2_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT Ty_{ZERO<RealT>};
        RealT Tplm_{ZERO<RealT>};
        RealT on1_{ZERO<RealT>};
        RealT on2_{ZERO<RealT>};
        RealT on3_{ZERO<RealT>};
        RealT on4_{ZERO<RealT>};
        RealT on5_{ZERO<RealT>};
        RealT on6_{ZERO<RealT>};
        RealT on7_{ZERO<RealT>};
        RealT slope1_{ZERO<RealT>};
        RealT slope2_{ZERO<RealT>};
        RealT pressref_{ZERO<RealT>};
        RealT bias_{ZERO<RealT>};
        RealT vbias_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
