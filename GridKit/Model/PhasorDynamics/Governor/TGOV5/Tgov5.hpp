/**
 * @file Tgov5.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the TGOV5 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV5/Tgov5Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Tgov5`.
      enum class Tgov5InternalVariables : size_t
      {
        VALVE,   ///< \f$V\f$ Valve position (component base)
        XLL,     ///< \f$x_\mathrm{LL}\f$ Governor lead-lag state (component base)
        MS,      ///< \f$m_s\f$ Steam flow of the turbine bowl (component base)
        P5,      ///< \f$P_5\f$ Reheater power (component base)
        P6,      ///< \f$P_6\f$ Crossover power (component base)
        P7,      ///< \f$P_7\f$ Double reheat power (component base)
        PMEAS,   ///< \f$P^\mathrm{meas}\f$ Filtered electrical power (component base)
        PO,      ///< \f$P_\mathrm{O}\f$ Load reference (component base)
        XF,      ///< \f$x_\mathrm{F}\f$ Fuel flow (component base)
        XW,      ///< \f$x_\mathrm{W}\f$ Heat release (component base)
        XC,      ///< \f$x_\mathrm{C}\f$ Pressure controller lead-lag state
        XI,      ///< \f$x_\mathrm{I}\f$ Pressure controller integral
        PD,      ///< \f$P_\mathrm{D}\f$ Drum pressure
        PMECH,   ///< \f$P_\mathrm{m}^\mathrm{HP}\f$ High-pressure mechanical power (system base)
        PMECHLP, ///< \f$P_\mathrm{m}^\mathrm{LP}\f$ Low-pressure mechanical power (system base)
      };

      /// External variables of a `Tgov5`.
      enum class Tgov5ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ High-pressure machine speed deviation
        FREQ,  ///< \f$f\f$ Bus frequency, absolute per unit
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Tgov5CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type 1 steam turbine-governor model with boiler controls and two shaft outputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Tgov5 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Tgov5Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Tgov5, Tgov5Data>;

        static constexpr auto VALVE   = static_cast<size_t>(Tgov5InternalVariables::VALVE);
        static constexpr auto XLL     = static_cast<size_t>(Tgov5InternalVariables::XLL);
        static constexpr auto MS      = static_cast<size_t>(Tgov5InternalVariables::MS);
        static constexpr auto P5      = static_cast<size_t>(Tgov5InternalVariables::P5);
        static constexpr auto P6      = static_cast<size_t>(Tgov5InternalVariables::P6);
        static constexpr auto P7      = static_cast<size_t>(Tgov5InternalVariables::P7);
        static constexpr auto PMEAS   = static_cast<size_t>(Tgov5InternalVariables::PMEAS);
        static constexpr auto PO      = static_cast<size_t>(Tgov5InternalVariables::PO);
        static constexpr auto XF      = static_cast<size_t>(Tgov5InternalVariables::XF);
        static constexpr auto XW      = static_cast<size_t>(Tgov5InternalVariables::XW);
        static constexpr auto XC      = static_cast<size_t>(Tgov5InternalVariables::XC);
        static constexpr auto XI      = static_cast<size_t>(Tgov5InternalVariables::XI);
        static constexpr auto PD      = static_cast<size_t>(Tgov5InternalVariables::PD);
        static constexpr auto PMECH   = static_cast<size_t>(Tgov5InternalVariables::PMECH);
        static constexpr auto PMECHLP = static_cast<size_t>(Tgov5InternalVariables::PMECHLP);

        static constexpr auto OMEGA = static_cast<size_t>(Tgov5ExternalVariables::OMEGA);
        static constexpr auto FREQ  = static_cast<size_t>(Tgov5ExternalVariables::FREQ);
        static constexpr auto PELEC = static_cast<size_t>(Tgov5ExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(Tgov5ExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Tgov5ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = TGOV5_MANIFEST;

        explicit Tgov5(const ModelDataT& data);
        ~Tgov5() override;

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

        RealT pmech_{ZERO<RealT>};
        RealT pmechlp_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT K_{static_cast<RealT>(20.0)};
        RealT T1_{static_cast<RealT>(0.2)};
        RealT T2_{ZERO<RealT>};
        RealT T3_{static_cast<RealT>(0.1)};
        RealT Uo_{static_cast<RealT>(0.1)};
        RealT Uc_{static_cast<RealT>(-0.2)};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{ZERO<RealT>};
        RealT T4_{static_cast<RealT>(0.3)};
        RealT K1_{static_cast<RealT>(0.3)};
        RealT K2_{ZERO<RealT>};
        RealT T5_{static_cast<RealT>(7.0)};
        RealT K3_{static_cast<RealT>(0.4)};
        RealT K4_{ZERO<RealT>};
        RealT T6_{static_cast<RealT>(0.4)};
        RealT K5_{static_cast<RealT>(0.3)};
        RealT K6_{ZERO<RealT>};
        RealT T7_{ZERO<RealT>};
        RealT K7_{ZERO<RealT>};
        RealT K8_{ZERO<RealT>};
        RealT K9_{ZERO<RealT>};
        RealT K10_{static_cast<RealT>(0.2)};
        RealT K11_{static_cast<RealT>(0.6)};
        RealT K12_{ZERO<RealT>};
        RealT K13_{ZERO<RealT>};
        RealT K14_{static_cast<RealT>(0.1)};
        RealT Rmax_{static_cast<RealT>(0.05)};
        RealT Rmin_{static_cast<RealT>(-0.05)};
        RealT Lmax_{static_cast<RealT>(1.1)};
        RealT Lmin_{ZERO<RealT>};
        RealT C1_{static_cast<RealT>(0.1)};
        RealT C2_{static_cast<RealT>(0.5)};
        RealT C3_{ZERO<RealT>};
        RealT B_{ZERO<RealT>};
        RealT Cb_{static_cast<RealT>(200.0)};
        RealT Ki_{static_cast<RealT>(0.01)};
        RealT Ti_{static_cast<RealT>(200.0)};
        RealT Tr_{static_cast<RealT>(10.0)};
        RealT Tr1_{ONE<RealT>};
        RealT Cmax_{ONE<RealT>};
        RealT Cmin_{static_cast<RealT>(-0.2)};
        RealT Td_{ZERO<RealT>};
        RealT Tf_{static_cast<RealT>(25.0)};
        RealT Tw_{static_cast<RealT>(7.0)};
        RealT Psp_{ONE<RealT>};
        RealT Tmw_{static_cast<RealT>(0.1)};
        RealT Kl_{ONE<RealT>};
        RealT Kmw_{ZERO<RealT>};
        RealT DeltaPe_{static_cast<RealT>(0.02)};

        /// Derived from the parameters and the initial operating point
        RealT khp_{ZERO<RealT>};
        RealT elo_{ZERO<RealT>};
        RealT ehi_{ZERO<RealT>};
        RealT pset_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
