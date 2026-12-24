/**
 * @file Ieeeg1pid.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEEG1PID governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1PID/Ieeeg1pidData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Ieeeg1pid`.
      enum class Ieeeg1pidInternalVariables : size_t
      {
        XDR,     ///< \f$x_R\f$ Electrical power droop (component base)
        XI,      ///< \f$x_\mathrm{I}\f$ Controller integrator (component base)
        XD,      ///< \f$x_D\f$ Controller derivative state (component base)
        PV,      ///< \f$P_\mathrm{v}\f$ Valve opening (component base)
        P5,      ///< \f$P_5\f$ Turbine bowl power (component base)
        P6,      ///< \f$P_6\f$ Reheater power (component base)
        P7,      ///< \f$P_7\f$ Crossover power (component base)
        P8,      ///< \f$P_8\f$ Double reheat power (component base)
        PMECH,   ///< \f$P_\mathrm{m}^\mathrm{HP}\f$ High-pressure mechanical power (system base)
        PMECHLP, ///< \f$P_\mathrm{m}^\mathrm{LP}\f$ Low-pressure mechanical power (system base)
      };

      /// External variables of a `Ieeeg1pid`.
      enum class Ieeeg1pidExternalVariables : size_t
      {
        OMEGA,   ///< \f$\omega\f$ High-pressure machine speed deviation
        PELEC,   ///< \f$P_\mathrm{e}^\mathrm{HP}\f$ High-pressure machine electrical power on system base
        PELECLP, ///< \f$P_\mathrm{e}^\mathrm{LP}\f$ Low-pressure machine electrical power on system base
        PREF,    ///< \f$P^\mathrm{ref}\f$ Speed-load reference on system base
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Ieeeg1pidCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type 1 steam turbine-governor model with a PID controller and two shaft outputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ieeeg1pid : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ieeeg1pidData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ieeeg1pid, Ieeeg1pidData>;

        static constexpr auto XDR     = static_cast<size_t>(Ieeeg1pidInternalVariables::XDR);
        static constexpr auto XI      = static_cast<size_t>(Ieeeg1pidInternalVariables::XI);
        static constexpr auto XD      = static_cast<size_t>(Ieeeg1pidInternalVariables::XD);
        static constexpr auto PV      = static_cast<size_t>(Ieeeg1pidInternalVariables::PV);
        static constexpr auto P5      = static_cast<size_t>(Ieeeg1pidInternalVariables::P5);
        static constexpr auto P6      = static_cast<size_t>(Ieeeg1pidInternalVariables::P6);
        static constexpr auto P7      = static_cast<size_t>(Ieeeg1pidInternalVariables::P7);
        static constexpr auto P8      = static_cast<size_t>(Ieeeg1pidInternalVariables::P8);
        static constexpr auto PMECH   = static_cast<size_t>(Ieeeg1pidInternalVariables::PMECH);
        static constexpr auto PMECHLP = static_cast<size_t>(Ieeeg1pidInternalVariables::PMECHLP);

        static constexpr auto OMEGA   = static_cast<size_t>(Ieeeg1pidExternalVariables::OMEGA);
        static constexpr auto PELEC   = static_cast<size_t>(Ieeeg1pidExternalVariables::PELEC);
        static constexpr auto PELECLP = static_cast<size_t>(Ieeeg1pidExternalVariables::PELECLP);
        static constexpr auto PREF    = static_cast<size_t>(Ieeeg1pidExternalVariables::PREF);
        static constexpr auto PAUX    = static_cast<size_t>(Ieeeg1pidExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = IEEEG1PID_MANIFEST;

        explicit Ieeeg1pid(const ModelDataT& data);
        ~Ieeeg1pid() override;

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

        /// Limit the controller integrator while the valve is at its limit.
        __attribute__((always_inline)) inline ScalarT limitIntegral(ScalarT x, ScalarT f, ScalarT valve) const;

        RealT pmech_{ZERO<RealT>};
        RealT pmechlp_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT peleclp_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT Droop_{static_cast<RealT>(0.05)};
        RealT Tdc_{static_cast<RealT>(0.5)};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ki_{ONE<RealT>};
        RealT Kd_{ZERO<RealT>};
        RealT Td_{static_cast<RealT>(0.1)};
        RealT Tcv_{static_cast<RealT>(0.1)};
        RealT Uo_{static_cast<RealT>(0.1)};
        RealT Uc_{static_cast<RealT>(-0.2)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Pthrot_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(0.3)};
        RealT K1_{static_cast<RealT>(0.3)};
        RealT K2_{ZERO<RealT>};
        RealT Trh_{static_cast<RealT>(8.0)};
        RealT K3_{static_cast<RealT>(0.4)};
        RealT K4_{ZERO<RealT>};
        RealT Tco_{static_cast<RealT>(0.4)};
        RealT K5_{static_cast<RealT>(0.3)};
        RealT K6_{ZERO<RealT>};
        RealT Trhd_{ZERO<RealT>};
        RealT K7_{ZERO<RealT>};
        RealT K8_{ZERO<RealT>};
        RealT Plosshp_{ZERO<RealT>};
        RealT Plosslp_{ZERO<RealT>};
        RealT MBaseH_{static_cast<RealT>(100.0)};
        RealT MBaseL_{static_cast<RealT>(100.0)};
        RealT Dlim_{static_cast<RealT>(0.05)};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT kw_{ZERO<RealT>};
        RealT khp_{ZERO<RealT>};
        RealT klp_{ZERO<RealT>};
        RealT losshp_{ZERO<RealT>};
        RealT losslp_{ZERO<RealT>};
        RealT khinit_{ZERO<RealT>};
        RealT klinit_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
