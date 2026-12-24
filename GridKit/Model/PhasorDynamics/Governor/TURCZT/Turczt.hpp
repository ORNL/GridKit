/**
 * @file Turczt.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the TURCZT governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TURCZT/TurcztData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Turczt`.
      enum class TurcztInternalVariables : size_t
      {
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered electrical power (component base)
        XNT,   ///< \f$N_T\f$ Power controller integral
        XEHP,  ///< \f$x_\mathrm{EHP}\f$ Electro-hydraulic converter output
        GATE,  ///< \f$G\f$ Valve opening
        XHP,   ///< \f$x_\mathrm{HP}\f$ High-pressure turbine power
        XW,    ///< \f$x_W\f$ Water column state
        XR,    ///< \f$x_R\f$ Reheater power
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Turczt`.
      enum class TurcztExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        FREQ,  ///< \f$f\f$ Bus frequency, absolute per unit
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class TurcztCouplingTerms : size_t
      {
      };

      /**
       * @brief Czech steam and hydro turbine-governor model with an electrical power controller.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Turczt : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename TurcztData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Turczt, TurcztData>;

        static constexpr auto PMEAS = static_cast<size_t>(TurcztInternalVariables::PMEAS);
        static constexpr auto XNT   = static_cast<size_t>(TurcztInternalVariables::XNT);
        static constexpr auto XEHP  = static_cast<size_t>(TurcztInternalVariables::XEHP);
        static constexpr auto GATE  = static_cast<size_t>(TurcztInternalVariables::GATE);
        static constexpr auto XHP   = static_cast<size_t>(TurcztInternalVariables::XHP);
        static constexpr auto XW    = static_cast<size_t>(TurcztInternalVariables::XW);
        static constexpr auto XR    = static_cast<size_t>(TurcztInternalVariables::XR);
        static constexpr auto PMECH = static_cast<size_t>(TurcztInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(TurcztExternalVariables::OMEGA);
        static constexpr auto FREQ  = static_cast<size_t>(TurcztExternalVariables::FREQ);
        static constexpr auto PELEC = static_cast<size_t>(TurcztExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(TurcztExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(TurcztExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = TURCZT_MANIFEST;

        explicit Turczt(const ModelDataT& data);
        ~Turczt() override;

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
        RealT speed_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        bool  SWITCH_{true};
        RealT fDEAD_{ZERO<RealT>};
        RealT fMin_{static_cast<RealT>(-0.05)};
        RealT fMax_{static_cast<RealT>(0.05)};
        RealT KKOR_{ZERO<RealT>};
        RealT KM_{ONE<RealT>};
        RealT KP_{static_cast<RealT>(0.5)};
        RealT SDEAD_{ZERO<RealT>};
        RealT KSTAT_{static_cast<RealT>(20.0)};
        RealT KHP_{static_cast<RealT>(0.3)};
        RealT TC_{static_cast<RealT>(0.1)};
        RealT TI_{static_cast<RealT>(10.0)};
        RealT TEHP_{static_cast<RealT>(0.1)};
        RealT TV_{static_cast<RealT>(0.2)};
        RealT THP_{static_cast<RealT>(0.3)};
        RealT TR_{static_cast<RealT>(8.0)};
        RealT TW_{ONE<RealT>};
        RealT NTmax_{ONE<RealT>};
        RealT NTmin_{ZERO<RealT>};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Vmin_{static_cast<RealT>(-0.3)};
        RealT Vmax_{static_cast<RealT>(0.3)};

        /// Derived from the parameters and the initial operating point
        RealT steam_on_{ZERO<RealT>};
        RealT ki_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
