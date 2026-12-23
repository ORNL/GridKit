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
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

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

      /// External signal variables of a `Turczt`.
      enum class TurcztExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        FREQ,  ///< \f$f\f$ Bus frequency, absolute per unit
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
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
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = TurcztData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Turczt, TurcztData>;

      public:
        explicit Turczt(const ModelDataT& data);
        ~Turczt();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            const ScalarT* ws,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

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

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT freq_set_{ONE<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
