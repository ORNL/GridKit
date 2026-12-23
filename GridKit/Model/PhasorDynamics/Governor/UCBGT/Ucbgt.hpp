/**
 * @file Ucbgt.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the UCBGT governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UCBGT/UcbgtData.hpp>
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
      /// Internal variables of a `Ucbgt`.
      enum class UcbgtInternalVariables : size_t
      {
        Z1,    ///< \f$z_1\f$ First turbine state (component base)
        Z2,    ///< \f$z_2\f$ Second turbine state (component base)
        VALVE, ///< \f$V\f$ Fuel valve position (component base)
        XD,    ///< \f$x_D\f$ Speed governor derivative state
        TEX,   ///< \f$T_\mathrm{ex}\f$ Measured exhaust temperature (component base)
        XW,    ///< \f$x_\omega\f$ Acceleration washout state
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        XG,    ///< \f$x_G\f$ Speed governor integral state (component base)
        XA,    ///< \f$x_A\f$ Acceleration control integral state (component base)
        XT,    ///< \f$x_T\f$ Temperature control integral state (component base)
        XH,    ///< \f$x_H\f$ Heat transfer state (component base)
        XMW,   ///< \f$x_\mathrm{MW}\f$ Outer power loop integral state
        EG,    ///< \f$e_G\f$ Limited speed error
        FV,    ///< \f$F_\mathrm{v}\f$ Selected fuel flow demand (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Ucbgt`.
      enum class UcbgtExternalVariables : size_t
      {
        OMEGA,  ///< \f$\omega\f$ Machine speed deviation
        PELEC,  ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PMWSET, ///< \f$P^\mathrm{mw}\f$ Outer loop power setpoint on system base
      };

      /**
       * @brief CIGRE 238 gas turbine-governor model with speed, acceleration and temperature control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ucbgt : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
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
        using ModelDataT   = UcbgtData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ucbgt, UcbgtData>;

      public:
        explicit Ucbgt(const ModelDataT& data);
        ~Ucbgt();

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

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Evaluate the temperature curve of speed.
        __attribute__((always_inline)) inline ScalarT speedCurve(ScalarT omega) const;

        /// Apply the deadband and the limit to the speed error.
        __attribute__((always_inline)) inline ScalarT limitError(ScalarT error) const;

        /// Invert the deadband and limit of the speed error.
        RealT inverseError(RealT value) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Rp_{ZERO<RealT>};
        RealT Tp_{static_cast<RealT>(0.1)};
        RealT Rv_{static_cast<RealT>(0.06)};
        RealT Kmwp_{ZERO<RealT>};
        RealT Kmwi_{ZERO<RealT>};
        RealT rfmax_{static_cast<RealT>(0.05)};
        RealT rfmin_{static_cast<RealT>(-0.05)};
        RealT Dbd_{ZERO<RealT>};
        RealT Err_{static_cast<RealT>(0.05)};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT aset_{static_cast<RealT>(0.01)};
        RealT Kpg_{static_cast<RealT>(10.0)};
        RealT Kig_{static_cast<RealT>(2.0)};
        RealT Kdg_{ZERO<RealT>};
        RealT Tdg_{static_cast<RealT>(0.1)};
        RealT Kpa_{static_cast<RealT>(10.0)};
        RealT Kia_{static_cast<RealT>(10.0)};
        RealT Kpt_{ONE<RealT>};
        RealT Kit_{static_cast<RealT>(0.2)};
        RealT Fmax_{ONE<RealT>};
        RealT FMin_{static_cast<RealT>(0.1)};
        RealT Tlimit_{static_cast<RealT>(0.8667)};
        RealT Tthcp_{static_cast<RealT>(2.5)};
        RealT Tn_{static_cast<RealT>(10.0)};
        RealT Td_{static_cast<RealT>(15.0)};
        RealT Tv_{static_cast<RealT>(0.5)};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{static_cast<RealT>(0.1)};
        RealT Fm_{ONE<RealT>};
        RealT Wfo_{static_cast<RealT>(0.2)};
        RealT Kt_{static_cast<RealT>(1.5)};
        RealT Ttn1_{ZERO<RealT>};
        RealT Ttn2_{ZERO<RealT>};
        RealT Ttd1_{static_cast<RealT>(0.5)};
        RealT Ttd2_{ZERO<RealT>};
        RealT x1_{ZERO<RealT>};
        RealT Fx1_{ZERO<RealT>};
        RealT x2_{ZERO<RealT>};
        RealT Fx2_{ZERO<RealT>};
        RealT x3_{ZERO<RealT>};
        RealT Fx3_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT dband_{ZERO<RealT>};
        RealT errmax_{ZERO<RealT>};
        RealT tden2_{ZERO<RealT>};
        RealT curve_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT pmwset_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
