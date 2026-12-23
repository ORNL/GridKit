/**
 * @file Wtgtrqa.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WTGTRQA torque-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGTRQA/WtgtrqaData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Controller
    {
      /// Internal variables of a `Wtgtrqa`.
      enum class WtgtrqaInternalVariables : size_t
      {
        WREF, ///< \f$\omega_\mathrm{ref}\f$ Speed reference
        PF,   ///< \f$P_\mathrm{f}\f$ Filtered electrical power (component base)
        XT,   ///< \f$x_T\f$ Torque integrator (component base)
        ERR,  ///< \f$e\f$ Controller error
        TE,   ///< \f$T_\mathrm{e}\f$ Torque command (component base)
        PREF, ///< \f$P^\mathrm{ref}\f$ Active-power reference (system base)
      };

      /// External signal variables of a `Wtgtrqa`.
      enum class WtgtrqaExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        OMEGAG, ///< \f$\omega_g\f$ Generator speed, absolute per unit
        PREF0,  ///< \f$P_\mathrm{ref0}\f$ Active-power reference of the turbine on system base
        SDIP,   ///< \f$s_\mathrm{dip}\f$ Voltage-dip gate
      };

      /**
       * @brief Wind-turbine torque controller with a power-dependent speed reference.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wtgtrqa : public Component<scalar_type, index_type>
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
        using ModelDataT   = WtgtrqaData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wtgtrqa, WtgtrqaData>;

      public:
        explicit Wtgtrqa(const ModelDataT& data);
        ~Wtgtrqa();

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

        /// Invert the smooth clamp on its closed range.
        RealT limiterInput(RealT value, RealT lower, RealT upper) const;

        /// Speed reference of the power lookup table.
        __attribute__((always_inline)) inline ScalarT speedCurve(ScalarT power) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        IdxT  Flag_{0};
        RealT Kip_{static_cast<RealT>(0.6)};
        RealT Kpp_{static_cast<RealT>(3.0)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Twref_{static_cast<RealT>(60.0)};
        RealT Temax_{static_cast<RealT>(1.2)};
        RealT Temin_{ZERO<RealT>};
        RealT P1_{static_cast<RealT>(0.2)};
        RealT Speed1_{static_cast<RealT>(0.58)};
        RealT P2_{static_cast<RealT>(0.4)};
        RealT Speed2_{static_cast<RealT>(0.72)};
        RealT P3_{static_cast<RealT>(0.6)};
        RealT Speed3_{static_cast<RealT>(0.86)};
        RealT P4_{static_cast<RealT>(0.8)};
        RealT Speed4_{ONE<RealT>};
        RealT MVABase_{static_cast<RealT>(100.0)};

        /// Derived from the parameters and the initial operating point
        RealT power_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT omegag_set_{ONE<RealT>};
        ScalarT pref0_set_{ZERO<RealT>};
        ScalarT sdip_set_{ONE<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
