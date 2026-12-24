/**
 * @file Wtgptb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WTGPTB pitch-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTB/WtgptbData.hpp>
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
      /// Internal variables of a `Wtgptb`.
      enum class WtgptbInternalVariables : size_t
      {
        THETA,    ///< \f$\theta\f$ Blade pitch angle
        XW,       ///< \f$x_\omega\f$ Pitch-control integrator
        XC,       ///< \f$x_c\f$ Pitch-compensation integrator
        EP,       ///< \f$e_P\f$ Power-order error (component base)
        EW,       ///< \f$e_\omega\f$ Speed error
        THETAREF, ///< \f$\theta_\mathrm{ref}\f$ Pitch command
      };

      /// External signal variables of a `Wtgptb`.
      enum class WtgptbExternalVariables : size_t
      {
        OMEGAT, ///< \f$\omega_t\f$ Turbine speed, absolute per unit
        WREF,   ///< \f$\omega_\mathrm{ref}\f$ Speed reference, absolute per unit
        PORD,   ///< \f$P_\mathrm{ord}\f$ Active-power order on system base
        PREF,   ///< \f$P_\mathrm{ref}\f$ Active-power reference on system base
      };

      /**
       * @brief Wind-turbine pitch controller with speed control and power compensation.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wtgptb : public Component<scalar_type, index_type>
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
        using ModelDataT   = WtgptbData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wtgptb, WtgptbData>;

      public:
        explicit Wtgptb(const ModelDataT& data);
        ~Wtgptb();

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

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Tp_{static_cast<RealT>(0.3)};
        RealT Kpp_{static_cast<RealT>(150.0)};
        RealT Kip_{static_cast<RealT>(25.0)};
        RealT Kpc_{static_cast<RealT>(3.0)};
        RealT Kic_{static_cast<RealT>(30.0)};
        RealT ThetaMin_{ZERO<RealT>};
        RealT ThetaMax_{static_cast<RealT>(27.0)};
        RealT RThetaMin_{static_cast<RealT>(-10.0)};
        RealT RThetaMax_{static_cast<RealT>(10.0)};
        RealT Kcc_{ZERO<RealT>};
        RealT MVABase_{static_cast<RealT>(100.0)};
        RealT ThetaWMin_{ZERO<RealT>};
        RealT ThetaWMax_{static_cast<RealT>(27.0)};
        RealT ThetaCMin_{ZERO<RealT>};
        RealT ThetaCMax_{static_cast<RealT>(27.0)};

        /// Values of unattached signal inputs
        ScalarT omegat_set_{ONE<RealT>};
        ScalarT wref_set_{ONE<RealT>};
        ScalarT pord_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
