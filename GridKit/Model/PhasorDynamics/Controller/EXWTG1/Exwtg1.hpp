/**
 * @file Exwtg1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXWTG1 rotor-resistance control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTG1/Exwtg1Data.hpp>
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
      /// Internal variables of a `Exwtg1`.
      enum class Exwtg1InternalVariables : size_t
      {
        XR,   ///< \f$x_R\f$ Resistance state
        XW,   ///< \f$x_W\f$ Speed regulator state
        XD,   ///< \f$x_\mathrm{DP}\f$ Washout state (component base)
        REXT, ///< \f$R_\mathrm{ext}\f$ External rotor resistance (component base)
      };

      /// External signal variables of a `Exwtg1`.
      enum class Exwtg1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Rotor speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Speed reference, deviation from synchronous speed
        RREF,  ///< \f$R_\mathrm{ref}\f$ External rotor resistance reference
      };

      /**
       * @brief Rotor-resistance control model of a wound-rotor induction generator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exwtg1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Exwtg1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exwtg1, Exwtg1Data>;

      public:
        explicit Exwtg1(const ModelDataT& data);
        ~Exwtg1();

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

        RealT mva_{static_cast<RealT>(100.0)};
        RealT Ta_{static_cast<RealT>(0.05)};
        RealT Kdp_{static_cast<RealT>(0.01)};
        RealT Tdp_{static_cast<RealT>(0.1)};
        RealT Kw_{ONE<RealT>};
        RealT Tw1_{ONE<RealT>};
        RealT Tw2_{static_cast<RealT>(5.0)};
        RealT Rmax_{static_cast<RealT>(0.1)};
        RealT Rmin_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT dR_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT wref_set_{ZERO<RealT>};
        ScalarT rref_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
