/**
 * @file Svsmo1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SVSMO1 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO1/Svsmo1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Converter
    {
      /// Internal variables of a `Svsmo1`.
      enum class Svsmo1InternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ Voltage measurement state
        X2,    ///< \f$x_2\f$ Voltage regulator integrator (component base)
        BSVC,  ///< \f$B_\mathrm{svc}\f$ Susceptance (component base)
        X4,    ///< \f$x_4\f$ Slow regulator integrator
        X5,    ///< \f$x_5\f$ Transient gain reduction state
        VM,    ///< \f$V_M\f$ Sensed voltage
        VCOMP, ///< \f$V_\mathrm{comp}\f$ Sensed voltage with slope
        VREFC, ///< \f$V_\mathrm{ref}^\mathrm{c}\f$ Reference with slow regulator
        BLIM,  ///< \f$B^\mathrm{lim}\f$ Capacitive limit (component base)
        BORD,  ///< \f$B_\mathrm{ord}\f$ Susceptance order (component base)
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External signal variables of a `Svsmo1`.
      enum class Svsmo1ExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
      };

      /**
       * @brief WECC generic static var system model with a thyristor-controlled reactor.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Svsmo1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Svsmo1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Svsmo1, Svsmo1Data>;

      public:
        explicit Svsmo1(const ModelDataT& data);
        ~Svsmo1();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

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
            const ScalarT* wb,
            const ScalarT* ws,
            ScalarT*       f);

        __attribute__((always_inline)) inline int evaluateBusResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        /// Smooth clamp between moving limits.
        static __attribute__((always_inline)) inline ScalarT clampMoving(ScalarT x, ScalarT lower, ScalarT upper);

        ScalarT& Vr();
        ScalarT& Vi();
        ScalarT& Ir();
        ScalarT& Ii();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT UVSBmax_{ZERO<RealT>};
        RealT UV1_{static_cast<RealT>(0.5)};
        bool  Flag1_{false};
        bool  Flag2_{false};
        RealT Xc1_{static_cast<RealT>(0.02)};
        RealT Xc2_{static_cast<RealT>(0.02)};
        RealT Xc3_{static_cast<RealT>(0.02)};
        RealT Vup_{static_cast<RealT>(1.05)};
        RealT Vlow_{static_cast<RealT>(0.95)};
        RealT Tc1_{ZERO<RealT>};
        RealT Tb1_{static_cast<RealT>(0.01)};
        RealT Tc2_{static_cast<RealT>(0.05)};
        RealT Tb2_{static_cast<RealT>(0.05)};
        RealT Kpv_{ZERO<RealT>};
        RealT Kiv_{static_cast<RealT>(100.0)};
        RealT Vemax_{static_cast<RealT>(0.2)};
        RealT Vemin_{static_cast<RealT>(-0.2)};
        RealT T2_{static_cast<RealT>(0.01)};
        RealT Bmax_{ONE<RealT>};
        RealT Bmin_{static_cast<RealT>(-0.5)};
        RealT Tshrt_{ZERO<RealT>};
        RealT Kps_{ZERO<RealT>};
        RealT Kis_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(0.1)};
        RealT Vrmin_{static_cast<RealT>(-0.1)};
        RealT Vdbd1_{ZERO<RealT>};
        RealT PLLdelay_{ZERO<RealT>};
        RealT Eps_{ZERO<RealT>};
        RealT Bscs_{static_cast<RealT>(50.0)};
        RealT Bsis_{static_cast<RealT>(-25.0)};
        RealT Vrefmin_{static_cast<RealT>(0.8)};
        RealT Vrefmax_{static_cast<RealT>(1.2)};

        /// Derived from the parameters and the initial operating point
        RealT nl_on_{ZERO<RealT>};
        RealT slow_on_{ZERO<RealT>};
        RealT bhi_{ZERO<RealT>};
        RealT blo_{ZERO<RealT>};
        RealT Ptol_{ZERO<RealT>};
        RealT Rtol_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
