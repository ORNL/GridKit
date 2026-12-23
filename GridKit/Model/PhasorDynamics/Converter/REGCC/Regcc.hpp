/**
 * @file Regcc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REGCC converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCC/RegccData.hpp>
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
      /// Internal variables of a `Regcc`.
      enum class RegccInternalVariables : size_t
      {
        XQ,    ///< \f$x_Q\f$ Reactive-current control integrator (component base)
        XP,    ///< \f$x_P\f$ Active-current control integrator (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        EQ,    ///< \f$E_q\f$ Source voltage, quadrature component
        ED,    ///< \f$E_d\f$ Source voltage, direct component
        IQREF, ///< \f$I_q^\mathrm{ref}\f$ Rate-limited reactive-current command (component base)
        IPREF, ///< \f$I_p^\mathrm{ref}\f$ Rate-limited active-current or power command (component base)
        XPLL,  ///< \f$x_\mathrm{PLL}\f$ PLL integrator
        DELTA, ///< \f$\delta\f$ PLL angle
        ITD,   ///< \f$I_{td}\f$ Unlimited terminal current, direct component (component base)
        ITQ,   ///< \f$I_{tq}\f$ Unlimited terminal current, quadrature component (component base)
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External signal variables of a `Regcc`.
      enum class RegccExternalVariables : size_t
      {
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command on system base
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command on system base
      };

      /**
       * @brief Generator/converter model with an inner current control loop and a phase-locked loop.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Regcc : public Component<scalar_type, index_type>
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
        using ModelDataT   = RegccData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Regcc, RegccData>;

      public:
        explicit Regcc(const ModelDataT& data);
        ~Regcc();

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

        /// Smooth rate limit in the direction that increases the magnitude.
        static __attribute__((always_inline)) inline ScalarT rrpwr(ScalarT x, ScalarT f, RealT rate);

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        ScalarT& Vr();
        ScalarT& Vi();
        ScalarT& Ir();
        ScalarT& Ii();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tfltr_{static_cast<RealT>(0.02)};
        RealT Te_{static_cast<RealT>(0.01)};
        RealT rrpwr_{static_cast<RealT>(10.0)};
        RealT Re_{ZERO<RealT>};
        RealT Xe_{static_cast<RealT>(0.15)};
        RealT Iqrmax_{static_cast<RealT>(20.0)};
        RealT Iqrmin_{static_cast<RealT>(-20.0)};
        bool  Rateflag_{false};
        RealT Imax_{static_cast<RealT>(1.3)};
        bool  DQFlag_{false};
        RealT Kip_{ONE<RealT>};
        RealT Kii_{static_cast<RealT>(40.0)};
        RealT Kppll_{static_cast<RealT>(20.0)};
        RealT Kipll_{static_cast<RealT>(700.0)};
        RealT wmax_{static_cast<RealT>(12.0)};
        RealT wmin_{static_cast<RealT>(-12.0)};
        RealT Vdip_{static_cast<RealT>(0.5)};

        /// Derived from the parameters and the initial operating point
        RealT G_{ZERO<RealT>};
        RealT B_{ZERO<RealT>};
        RealT Vmmin_{ZERO<RealT>};
        RealT rate_on_{ZERO<RealT>};
        RealT dprio_{ZERO<RealT>};
        RealT rqmax_on_{ZERO<RealT>};
        RealT rqmin_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ipcmd_set_{ZERO<RealT>};
        ScalarT iqcmd_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
