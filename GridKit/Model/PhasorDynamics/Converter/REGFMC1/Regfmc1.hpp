/**
 * @file Regfmc1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REGFMC1 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMC1/Regfmc1Data.hpp>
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
      /// Internal variables of a `Regfmc1`.
      enum class Regfmc1InternalVariables : size_t
      {
        DELTA, ///< \f$\delta\f$ Internal voltage angle
        E,     ///< \f$E\f$ Internal voltage magnitude
        XD,    ///< \f$x_D\f$ Transient-damping washout state
        DWM,   ///< \f$\omega\f$ Internal frequency deviation
        XE,    ///< \f$x_E\f$ Voltage-controller integral
        WMEAS, ///< \f$\omega_m^\mathrm{meas}\f$ Filtered internal frequency
        PINV,  ///< \f$P_\mathrm{inv}\f$ Filtered active power of the grid-forming branch (component base)
        WREFM, ///< \f$\omega_\mathrm{ref}^\mathrm{meas}\f$ Filtered frequency reference
        VREFM, ///< \f$V_\mathrm{ref}^\mathrm{meas}\f$ Filtered voltage reference
        VINV,  ///< \f$V_\mathrm{inv}\f$ Filtered terminal voltage
        IQINV, ///< \f$I_{Q\mathrm{inv}}\f$ Filtered reactive current of the grid-forming branch (component base)
        IPCMD, ///< \f$I_{P\mathrm{GFL}}^\mathrm{cmd}\f$ Active-current command of the grid-following branch (component base)
        IQCMD, ///< \f$I_{Q\mathrm{GFL}}^\mathrm{cmd}\f$ Reactive-current command of the grid-following branch (component base)
        IPGFL, ///< \f$I_{P\mathrm{GFL}}\f$ Active current of the grid-following branch (component base)
        IQGFL, ///< \f$I_{Q\mathrm{GFL}}\f$ Reactive current of the grid-following branch (component base)
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
        VTERM, ///< \f$V_\mathrm{term}\f$ Terminal voltage magnitude
      };

      /// External signal variables of a `Regfmc1`.
      enum class Regfmc1ExternalVariables : size_t
      {
        VREF,    ///< \f$V_\mathrm{ref}\f$ Voltage reference of the grid-forming branch
        WREF,    ///< \f$\omega_\mathrm{ref}\f$ Frequency reference of the grid-forming branch, absolute per unit
        PCMDGFL, ///< \f$P_\mathrm{GFL}^\mathrm{cmd}\f$ Active-power command of the grid-following branch on system base
        QCMDGFL, ///< \f$Q_\mathrm{GFL}^\mathrm{cmd}\f$ Reactive-power command of the grid-following branch on system base
      };

      /**
       * @brief Grid-forming inverter model with hybrid control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Regfmc1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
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
        using ModelDataT   = Regfmc1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Regfmc1, Regfmc1Data>;

      public:
        explicit Regfmc1(const ModelDataT& data);
        ~Regfmc1();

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

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        /// Smooth clamp between moving limits.
        static __attribute__((always_inline)) inline ScalarT clampMoving(ScalarT x, ScalarT lower, ScalarT upper);

        /// Smooth nonnegative square root.
        static __attribute__((always_inline)) inline ScalarT sqrtramp(ScalarT x);

        ScalarT& Vr();
        ScalarT& Vi();
        ScalarT& Ir();
        ScalarT& Ii();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        bool  FFlag_{true};
        bool  Vflag_{true};
        bool  PQFlag_{true};
        RealT Re_{ZERO<RealT>};
        RealT Xe_{static_cast<RealT>(0.15)};
        RealT Mq_{static_cast<RealT>(0.05)};
        RealT KpE_{ZERO<RealT>};
        RealT KiE_{ONE<RealT>};
        RealT DEmax_{static_cast<RealT>(0.5)};
        RealT DEmin_{static_cast<RealT>(-0.5)};
        RealT DPDmax_{ONE<RealT>};
        RealT DPDmin_{static_cast<RealT>(-1.0)};
        RealT TVr_{static_cast<RealT>(0.02)};
        RealT TVSM_{static_cast<RealT>(0.02)};
        RealT DPGFMmax_{ONE<RealT>};
        RealT DPGFMmin_{static_cast<RealT>(-1.0)};
        RealT Twr_{static_cast<RealT>(0.02)};
        RealT Twm_{static_cast<RealT>(0.02)};
        RealT Mp_{static_cast<RealT>(0.02)};
        RealT Dwmax_{static_cast<RealT>(0.1)};
        RealT Dwmin_{static_cast<RealT>(-0.1)};
        RealT H_{ONE<RealT>};
        RealT D1_{ZERO<RealT>};
        RealT D2_{static_cast<RealT>(100.0)};
        RealT wD_{static_cast<RealT>(5.0)};
        RealT TVf_{static_cast<RealT>(0.02)};
        RealT TPf_{static_cast<RealT>(0.01)};
        RealT TIf_{static_cast<RealT>(0.02)};
        RealT Vmin_{static_cast<RealT>(0.1)};
        RealT Vref0_{ONE<RealT>};
        RealT dbVL1_{static_cast<RealT>(-0.1)};
        RealT dbVH1_{static_cast<RealT>(0.1)};
        RealT Kqv_{static_cast<RealT>(2.0)};
        RealT Imax_{static_cast<RealT>(1.2)};
        RealT Kf_{ONE<RealT>};
        RealT PcmdGFLmax_{ONE<RealT>};
        RealT PcmdGFLmin_{static_cast<RealT>(-1.0)};
        RealT QcmdGFLmax_{static_cast<RealT>(0.436)};
        RealT QcmdGFLmin_{static_cast<RealT>(-0.436)};

        /// Derived from the parameters and the initial operating point
        RealT G_{ZERO<RealT>};
        RealT B_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};
        RealT Ilim_{ZERO<RealT>};
        RealT Kw_{ZERO<RealT>};
        RealT Kv_{ZERO<RealT>};
        RealT pprio_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT wref_set_{ZERO<RealT>};
        ScalarT pcmdgfl_set_{ZERO<RealT>};
        ScalarT qcmdgfl_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
