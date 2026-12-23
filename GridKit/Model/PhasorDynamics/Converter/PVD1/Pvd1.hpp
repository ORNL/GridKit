/**
 * @file Pvd1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PVD1 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PVD1/Pvd1Data.hpp>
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
      /// Internal variables of a `Pvd1`.
      enum class Pvd1InternalVariables : size_t
      {
        IQ,   ///< \f$I_q\f$ Reactive current (component base)
        IP,   ///< \f$I_p\f$ Active current (component base)
        FM,   ///< \f$f_M\f$ Filtered frequency
        VC,   ///< \f$V_\mathrm{comp}\f$ Compensated voltage
        IREM, ///< \f$I_\mathrm{rem}\f$ Remaining current on the other axis (component base)
        IPL,  ///< \f$I_p^{\lim}\f$ Limited active current (component base)
        IQL,  ///< \f$I_q^{\lim}\f$ Limited reactive current (component base)
        IQX,  ///< \f$I_q^\mathrm{extra}\f$ Reactive current absorbed by the high-voltage management (component base)
        IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
        II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,  ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,  ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External signal variables of a `Pvd1`.
      enum class Pvd1ExternalVariables : size_t
      {
        FREQ,    ///< \f$f\f$ Bus frequency, absolute per unit
        FREQREF, ///< \f$f_\mathrm{ref}\f$ Frequency reference, absolute per unit
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
        PREF,    ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        QREF,    ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
      };

      /**
       * @brief Distributed photovoltaic system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pvd1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Pvd1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pvd1, Pvd1Data>;

      public:
        explicit Pvd1(const ModelDataT& data);
        ~Pvd1();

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

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

        /// Invert the smooth high-value gate.
        RealT inverseMax(RealT value, RealT other, RealT on) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        ScalarT& Vr();
        ScalarT& Vi();
        ScalarT& Ir();
        ScalarT& Ii();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        bool  Pqflag_{false};
        RealT Xc_{ZERO<RealT>};
        RealT Qmx_{static_cast<RealT>(0.328)};
        RealT Qmn_{static_cast<RealT>(-0.328)};
        RealT V0_{static_cast<RealT>(0.9)};
        RealT V1_{static_cast<RealT>(1.1)};
        RealT Dqdv_{ZERO<RealT>};
        RealT fdbd_{static_cast<RealT>(-0.0006)};
        RealT Ddn_{static_cast<RealT>(20.0)};
        RealT Imax_{static_cast<RealT>(1.2)};
        RealT Vt0_{static_cast<RealT>(0.88)};
        RealT Vt1_{static_cast<RealT>(0.9)};
        RealT Vt2_{static_cast<RealT>(1.1)};
        RealT Vt3_{static_cast<RealT>(1.2)};
        RealT Vrflag_{ONE<RealT>};
        RealT Ft0_{static_cast<RealT>(0.9917)};
        RealT Ft1_{static_cast<RealT>(0.995)};
        RealT Ft2_{static_cast<RealT>(1.005)};
        RealT Ft3_{static_cast<RealT>(1.0083)};
        RealT Frflag_{ONE<RealT>};
        RealT Tg_{static_cast<RealT>(0.02)};
        RealT Tf_{static_cast<RealT>(0.05)};
        RealT Vtmax_{static_cast<RealT>(1.2)};
        RealT Lvpnt1_{static_cast<RealT>(0.8)};
        RealT lvpnt0_{static_cast<RealT>(0.4)};

        /// Derived from the parameters and the initial operating point
        RealT pprio_{ZERO<RealT>};
        RealT Vtmin_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT freq_set_{ONE<RealT>};
        ScalarT freqref_set_{ONE<RealT>};
        ScalarT paux_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT qref_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
