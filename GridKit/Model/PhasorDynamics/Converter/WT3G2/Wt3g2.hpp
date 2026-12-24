/**
 * @file Wt3g2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT3G2 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G2/Wt3g2Data.hpp>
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
      /// Internal variables of a `Wt3g2`.
      enum class Wt3g2InternalVariables : size_t
      {
        EQ,    ///< \f$E_q\f$ Internal voltage
        IP,    ///< \f$I_p\f$ Active-current state (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XPLL,  ///< \f$x_\mathrm{PLL}\f$ PLL integrator
        DELTA, ///< \f$\delta\f$ PLL angle
        IQX,   ///< \f$I_q^\mathrm{extra}\f$ Reactive current absorbed by the high-voltage logic (component base)
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External signal variables of a `Wt3g2`.
      enum class Wt3g2ExternalVariables : size_t
      {
        EQCMD, ///< \f$E_q^\mathrm{cmd}\f$ Internal voltage command
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command on system base
      };

      /**
       * @brief Type 3 wind turbine generator and converter model with low-voltage power logic.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt3g2 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Wt3g2Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt3g2, Wt3g2Data>;

      public:
        explicit Wt3g2(const ModelDataT& data);
        ~Wt3g2();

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

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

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
        RealT Tiqcmd_{static_cast<RealT>(0.02)};
        RealT Tipcmd_{static_cast<RealT>(0.02)};
        RealT Kpll_{static_cast<RealT>(30.0)};
        RealT Kipll_{ZERO<RealT>};
        RealT Pllmax_{static_cast<RealT>(0.1)};
        RealT VLVPL1_{static_cast<RealT>(0.5)};
        RealT VLVPL2_{static_cast<RealT>(0.9)};
        RealT GLVPL_{static_cast<RealT>(1.11)};
        RealT VHVRCR_{static_cast<RealT>(1.2)};
        RealT CurHVRCR_{static_cast<RealT>(2.0)};
        RealT RIP_LVPL_{static_cast<RealT>(5.0)};
        RealT T_LVPL_{static_cast<RealT>(0.02)};
        RealT Xeq_{static_cast<RealT>(0.8)};

        /// Derived from the parameters and the initial operating point
        RealT lvpl_on_{ZERO<RealT>};
        RealT pll_on_{ZERO<RealT>};
        RealT KL_{ZERO<RealT>};
        RealT VA0_{ZERO<RealT>};
        RealT VA1_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT eqcmd_set_{ZERO<RealT>};
        ScalarT ipcmd_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
