/**
 * @file Perc2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PERC2 load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC2/Perc2Data.hpp>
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

    /// Internal variables of a `Perc2`.
    enum class Perc2InternalVariables : size_t
    {
      PCTRL, ///< \f$x_1\f$ Active-power lead-lag state
      QCTRL, ///< \f$x_2\f$ Reactive-power lead-lag state
      DP,    ///< \f$x_P\f$ Active-power washout state
      DQ,    ///< \f$x_Q\f$ Reactive-power washout state
      WF,    ///< \f$\omega_\mathrm{f}\f$ Filtered frequency deviation
      VF,    ///< \f$V_\mathrm{f}\f$ Filtered terminal voltage
      IP,    ///< \f$I_p\f$ Active current (component base)
      IQ,    ///< \f$I_q\f$ Reactive current (component base)
      IPV,   ///< \f$I_{pv}\f$ Limited active current (component base)
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External signal variables of a `Perc2`.
    enum class Perc2ExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
    };

    /**
     * @brief Aggregate power electronic load model with a total current limit.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Perc2 : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::va_system_base_;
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
      using ModelDataT   = Perc2Data<RealT, IdxT>;
      using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Perc2, Perc2Data>;

    public:
      explicit Perc2(const ModelDataT& data);
      ~Perc2();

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

      /// Invert the smooth ramp on its positive range.
      RealT inverseRamp(RealT value) const;

      /// Invert the smooth high-value gate.
      RealT inverseMax(RealT value, RealT other, RealT on) const;

      /// Invert the smooth low-value gate.
      RealT inverseMin(RealT value, RealT other, RealT on) const;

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
      RealT Lfm_{static_cast<RealT>(0.8)};
      RealT Tt_{static_cast<RealT>(0.02)};
      RealT Tv_{static_cast<RealT>(0.02)};
      RealT Tf_{static_cast<RealT>(0.02)};
      RealT Dbdl_{ZERO<RealT>};
      RealT Dbdh_{ZERO<RealT>};
      RealT Kdroop_{static_cast<RealT>(10.0)};
      RealT Kvp_{static_cast<RealT>(0.02)};
      RealT Tvp_{static_cast<RealT>(0.02)};
      RealT Kvq_{static_cast<RealT>(0.5)};
      RealT Tvq_{static_cast<RealT>(0.1)};
      RealT Tap_{ZERO<RealT>};
      RealT Tbp_{ZERO<RealT>};
      RealT Taq_{ZERO<RealT>};
      RealT Tbq_{ZERO<RealT>};
      RealT nP_{ZERO<RealT>};
      RealT nQ_{ONE<RealT>};
      RealT Ipmax_{ONE<RealT>};
      RealT Ipmin_{ZERO<RealT>};
      RealT Iqmax_{static_cast<RealT>(0.66)};
      RealT Iqmin_{static_cast<RealT>(-0.66)};
      RealT Imax_{static_cast<RealT>(2.0)};
      RealT Fcease_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT Lf_{ZERO<RealT>};
      RealT Gvp_{ZERO<RealT>};
      RealT Gvq_{ZERO<RealT>};
      RealT Tap1_{ZERO<RealT>};
      RealT Taq1_{ZERO<RealT>};
      RealT Imx_{ZERO<RealT>};
      RealT Iphi_{ZERO<RealT>};
      RealT Iplo_{ZERO<RealT>};
      RealT Vmin_{ZERO<RealT>};
      RealT Vfreq_{ZERO<RealT>};
      RealT Vinit_{ZERO<RealT>};
      RealT Pinit_{ZERO<RealT>};
      RealT Qinit_{ZERO<RealT>};

      /// Values of unattached signal inputs
      ScalarT freq_set_{ONE<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
