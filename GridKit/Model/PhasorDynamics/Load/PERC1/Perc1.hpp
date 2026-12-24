/**
 * @file Perc1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PERC1 load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC1/Perc1Data.hpp>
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

    /// Internal variables of a `Perc1`.
    enum class Perc1InternalVariables : size_t
    {
      PCTRL, ///< \f$x_1\f$ Active-power lead-lag state
      QCTRL, ///< \f$x_2\f$ Reactive-power lead-lag state
      DP,    ///< \f$x_P\f$ Active-power washout state
      DQ,    ///< \f$x_Q\f$ Reactive-power washout state
      WF,    ///< \f$\omega_\mathrm{f}\f$ Filtered frequency deviation
      VF,    ///< \f$V_\mathrm{f}\f$ Filtered terminal voltage
      IP,    ///< \f$I_p\f$ Active current (component base)
      IQ,    ///< \f$I_q\f$ Reactive current (component base)
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External signal variables of a `Perc1`.
    enum class Perc1ExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
    };

    /**
     * @brief Aggregate power electronic load model with voltage and frequency dependence.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Perc1 : public Component<scalar_type, index_type>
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
      using ModelDataT   = Perc1Data<RealT, IdxT>;
      using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Perc1, Perc1Data>;

    public:
      explicit Perc1(const ModelDataT& data);
      ~Perc1();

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

      ScalarT& Vr();
      ScalarT& Vi();
      ScalarT& Ir();
      ScalarT& Ii();

      static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
      static void            logTimeConstantWarning();

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT Lfm_{static_cast<RealT>(0.8)};
      RealT Dbfl_{ZERO<RealT>};
      RealT Dbfh_{ZERO<RealT>};
      RealT Kdroop_{ZERO<RealT>};
      RealT Kvp_{ZERO<RealT>};
      RealT Tvp_{static_cast<RealT>(0.1)};
      RealT Kvq_{ZERO<RealT>};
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
      RealT Fcease_{ZERO<RealT>};
      RealT Tt_{static_cast<RealT>(0.02)};
      RealT Tv_{static_cast<RealT>(0.02)};
      RealT Tf_{static_cast<RealT>(0.02)};

      /// Derived from the parameters and the initial operating point
      RealT Lf_{ZERO<RealT>};
      RealT Gvp_{ZERO<RealT>};
      RealT Gvq_{ZERO<RealT>};
      RealT Tap1_{ZERO<RealT>};
      RealT Taq1_{ZERO<RealT>};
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
