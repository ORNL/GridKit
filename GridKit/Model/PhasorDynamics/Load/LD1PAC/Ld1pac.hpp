/**
 * @file Ld1pac.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LD1PAC load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LD1PAC/Ld1pacData.hpp>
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

    /// Internal variables of a `Ld1pac`.
    enum class Ld1pacInternalVariables : size_t
    {
      VF,   ///< \f$V_\mathrm{f}\f$ Filtered terminal voltage
      FF,   ///< \f$f_\Delta\f$ Filtered frequency deviation
      TEMP, ///< \f$\theta\f$ Motor temperature
      IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
      II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External signal variables of a `Ld1pac`.
    enum class Ld1pacExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
    };

    /**
     * @brief Performance model of aggregate single-phase air conditioners without stalling.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Ld1pac : public Component<scalar_type, index_type>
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
      using ModelDataT   = Ld1pacData<RealT, IdxT>;
      using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Ld1pac, Ld1pacData>;

    public:
      explicit Ld1pac(const ModelDataT& data);
      ~Ld1pac();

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

      /// Voltage where the running curve below breakdown meets the stall curve.
      static RealT stallBreak(RealT po, RealT kp2, RealT np2, RealT vbrk, RealT gstall);

      ScalarT& Vr();
      ScalarT& Vi();
      ScalarT& Ir();
      ScalarT& Ii();

      static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
      static void            logTimeConstantWarning();

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT TV_{static_cast<RealT>(0.02)};
      RealT Tf_{static_cast<RealT>(0.05)};
      RealT CompPF_{static_cast<RealT>(0.98)};
      RealT Rstall_{static_cast<RealT>(0.1)};
      RealT Xstall_{static_cast<RealT>(0.1)};
      RealT Tstall_{static_cast<RealT>(9999.0)};
      RealT LFadj_{ZERO<RealT>};
      RealT KP1_{ZERO<RealT>};
      RealT KP2_{static_cast<RealT>(12.0)};
      RealT NP1_{ONE<RealT>};
      RealT NP2_{static_cast<RealT>(3.2)};
      RealT KQ1_{static_cast<RealT>(6.0)};
      RealT KQ2_{static_cast<RealT>(11.0)};
      RealT NQ1_{static_cast<RealT>(2.0)};
      RealT NQ2_{static_cast<RealT>(2.5)};
      RealT Vbrk_{static_cast<RealT>(0.86)};
      RealT CmpKpf_{ONE<RealT>};
      RealT CmpKqf_{static_cast<RealT>(-3.3)};
      RealT Vc1off_{static_cast<RealT>(0.5)};
      RealT Vc2off_{static_cast<RealT>(0.4)};
      RealT Vc1on_{static_cast<RealT>(0.5)};
      RealT Vc2on_{static_cast<RealT>(0.4)};
      RealT Tth_{static_cast<RealT>(15.0)};
      RealT Th1t_{static_cast<RealT>(0.7)};
      RealT Th2t_{static_cast<RealT>(1.9)};
      RealT fuvr_{ZERO<RealT>};
      RealT MBase_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT Gst_{ZERO<RealT>};
      RealT Bst_{ZERO<RealT>};
      RealT Vbk_{ZERO<RealT>};
      RealT Vsb_{ZERO<RealT>};
      RealT Po_{ZERO<RealT>};
      RealT Qo_{ZERO<RealT>};
      RealT Bsh_{ZERO<RealT>};

      /// Values of unattached signal inputs
      ScalarT freq_set_{ONE<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
