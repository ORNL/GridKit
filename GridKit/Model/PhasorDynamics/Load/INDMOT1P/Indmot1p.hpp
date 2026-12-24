/**
 * @file Indmot1p.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the INDMOT1P load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT1P/Indmot1pData.hpp>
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

    /// Internal variables of a `Indmot1p`.
    enum class Indmot1pInternalVariables : size_t
    {
      OMEGA,  ///< \f$\omega\f$ Speed deviation
      PSIFR,  ///< \f$\psi_{fR}\f$ Forward rotor flux, real component
      PSIFI,  ///< \f$\psi_{fI}\f$ Forward rotor flux, imaginary component
      OMEGAD, ///< \f$\omega_\mathrm{d}\f$ Delayed speed deviation
      PSIBR,  ///< \f$\psi_{bR}\f$ Backward rotor flux, real component
      PSIBI,  ///< \f$\psi_{bI}\f$ Backward rotor flux, imaginary component
      IDR,    ///< \f$I_{dsR}\f$ Main winding current, real component
      IDI,    ///< \f$I_{dsI}\f$ Main winding current, imaginary component
      IQR,    ///< \f$I_{qsR}\f$ Auxiliary winding current, real component
      IQI,    ///< \f$I_{qsI}\f$ Auxiliary winding current, imaginary component
      IR,     ///< \f$I_r\f$ Terminal current, real component (system base)
      II,     ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External signal variables of a `Indmot1p`.
    enum class Indmot1pExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
    };

    /**
     * @brief Single-phase induction motor load model.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Indmot1p : public Component<scalar_type, index_type>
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
      using ModelDataT   = Indmot1pData<RealT, IdxT>;
      using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Indmot1p, Indmot1pData>;

    public:
      explicit Indmot1p(const ModelDataT& data);
      ~Indmot1p();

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

      ScalarT& Vr();
      ScalarT& Vi();
      ScalarT& Ir();
      ScalarT& Ii();

      static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
      static void            logTimeConstantWarning();

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT LF_{ONE<RealT>};
      RealT MBase_{ZERO<RealT>};
      RealT Rds_{static_cast<RealT>(0.0365)};
      RealT Xds_{static_cast<RealT>(0.1033)};
      RealT Rqs_{static_cast<RealT>(0.0729)};
      RealT Xqs_{static_cast<RealT>(0.1489)};
      RealT Xc_{static_cast<RealT>(-2.779)};
      RealT Xm_{static_cast<RealT>(2.28)};
      RealT n_{static_cast<RealT>(1.22)};
      RealT H_{static_cast<RealT>(0.048)};
      RealT Rr_{static_cast<RealT>(0.051)};
      RealT Xr_{static_cast<RealT>(2.33)};
      RealT E1_{ONE<RealT>};
      RealT E2_{static_cast<RealT>(1.2)};
      RealT SE1_{static_cast<RealT>(0.435)};
      RealT SE2_{static_cast<RealT>(1.284)};
      RealT A_{ZERO<RealT>};
      RealT B_{ZERO<RealT>};
      RealT C0_{ONE<RealT>};
      RealT D_{ZERO<RealT>};
      RealT E_{ZERO<RealT>};
      RealT Bpgas_{ZERO<RealT>};
      RealT Tpgas_{static_cast<RealT>(0.5)};

      /// Derived from the parameters and the initial operating point
      RealT Bsat_{ZERO<RealT>};
      RealT Asat_{ZERO<RealT>};
      RealT tau_{ZERO<RealT>};
      RealT kr_{ZERO<RealT>};
      RealT Xqc_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};
      RealT Bsh_{ZERO<RealT>};

      /// Values of unattached signal inputs
      ScalarT freq_set_{ONE<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
