/**
 * @file Cimw.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CIMW load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIMW/CimwData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    /// Internal variables of a `Cimw`.
    enum class CimwInternalVariables : size_t
    {
      OMEGA, ///< \f$\omega\f$ Speed deviation
      EPR,   ///< \f$E'_r\f$ Transient voltage, real component
      EPI,   ///< \f$E'_i\f$ Transient voltage, imaginary component
      EKR,   ///< \f$E_{\mathrm{k},r}\f$ Second cage voltage, real component
      EKI,   ///< \f$E_{\mathrm{k},i}\f$ Second cage voltage, imaginary component
      MIR,   ///< \f$I_{\mathrm{m},r}\f$ Motor current, real component
      MII,   ///< \f$I_{\mathrm{m},i}\f$ Motor current, imaginary component
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /**
     * @brief Single- or double-cage induction motor load model with polynomial load torque.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Cimw : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT = CimwData<RealT, IdxT>;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Cimw, CimwData>;

    public:
      explicit Cimw(const ModelDataT& data);
      ~Cimw();

      int setGridKitComponentID(IdxT component_id) override final;
      int allocate() override final;
      int initialize() override final;
      int tagDifferentiable() override final;
      int setAbsoluteTolerance(RealT rel_tol) override final;
      int evaluateResidual() override final;
      int evaluateJacobian() override final;

      Model::ConfigurationChecks verify() const override final;

      BusPortsT& getBusPorts()
      {
        return bus_ports_;
      }

      const Model::VariableMonitorBase* getMonitor() const override;

      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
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

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      IdxT  IT_{1};
      RealT Ra_{static_cast<RealT>(0.013)};
      RealT Xa_{static_cast<RealT>(0.067)};
      RealT Xm_{static_cast<RealT>(3.8)};
      RealT R1_{static_cast<RealT>(0.009)};
      RealT X1_{static_cast<RealT>(0.17)};
      RealT R2_{ZERO<RealT>};
      RealT X2_{ZERO<RealT>};
      RealT E1_{ONE<RealT>};
      RealT SE1_{ZERO<RealT>};
      RealT E2_{static_cast<RealT>(1.2)};
      RealT SE2_{ZERO<RealT>};
      RealT Mbase_{ZERO<RealT>};
      RealT Pmult_{static_cast<RealT>(1.25)};
      RealT H_{static_cast<RealT>(0.7)};
      RealT A_{static_cast<RealT>(0.5)};
      RealT B_{static_cast<RealT>(0.2)};
      RealT D_{ZERO<RealT>};
      RealT E_{static_cast<RealT>(2.0)};

      /// Derived from the parameters and the initial operating point
      RealT SA_{ZERO<RealT>};
      RealT SB_{ZERO<RealT>};
      RealT X1p_{ZERO<RealT>};
      RealT X2p_{ZERO<RealT>};
      RealT R1p_{ZERO<RealT>};
      RealT R2p_{ZERO<RealT>};
      RealT dLp_{ZERO<RealT>};
      RealT dLpp_{ZERO<RealT>};
      RealT dLs_{ZERO<RealT>};
      RealT Lpp_{ZERO<RealT>};
      RealT tau1_{ZERO<RealT>};
      RealT tau2_{ZERO<RealT>};
      RealT c1_{ZERO<RealT>};
      RealT c2_{ZERO<RealT>};
      RealT g_{ZERO<RealT>};
      RealT C0_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};
      RealT Bsh_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
