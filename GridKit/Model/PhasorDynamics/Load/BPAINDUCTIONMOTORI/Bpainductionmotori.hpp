/**
 * @file Bpainductionmotori.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAINDUCTIONMOTORI load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPAINDUCTIONMOTORI/BpainductionmotoriData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    /// Internal variables of a `Bpainductionmotori`.
    enum class BpainductionmotoriInternalVariables : size_t
    {
      OMEGA, ///< \f$\omega\f$ Speed deviation
      MIR,   ///< \f$I_{\mathrm{m},r}\f$ Motor current, real component
      MII,   ///< \f$I_{\mathrm{m},i}\f$ Motor current, imaginary component
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /**
     * @brief Induction motor load model with a steady-state equivalent circuit.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Bpainductionmotori : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT = BpainductionmotoriData<RealT, IdxT>;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Bpainductionmotori, BpainductionmotoriData>;

    public:
      explicit Bpainductionmotori(const ModelDataT& data);
      ~Bpainductionmotori();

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
      RealT mva_{static_cast<RealT>(100.0)};
      RealT Rs_{static_cast<RealT>(0.013)};
      RealT Xs_{static_cast<RealT>(0.067)};
      RealT Xm_{static_cast<RealT>(3.8)};
      RealT Rr_{static_cast<RealT>(0.009)};
      RealT Xr_{static_cast<RealT>(0.17)};
      RealT Emws_{static_cast<RealT>(70.0)};
      RealT A_{ONE<RealT>};
      RealT B_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT H_{ZERO<RealT>};
      RealT C_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};
      RealT Bsh_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
