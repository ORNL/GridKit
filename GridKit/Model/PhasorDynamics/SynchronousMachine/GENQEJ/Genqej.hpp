/**
 * @file Genqej.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GENQEJ machine model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENQEJ/GenqejData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalNode;

    /// Internal variables of a `Genqej`.
    enum class GenqejInternalVariables : size_t
    {
      DELTA,  ///< \f$\delta\f$ Rotor angle
      OMEGA,  ///< \f$\omega\f$ Speed deviation
      EQP,    ///< \f$E'_q\f$ Quadrature axis transient flux
      PSIDP,  ///< \f$\psi'_d\f$ Direct axis sub-transient flux
      EDP,    ///< \f$E'_d\f$ Direct axis transient flux
      PSIQP,  ///< \f$\psi'_q\f$ Quadrature axis sub-transient flux
      PSIDPP, ///< \f$\psi''_d\f$ Total direct axis sub-transient flux
      PSIQPP, ///< \f$\psi''_q\f$ Total quadrature axis sub-transient flux
      KSAT,   ///< \f$k_\mathrm{sat}\f$ Saturation coefficient
      TE,     ///< \f$T_\mathrm{e}\f$ Electrical torque
      ID,     ///< \f$I_d\f$ Direct axis terminal current
      IQ,     ///< \f$I_q\f$ Quadrature axis terminal current
      IR,     ///< \f$I_r\f$ Terminal current, real component (system base)
      II,     ///< \f$I_i\f$ Terminal current, imaginary component (system base)
      IFD,    ///< \f$I_\mathrm{fd}\f$ Field current
      PE,     ///< \f$P_\mathrm{e}\f$ Terminal electrical power (system base)
    };

    /// External signal variables of a `Genqej`.
    enum class GenqejExternalVariables : size_t
    {
      PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power input on system base
      EFD,   ///< \f$E_\mathrm{fd}\f$ Field-voltage input
    };

    /**
     * @brief Synchronous machine model with saturated inductances and current-dependent saturation.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Genqej : public Component<scalar_type, index_type>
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
      using ModelDataT   = GenqejData<RealT, IdxT>;
      using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Genqej, GenqejData>;

    public:
      explicit Genqej(const ModelDataT& data);
      ~Genqej();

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

      ScalarT& Vr();
      ScalarT& Vi();
      ScalarT& Ir();
      ScalarT& Ii();

      static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
      static void            logTimeConstantWarning();

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT speed_{ZERO<RealT>};
      RealT ifd_{ZERO<RealT>};
      RealT pelec_{ZERO<RealT>};
      RealT pmech_{ZERO<RealT>};
      RealT efd_{ZERO<RealT>};
      RealT H_{static_cast<RealT>(3.0)};
      RealT D_{ZERO<RealT>};
      RealT Ra_{ZERO<RealT>};
      RealT Tdop_{static_cast<RealT>(7.0)};
      RealT Tdopp_{static_cast<RealT>(0.04)};
      RealT Tqop_{static_cast<RealT>(0.75)};
      RealT Tqopp_{static_cast<RealT>(0.05)};
      RealT Xd_{static_cast<RealT>(2.1)};
      RealT Xdp_{static_cast<RealT>(0.2)};
      RealT Xdpp_{static_cast<RealT>(0.18)};
      RealT Xq_{static_cast<RealT>(2.0)};
      RealT Xqp_{static_cast<RealT>(0.5)};
      RealT Xqpp_{static_cast<RealT>(0.18)};
      RealT Xl_{static_cast<RealT>(0.15)};
      RealT S10_{ZERO<RealT>};
      RealT S12_{ZERO<RealT>};
      RealT Kis_{ZERO<RealT>};
      IdxT  SatFunc_{0};
      RealT mva_{static_cast<RealT>(100.0)};

      /// Derived from the parameters and the initial operating point
      RealT Xdppm_{ZERO<RealT>};
      RealT Xqpm_{ZERO<RealT>};
      RealT Xqppm_{ZERO<RealT>};
      RealT Tdoppm_{ZERO<RealT>};
      RealT Tqopm_{ZERO<RealT>};
      RealT Tqoppm_{ZERO<RealT>};
      RealT Xd1_{ZERO<RealT>};
      RealT Xd2_{ZERO<RealT>};
      RealT Xd3_{ZERO<RealT>};
      RealT Xd4_{ZERO<RealT>};
      RealT Xd5_{ZERO<RealT>};
      RealT Xq1_{ZERO<RealT>};
      RealT Xq2_{ZERO<RealT>};
      RealT Xq3_{ZERO<RealT>};
      RealT Xq4_{ZERO<RealT>};
      RealT Xq5_{ZERO<RealT>};
      RealT SE_{ZERO<RealT>};
      RealT nsat_{ZERO<RealT>};
      RealT SA_{ZERO<RealT>};
      RealT SB_{ZERO<RealT>};
      RealT SC_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
