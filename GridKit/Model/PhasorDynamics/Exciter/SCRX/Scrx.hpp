/**
 * @file Scrx.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SCRX exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/ScrxData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables and residual rows of a Scrx exciter.
      enum class ScrxInternalVariables : size_t
      {
        XLL,  ///< \f$x_{\mathrm{LL}}\f$ Lead-lag state [p.u.]
        EFDP, ///< \f$E_{\mathrm{fd}}'\f$ Limited exciter output [p.u.]
        EV,   ///< \f$e_V\f$ Voltage error [p.u.]
        VLL,  ///< \f$V_{\mathrm{LL}}\f$ Lead-lag output [p.u.]
        MSRC, ///< \f$M_{\mathrm{src}}\f$ Source multiplier [p.u.]
        EFD,  ///< \f$E_{\mathrm{fd}}\f$ Field-voltage output [p.u.]
      };

      /// External signal variables read or initialized by a Scrx exciter.
      enum class ScrxExternalVariables : size_t
      {
        EC   = static_cast<size_t>(ScrxSignalInputs::ec),   ///< Compensated terminal voltage [p.u.]
        ET   = static_cast<size_t>(ScrxSignalInputs::et),   ///< Terminal voltage [p.u.]
        VREF = static_cast<size_t>(ScrxSignalInputs::vref), ///< Voltage reference [p.u.]
        VUEL = static_cast<size_t>(ScrxSignalInputs::vuel), ///< Under-excitation limiter input [p.u.]
        VS   = static_cast<size_t>(ScrxSignalInputs::vs),   ///< Stabilizer input [p.u.]
        VOEL = static_cast<size_t>(ScrxSignalInputs::voel), ///< Over-excitation limiter input [p.u.]
      };

      /**
       * @brief Static excitation-system model (SCRX).
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Scrx : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = ScrxData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Scrx, ScrxData>;
        using InternalVariablesT = ScrxInternalVariables;
        using ExternalVariablesT = ScrxExternalVariables;

      public:
        explicit Scrx(const ModelDataT& data);

        BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
        {
          return bus_ports_;
        }

        const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
        {
          return bus_ports_;
        }

        ~Scrx();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;
        int evaluateAdjointIntegrand() override final;

        std::vector<RealT*> parameters() override final
        {
          return {&Ta_, &Tb_, &K_, &Te_, &Efdmax_, &Efdmin_, nullptr, &Rc_Rfd_};
        }

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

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

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void readInputs();

        RealT iclamp(RealT output) const;

        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

        RealT Ta_{0};
        RealT Tb_{0};
        RealT K_{1};
        RealT Te_{0};
        RealT Efdmax_{5};
        RealT Efdmin_{-5};
        RealT Cswitch_{0};
        RealT Rc_Rfd_{0};

        RealT bypass_lag_{0};
        RealT bypass_lead_lag_{0};
        RealT ec_from_bus_{0};
        RealT et_from_bus_{0};
        RealT uel_on_{0};
        RealT oel_on_{0};

        ScalarT vref_{0};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
