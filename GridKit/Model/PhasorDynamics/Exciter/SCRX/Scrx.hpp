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
#include <GridKit/Model/Signals/SignalPorts.hpp>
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
        VR,                                                 ///< Real bus voltage
        VI,                                                 ///< Imaginary bus voltage
      };

      enum class ScrxCouplingTerms : size_t
      {
        EFD, ///< \f$E_{\mathrm{fd}}\f$ Field-voltage output [p.u.]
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
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::f_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename ScrxData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Scrx, ScrxData>;

        static constexpr auto XLL  = static_cast<size_t>(ScrxInternalVariables::XLL);
        static constexpr auto EFDP = static_cast<size_t>(ScrxInternalVariables::EFDP);
        static constexpr auto EV   = static_cast<size_t>(ScrxInternalVariables::EV);
        static constexpr auto VLL  = static_cast<size_t>(ScrxInternalVariables::VLL);
        static constexpr auto MSRC = static_cast<size_t>(ScrxInternalVariables::MSRC);

        static constexpr auto EC   = static_cast<size_t>(ScrxExternalVariables::EC);
        static constexpr auto ET   = static_cast<size_t>(ScrxExternalVariables::ET);
        static constexpr auto VREF = static_cast<size_t>(ScrxExternalVariables::VREF);
        static constexpr auto VUEL = static_cast<size_t>(ScrxExternalVariables::VUEL);
        static constexpr auto VS   = static_cast<size_t>(ScrxExternalVariables::VS);
        static constexpr auto VOEL = static_cast<size_t>(ScrxExternalVariables::VOEL);
        static constexpr auto VR   = static_cast<size_t>(ScrxExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(ScrxExternalVariables::VI);

        static constexpr auto EFD = static_cast<size_t>(ScrxCouplingTerms::EFD);

      public:
        static constexpr const auto& manifest = SCRX_MANIFEST;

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

        int  setGridKitComponentID(IdxT component_id) override final;
        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();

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
        RealT ec_from_bus_{0};
        RealT et_from_bus_{0};
        RealT uel_on_{0};
        RealT oel_on_{0};

        RealT vref_{0};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;

        /// Device operating point on system base.
        RealT efd_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT et_{ZERO<RealT>};
        RealT ec_{ZERO<RealT>};
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
