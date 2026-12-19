/**
 * @file Regcb.hpp
 * @brief REGCB represents a renewable generator/converter as a voltage source behind an impedance.
 */
#pragma once

#include <array>
#include <memory>
#include <vector>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCB/RegcbData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      enum class RegcbInternalVariables : size_t
      {
        IQ,  ///< \f$I_q\f$ Reactive-current state [p.u.]
        XP,  ///< \f$x_p\f$ Active current or power [p.u.]
        VM,  ///< \f$V_M\f$ Filtered terminal voltage [p.u.]
        EQ,  ///< \f$E_q\f$ Internal voltage components [p.u.]
        ED,  ///< \f$E_d\f$ Internal voltage components [p.u.]
        VT,  ///< \f$V_T\f$ Terminal voltage magnitude [p.u.]
        IP,  ///< \f$I_p\f$ Active current before the network interface [p.u.]
        IR,  ///< \f$I_r\f$ Terminal current components [p.u.]
        II,  ///< \f$I_i\f$ Terminal current components [p.u.]
        PBR, ///< \f$P^\mathrm{br}\f$ Terminal active and reactive power [p.u.]
        QBR, ///< \f$Q^\mathrm{br}\f$ Terminal active and reactive power [p.u.]
      };

      enum class RegcbExternalVariables : size_t
      {
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Current commands [p.u.]
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Current commands [p.u.]
        SBLK,  ///< \f$s_\mathrm{blk}\f$ Converter blocking signal [-]
      };

      /// REGCB represents a renewable generator/converter as a voltage source behind an impedance.
      template <typename scalar_type, typename index_type>
      class Regcb : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::h_;

        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = RegcbData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Regcb, RegcbData>;
        using InternalVariablesT = RegcbInternalVariables;
        using ExternalVariablesT = RegcbExternalVariables;
        using BusPortsT          = BusPorts<ScalarT, IdxT, ModelDataT>;

      public:
        explicit Regcb(const ModelDataT& data);
        ~Regcb() override;
        void                       acceptStep() override;
        int                        setGridKitComponentID(IdxT component_id) override final;
        int                        allocate() override final;
        int                        initialize() override final;
        int                        tagDifferentiable() override final;
        int                        setAbsoluteTolerance(RealT rel_tol) override final;
        int                        evaluateResidual() override final;
        int                        evaluateJacobian() override final;
        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

        const BusPortsT& getBusPorts() const
        {
          return bus_ports_;
        }

        template <typename ValueT>
        [[gnu::always_inline]] inline int evaluateInternalResidual(const ValueT* y, [[maybe_unused]] const ValueT* yp, [[maybe_unused]] const ValueT* wb, const ValueT* ws, ValueT* f);
        [[gnu::always_inline]] inline int evaluateBusResidual(const ScalarT* y, const ScalarT* yp, const ScalarT* wb, ScalarT* h);

      private:
        std::vector<std::vector<size_t>> jacobian_rows_;

        void                      initializeParameters(const ModelDataT& data);
        void                      initializeMonitor();
        void                      setDerivedParameters();
        SignalPortsT              ports_;
        BusPortsT                 bus_ports_;
        std::unique_ptr<MonitorT> monitor_;

        RealT mva_{};
        RealT Tg_{0.02};
        RealT TM_{0.02};
        RealT Te_{0.01};
        RealT Rqmin_{-999.0};
        RealT Rqmax_{999.0};
        RealT Rpmax_{10.0};
        bool  RateFlag_{false};
        RealT Re_{0.0};
        RealT Xe_{0.1};
        RealT Imax_{1.2};
        bool  Pqflag_{false};

        RealT conductance_{};
        RealT susceptance_{};
        RealT cos_angle_{};
        RealT sin_angle_{};

        // Supplied operating point
        RealT ipcmd_{};
        RealT iqcmd_{};
        RealT block_{};
        RealT ir_{};
        RealT ii_{};
        RealT pbranch_{};
        RealT qbranch_{};
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
