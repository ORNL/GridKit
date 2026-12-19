/**
 * @file Reece.hpp
 * @brief REECE supplies active- and reactive-current commands to a renewable generator/converter.
 */
#pragma once

#include <array>
#include <memory>
#include <vector>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/ReeceData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      enum class ReeceInternalVariables : size_t
      {
        VMEAS,   ///< \f$V^\mathrm{meas}\f$ Filtered terminal and compensated voltages [p.u.]
        VCTRL,   ///< \f$V^\mathrm{ctrl}\f$ Filtered terminal and compensated voltages [p.u.]
        PMEAS,   ///< \f$P^\mathrm{meas}\f$ Filtered electrical power [p.u.]
        XPIQ,    ///< \f$x_Q^\mathrm{PI}\f$ Q, voltage, and active-power controller states [p.u.]
        XPIV,    ///< \f$x_V^\mathrm{PI}\f$ Q, voltage, and active-power controller states [p.u.]
        XPIP,    ///< \f$x_P^\mathrm{PI}\f$ Q, voltage, and active-power controller states [p.u.]
        QV,      ///< \f$Q_V\f$ Reactive-current lag state [p.u.]
        PLIM,    ///< \f$P^\mathrm{lim}\f$ Rate-limited reference and power order [p.u.]
        PORD,    ///< \f$P^\mathrm{ord}\f$ Rate-limited reference and power order [p.u.]
        VT,      ///< \f$V_T\f$ Terminal and compensated voltage magnitudes [p.u.]
        VCOMP,   ///< \f$V^\mathrm{comp}\f$ Terminal and compensated voltage magnitudes [p.u.]
        SDIP,    ///< \f$s_\mathrm{dip}\f$ Voltage-dip and blocking indications [-]
        SBLK,    ///< \f$s_\mathrm{blk}\f$ Voltage-dip and blocking indications [-]
        IQINJ,   ///< \f$I_q^\mathrm{inj}\f$ Reactive-current injection [p.u.]
        EQ,      ///< \f$e_Q\f$ Q, voltage, and active-power errors [p.u.]
        EV,      ///< \f$e_V\f$ Q, voltage, and active-power errors [p.u.]
        EP,      ///< \f$e_P\f$ Q, voltage, and active-power errors [p.u.]
        IPCMD,   ///< \f$I_p^\mathrm{cmd}\f$ Current commands [p.u.]
        IQCMD,   ///< \f$I_q^\mathrm{cmd}\f$ Current commands [p.u.]
        PORDSYS, ///< \f$P_\mathrm{sys}^\mathrm{ord}\f$ Active-power order on system base
      };

      enum class ReeceExternalVariables : size_t
      {
        IR,     ///< \f$I_r\f$ Terminal current components [p.u.]
        II,     ///< \f$I_i\f$ Terminal current components [p.u.]
        PE,     ///< \f$P_\mathrm{e}\f$ Electrical power feedback [p.u.]
        QGEN,   ///< \f$Q^\mathrm{gen}\f$ Electrical power feedback [p.u.]
        OMEGA,  ///< \f$\omega\f$ Generator speed deviation [p.u.]
        PAUX,   ///< \f$P^\mathrm{aux}\f$ Auxiliary power and active-power reference [p.u.]
        QEXT,   ///< \f$Q^\mathrm{ext}\f$ Reactive-power or voltage reference [p.u.]
        PFAREF, ///< \f$\phi^\mathrm{ref}\f$ Power-factor angle reference [rad]
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active-power reference [p.u.]
      };

      /// REECE supplies active- and reactive-current commands to a renewable generator/converter.
      template <typename scalar_type, typename index_type>
      class Reece : public Component<scalar_type, index_type>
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

        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = ReeceData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Reece, ReeceData>;
        using InternalVariablesT = ReeceInternalVariables;
        using ExternalVariablesT = ReeceExternalVariables;
        using BusPortsT          = BusPorts<ScalarT, IdxT, ModelDataT>;

      public:
        explicit Reece(const ModelDataT& data);
        ~Reece() override;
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

        int rootCount() const override
        {
          return 7;
        }

        void evaluateRoots(RealT* roots) const override;
        void handleRoots(const int* directions) override;

      private:
        std::vector<std::vector<size_t>> jacobian_rows_;

        void                      initializeParameters(const ModelDataT& data);
        void                      initializeMonitor();
        void                      setDerivedParameters();
        SignalPortsT              ports_;
        BusPortsT                 bus_ports_;
        std::unique_ptr<MonitorT> monitor_;

        RealT mva_{};
        bool  Vcmpflag_{false};
        bool  PfFlag_{false};
        bool  VFlag_{true};
        RealT QFlag_{1};
        bool  PEflag_{false};
        bool  Pflag_{false};
        bool  Pqflag_{false};
        bool  PqflagFRT_{false};
        RealT Trv_{0.02};
        RealT Tr1_{0.02};
        RealT Rc_{0.0};
        RealT Xc_{0.0};
        RealT Kc_{0.0};
        RealT Vdip_{0.85};
        RealT Vup_{1.15};
        bool  has_vref_{};
        RealT Vref0_{};
        RealT Vref1_{0.0};
        RealT dbd1_{0.0};
        RealT dbd2_{0.0};
        RealT kqv_{5.0};
        RealT Iql1_{-1.1};
        RealT Iqh1_{1.1};
        RealT Iqfrz_{0.0};
        RealT Thld_{0.0};
        RealT Thld2_{0.0};
        RealT Tp_{0.02};
        RealT QVmin_{};
        RealT QVmax_{};
        RealT Vmin_{0.9};
        RealT Vmax_{1.1};
        RealT Kqp_{};
        RealT Kvp_{};
        RealT Kpp_{};
        RealT Kqi_{};
        RealT Kvi_{};
        RealT Kpi_{};
        RealT Tiq_{0.02};
        RealT Tpord_{0.02};
        RealT dPmin_{-99.0};
        RealT dPmax_{99.0};
        RealT Pmin_{0.0};
        RealT Pmax_{1.0};
        RealT Imax_{1.2};
        RealT Ke_{0.0};
        RealT Vblkl_{};
        RealT Vblkh_{};
        RealT Tblkdelay_{0.0};

        struct Curve
        {
          std::array<RealT, 10> voltage{};
          std::array<RealT, 10> current{};

          template <typename T>
          T operator()(T voltage_in) const
          {
            T limit{current.front()};
            for (size_t j = 1; j < voltage.size(); ++j)
              limit += Math::linseg(voltage_in, voltage[j - 1], voltage[j], current[j] - current[j - 1]);
            return limit;
          }
        };

        Curve p_curve_, q_curve_;
        RealT injection_reference_{};
        bool  dipping_{}, blocking_{};
        RealT hold_p_until_{}, hold_q_until_{}, unblock_at_{};
        RealT held_ip_{}, held_ipmax_{}, held_iq_{};

        template <typename T>
        T compensatedVoltage(T vr, T vi, T ir, T ii, T vt, T q) const
        {
          if (!Vcmpflag_)
            return vt + Kc_ * this->toComponentBase(q);
          const T r = vr - this->toComponentBase(Rc_ * ir - Xc_ * ii);
          const T i = vi - this->toComponentBase(Rc_ * ii + Xc_ * ir);
          return std::sqrt(r * r + i * i);
        }

        template <typename T>
        T reactiveLimit(T voltage, T ip, bool p_priority) const
        {
          const T high = static_cast<RealT>(p_priority) * this->toComponentBase(ip);
          return Math::min(q_curve_(voltage), Math::sqrtramp((Imax_ - high) * (Imax_ + high)));
        }

        template <typename T>
        T activeLimit(T voltage, T iq, bool p_priority) const
        {
          const T high      = static_cast<RealT>(!p_priority) * this->toComponentBase(iq);
          const T available = Math::min(p_curve_(voltage), Math::sqrtramp((Imax_ - high) * (Imax_ + high)));
          return HALF<RealT> * (available + std::abs(available));
        }

        template <typename T>
        T injection(T voltage) const
        {
          return Math::clamp(kqv_ * Math::deadband2(injection_reference_ - voltage, dbd1_, dbd2_), Iql1_, Iqh1_);
        }

        template <typename T>
        T command(T qext, T power, T angle) const
        {
          const T reference = (QFlag_ == 1 && !VFlag_) ? qext : PfFlag_ ? power * std::tan(angle)
                                                                        : this->toComponentBase(qext);
          return Math::clamp(reference, QVmin_, QVmax_);
        }

        template <typename T>
        T rawReactive(const T* y, T lower, T upper) const;

        // Supplied operating point
        RealT ir_{};
        RealT ii_{};
        RealT pe_{};
        RealT qgen_{};
        RealT speed_{};
        RealT paux_{};
        RealT qext_{};
        RealT pfaref_{};
        RealT pref_{};
        RealT iqcmd_{};
        RealT ipcmd_{};
        RealT pord_{};
        RealT dip_{};
        RealT block_{};
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
