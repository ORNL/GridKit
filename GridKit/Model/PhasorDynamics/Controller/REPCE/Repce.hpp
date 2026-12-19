/**
 * @file Repce.hpp
 * @brief REPCE regulates plant active and reactive power at the measurement branch and distributes commands to aggregated inverter units.
 */
#pragma once

#include <array>
#include <memory>
#include <vector>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCE/RepceData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      enum class RepceInternalVariables : size_t
      {
        VLDC,   ///< \f$V^\mathrm{ldc}\f$ Filtered line-drop and regulated voltage [p.u.]
        VMEAS,  ///< \f$V^\mathrm{meas}\f$ Filtered line-drop and regulated voltage [p.u.]
        VDROOP, ///< \f$V^\mathrm{droop}\f$ Filtered reactive droop [p.u.]
        PMEAS,  ///< \f$P^\mathrm{meas}\f$ Measured branch powers [p.u.]
        QMEAS,  ///< \f$Q^\mathrm{meas}\f$ Measured branch powers [p.u.]
        FMEAS,  ///< \f$f^\mathrm{meas}\f$ Filtered frequency [p.u.]
        PF1,    ///< \f$P_1^f\f$ Primary and secondary frequency response [p.u.]
        PF2,    ///< \f$P_2^f\f$ Primary and secondary frequency response [p.u.]
        PLIM,   ///< \f$P^\mathrm{lim}\f$ Rate-limited references [p.u.]
        QLIM,   ///< \f$Q^\mathrm{lim}\f$ Rate-limited references [p.u.]
        XPIQV,  ///< \f$x_\mathrm{qv}^\mathrm{PI}\f$ Outer voltage controller state and output [p.u.]
        QQV,    ///< \f$Q^\mathrm{qv}\f$ Outer voltage controller state and output [p.u.]
        XPIQ,   ///< \f$x_Q^\mathrm{PI}\f$ Main reactive and active controller states [p.u.]
        XPIP,   ///< \f$x_P^\mathrm{PI}\f$ Main reactive and active controller states [p.u.]
        XCMD,   ///< \f$X^\mathrm{cmd}\f$ Filtered plant commands [p.u.]
        PCMD,   ///< \f$P^\mathrm{cmd}\f$ Filtered plant commands [p.u.]
        QEXT,   ///< \f$Q_i^\mathrm{ext}\f$ Unit commands [p.u.]
        PEXT,   ///< \f$P_i^\mathrm{ext}\f$ Unit commands [p.u.]
        VCTRL,  ///< \f$V^\mathrm{ctrl}\f$ Compensated voltage [p.u.]
        PSET,   ///< \f$P^\mathrm{set}\f$ Plant setpoints [p.u.]
        QSET,   ///< \f$Q^\mathrm{set}\f$ Plant setpoints [p.u.]
        EQV,    ///< \f$e_\mathrm{qv}\f$ Outer, reactive, and active controller errors [p.u.]
        EQ,     ///< \f$e_Q\f$ Outer, reactive, and active controller errors [p.u.]
        EP,     ///< \f$e_P\f$ Outer, reactive, and active controller errors [p.u.]
        SFRZ,   ///< \f$s_\mathrm{frz}\f$ Control freeze indication [-]
      };

      enum class RepceExternalVariables : size_t
      {
        IR,      ///< \f$I_r\f$ Measurement branch current [p.u.]
        II,      ///< \f$I_i\f$ Measurement branch current [p.u.]
        P,       ///< \f$P\f$ Measurement branch power [p.u.]
        Q,       ///< \f$Q\f$ Measurement branch power [p.u.]
        FREQ,    ///< \f$f\f$ Frequency and reference [p.u.]
        FREQREF, ///< \f$f^\mathrm{ref}\f$ Frequency and reference [p.u.]
        VAUX,    ///< \f$V^\mathrm{aux}\f$ Auxiliary signals [p.u.]
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary signals [p.u.]
        VREF,    ///< \f$V^\mathrm{ref}\f$ Voltage and reactive-power references [p.u.]
        QREF,    ///< \f$Q^\mathrm{ref}\f$ Voltage and reactive-power references [p.u.]
        PFREF,   ///< \f$F^\mathrm{ref}\f$ Signed power-factor reference [-]
        PREF,    ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Plant active-power reference [p.u.]
        QINV,    ///< Total inverter reactive power [p.u.]
        ONLINE,  ///< \f$s_i\f$ Unit in-service status [-]
      };

      /// REPCE regulates plant active and reactive power at the measurement branch and distributes commands to aggregated inverter units.
      template <typename scalar_type, typename index_type>
      class Repce : public Component<scalar_type, index_type>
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
        using ModelDataT         = RepceData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Repce, RepceData>;
        using InternalVariablesT = RepceInternalVariables;
        using ExternalVariablesT = RepceExternalVariables;
        using BusPortsT          = BusPorts<ScalarT, IdxT, ModelDataT>;

      public:
        explicit Repce(const ModelDataT& data);
        ~Repce() override;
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
          return shunts_ ? 8 : 3;
        }

        void evaluateRoots(RealT* roots) const override;
        void handleRoots(const int* directions) override;

      private:
        template <typename ValueT>
        static ValueT frequencyResponse(const ValueT& df, RealT lower, RealT upper, RealT minimum, RealT maximum, RealT down, RealT up);

        std::vector<std::vector<size_t>> jacobian_rows_;

        void                      initializeParameters(const ModelDataT& data);
        void                      initializeMonitor();
        void                      setDerivedParameters();
        SignalPortsT              ports_;
        BusPortsT                 bus_ports_;
        std::unique_ptr<MonitorT> monitor_;

        RealT mva_{0.0};
        RealT RefFlag_{1};
        bool  VcompFlag_{false};
        bool  QVCntrlMode_{false};
        bool  PFlimFlag_{false};
        bool  Qffwrd_flag_{false};
        bool  Pefd_flag_{true};
        bool  Ffwrd_flag_{false};
        bool  Pfdbk_Flag_{false};
        bool  Freqflag_{true};
        bool  SFRflag_{false};
        RealT Tfltr_{0.05};
        RealT Tq_{0.05};
        RealT Tp_{0.05};
        RealT Rc_{0.0};
        RealT Xc_{0.0};
        RealT Kc_{0.0};
        RealT Tc_{0.0};
        RealT Vfrz_{};
        RealT Vfrzhigh_{};
        RealT Tfrz_{0.0};
        RealT Vrefmin_{0.95};
        RealT Vrefmax_{1.05};
        RealT Qrefmin_{};
        RealT Qrefmax_{};
        RealT dqrefmin_{-999.0};
        RealT dqrefmax_{999.0};
        RealT pfmin_{-0.95};
        RealT pfmax_{0.95};
        RealT Qminpom_{-999.0};
        RealT Qmaxpom_{999.0};
        RealT Kdqdv_{10.0};
        RealT Dbdqv_{0.0};
        RealT Kpqv_{};
        RealT Kiqv_{};
        RealT Eqvmin_{-1.0};
        RealT Eqvmax_{1.0};
        RealT Tqv_{0.0};
        RealT dbd1q_{0.0};
        RealT dbd2q_{0.0};
        RealT dbd1v_{0.0};
        RealT dbd2v_{0.0};
        RealT Qemin_{-1.0};
        RealT Qemax_{1.0};
        RealT Vemin_{-1.0};
        RealT Vemax_{1.0};
        RealT Kpq_{};
        RealT Kiq_{};
        RealT Kpv_{};
        RealT Kiv_{};
        RealT Qimin_{};
        RealT Qimax_{};
        RealT Qmin_{};
        RealT Qmax_{};
        RealT Vmin_{0.9};
        RealT Vmax_{1.1};
        RealT Qrmin_{-999.0};
        RealT Qrmax_{999.0};
        RealT Vrmin_{-999.0};
        RealT Vrmax_{999.0};
        RealT Tfv_{0.05};
        RealT Tfrq_{0.02};
        RealT frmin_{};
        RealT frmax_{};
        RealT fdbd1_{};
        RealT fdbd2_{};
        RealT fdbd3_{};
        RealT fdbd4_{};
        RealT dfmin_{};
        RealT dfmax_{};
        RealT dfmin1_{};
        RealT dfmax1_{};
        RealT Ddn_{};
        RealT Dup_{};
        RealT Ddn1_{};
        RealT Dup1_{};
        RealT Tpfr_{0.0};
        RealT Tsfr_{0.0};
        RealT dprmin_{-999.0};
        RealT dprmax_{999.0};
        RealT Prefmin_{0.0};
        RealT Prefmax_{1.0};
        RealT femin_{-1.0};
        RealT femax_{1.0};
        RealT Kpg_{};
        RealT Kig_{};
        RealT Pimin_{};
        RealT Pimax_{};
        RealT Pmin_{0.0};
        RealT Pmax_{1.0};
        RealT Prmin_{-999.0};
        RealT Prmax_{999.0};
        RealT Tlag_{0.05};
        RealT Rloss_{0.0};
        RealT Xloss_{0.0};
        RealT Qdn1_{0.0};
        RealT Qdn2_{0.0};
        RealT Qup1_{0.0};
        RealT Qup2_{0.0};
        RealT Tdelay1_{0.0};
        RealT Tdelay2_{0.0};
        RealT Tmssbrk_{0.05};
        RealT Tout_{120.0};

        static constexpr size_t core            = Utilities::enum_size<InternalVariablesT>();
        static constexpr size_t inputs          = Utilities::enum_size<ExternalVariablesT>();
        static constexpr size_t capacity        = core + 2 * (REPCE_MAX_UNITS - 1) + REPCE_MAX_UNITS;
        static constexpr size_t signal_capacity = inputs + REPCE_MAX_UNITS - 1;
        static constexpr RealT  epsilon         = 1e-3;

        struct Unit
        {
          RealT rating, kz, kw, tz, tw;
          RealT online, pext, qext;
        };

        struct Shunt
        {
          bool  reactor, closed;
          RealT available;
        };

        size_t                             units_{}, shunts_{};
        std::array<Unit, REPCE_MAX_UNITS>  unit_{};
        std::array<Shunt, REPCE_MAX_UNITS> shunt_{};
        std::array<bool, REPCE_MAX_UNITS>  closed_{};

        static constexpr size_t unitQ(size_t i)
        {
          return i == 0 ? static_cast<size_t>(InternalVariablesT::QEXT) : core + 2 * (i - 1);
        }

        size_t shuntIndex(size_t i) const
        {
          return core + 2 * (units_ - 1) + i;
        }

        RealT kp_{}, ki_{}, xmin_{}, xmax_{}, xrmin_{}, xrmax_{}, pcmd_{}, xcmd_{};
        RealT qlower_{}, qupper_{};
        int   mode_{};
        bool  frozen_{};
        RealT thaw_{};
        int   stage_{}, pending_{};
        RealT operation_{};

        void scheduleShunt();

        template <class T>
        [[gnu::always_inline]] static inline T slope(T pf)
        {
          const T square = ONE<RealT> - pf * pf;
          return (square > ZERO<RealT> ? std::sqrt(square) : T{0.0}) / pf;
        }

        template <class T>
        [[gnu::always_inline]] inline T reactiveSetpoint(T limit, T verror, T pf, T p, T outer) const
        {
          if (mode_ == 1)
            return T{0.0};
          if (mode_ == 4)
            return outer;
          if (mode_ == 2)
            limit = std::abs(p) * Math::clamp(slope(pf), slope(pfmin_), slope(pfmax_));
          if (mode_ == 3)
            limit = Kdqdv_ * Math::deadband2(verror, -Dbdqv_, Dbdqv_);
          return Math::clamp(limit, qlower_, qupper_);
        }

        template <class T>
        [[gnu::always_inline]] inline T reactiveError(T voltage, T reactive) const
        {
          return mode_ == 1 ? Math::clamp(Math::deadband2(voltage, dbd1v_, dbd2v_), Vemin_, Vemax_) : Math::clamp(Math::deadband2(reactive, dbd1q_, dbd2q_), Qemin_, Qemax_);
        }

        // Supplied operating point
        RealT ir_{};
        RealT ii_{};
        RealT p_{};
        RealT q_{};
        RealT freq_{};
        RealT freqref_{};
        RealT vaux_{};
        RealT paux_{};
        RealT vref_{};
        RealT qref_{};
        RealT pfref_{};
        RealT pref_{};
        RealT qinv_{};
        RealT online_{};
        RealT pext_{};
        RealT qext_{};
        RealT vtavg_{};
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
