#pragma once

#include <memory>
#include <optional>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC1/Perc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Differential states followed by algebraic variables in README order.
    enum class Perc1InternalVariables : size_t
    {
      XPLAG,  ///< Active-power lead-lag state
      XQLAG,  ///< Reactive-power lead-lag state
      XPWO,   ///< Active-path voltage-washout state
      XQWO,   ///< Reactive-path voltage-washout state
      DFMEAS, ///< Filtered frequency deviation
      VMEAS,  ///< Filtered terminal voltage
      IP,     ///< Active-current output state
      IQ,     ///< Reactive-current output state
      XD,     ///< Committed-delay memory
      XC,     ///< Ceased-load memory
      XR,     ///< Reconnection-release memory
      XH,     ///< First-cessation memory
      TC,     ///< Undervoltage qualification clock
      TD,     ///< Committed-delay clock
      TR,     ///< Recovery qualification clock
      TA,     ///< Reconnection ramp clock
      V,      ///< Regularized terminal-voltage magnitude
      VSAFE,  ///< Measured voltage used by power and divider blocks
      DP,     ///< Active-power washout output
      DQ,     ///< Reactive-power washout output
      UP,     ///< Active-power lead-lag input
      UQ,     ///< Reactive-power lead-lag input
      PCTRL,  ///< Active-power lead-lag output
      QCTRL,  ///< Reactive-power lead-lag output
      IPV,    ///< Limited voltage-dependent active current
      IQV,    ///< Limited voltage-dependent reactive current
      FRACON, ///< Connected-load multiplier
      IR,     ///< Terminal current, real component
      II,     ///< Terminal current, imaginary component
    };

    enum class Perc1ExternalVariables : size_t
    {
      FREQ, ///< Absolute frequency in p.u.
    };

    /// Aggregated power-electronic load with cessation and reconnection.
    template <typename scalar_type, typename index_type>
    class Perc1 : public Component<scalar_type, index_type>
    {
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using Base         = Component<ScalarT, IdxT>;
      using RealT        = typename Base::RealT;
      using ModelDataT   = Perc1Data<RealT, IdxT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Perc1, Perc1Data>;

      using Base::abs_tol_;
      using Base::allocated_;
      using Base::alpha_;
      using Base::f_;
      using Base::h_;
      using Base::J_cols_buffer_;
      using Base::J_rows_buffer_;
      using Base::J_vals_buffer_;
      using Base::nnz_;
      using Base::residual_indices_;
      using Base::size_;
      using Base::tag_;
      using Base::va_system_base_;
      using Base::variable_indices_;
      using Base::wb_;
      using Base::ws_;
      using Base::ws_indices_;
      using Base::y_;
      using Base::yp_;

    public:
      explicit Perc1(const ModelDataT& data);
      ~Perc1() override;

      BusPortsT& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPortsT& getBusPorts() const
      {
        return bus_ports_;
      }

      SignalPortsT& getPorts()
      {
        return ports_;
      }

      int setGridKitComponentID(IdxT id) override final;
      int allocate() override final;
      int setSignalIndices() override final;
      int initialize() override final;
      int tagDifferentiable() override final;
      int setAbsoluteTolerance(RealT rel_tol) override final;
      int evaluateResidual() override final;
      int evaluateJacobian() override final;

      Model::ConfigurationChecks        verify() const override final;
      const Model::VariableMonitorBase* getMonitor() const override;

      [[gnu::always_inline]] inline int evaluateInternalResidual(
          const ScalarT* y, const ScalarT* yp, const ScalarT* wb, const ScalarT* ws, ScalarT* f);

      [[gnu::always_inline]] inline int evaluateBusResidual(
          const ScalarT* y, const ScalarT* yp, const ScalarT* wb, ScalarT* h);

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();
      void readInputs();

      static std::optional<RealT> iclamp(RealT value, RealT lower, RealT upper);

      template <class T>
      [[gnu::always_inline]] inline T connectedFraction(const T& sh, const T& sc, const T& ta) const;

      static constexpr RealT TIME_CONSTANT_MINIMUM = 1.0e-3;
      static constexpr RealT VOLTAGE_EPSILON       = 1.0e-6;
      static constexpr RealT VOLTAGE_MINIMUM       = 0.01;
      static constexpr RealT MU                    = Math::MU<RealT>;
      static constexpr RealT TAU                   = ONE<RealT> / (MU * MU);

      /// A zero duration completes immediately and holds the clock at zero.
      struct Timer
      {
        RealT timed{0};
        RealT inverse{0};

        void set(RealT duration)
        {
          timed   = duration > 0 ? ONE<RealT> : ZERO<RealT>;
          inverse = duration > 0 ? ONE<RealT> / duration : ZERO<RealT>;
        }

        [[gnu::always_inline]] inline ScalarT done(const ScalarT& t) const
        {
          return ONE<RealT> - timed + timed * Math::sigmoid(t * inverse - ONE<RealT>);
        }

        [[gnu::always_inline]] inline ScalarT rate(const ScalarT& t, const ScalarT& run) const
        {
          const ScalarT gate = timed * run;
          return gate - (ONE<RealT> - gate) * t / TAU;
        }
      };

      using Variables              = Perc1InternalVariables;
      static constexpr auto N      = Utilities::enum_size<Variables>();
      static constexpr auto XPLAG  = static_cast<size_t>(Variables::XPLAG);
      static constexpr auto XQLAG  = static_cast<size_t>(Variables::XQLAG);
      static constexpr auto XPWO   = static_cast<size_t>(Variables::XPWO);
      static constexpr auto XQWO   = static_cast<size_t>(Variables::XQWO);
      static constexpr auto DFMEAS = static_cast<size_t>(Variables::DFMEAS);
      static constexpr auto VMEAS  = static_cast<size_t>(Variables::VMEAS);
      static constexpr auto IP     = static_cast<size_t>(Variables::IP);
      static constexpr auto IQ     = static_cast<size_t>(Variables::IQ);
      static constexpr auto XD     = static_cast<size_t>(Variables::XD);
      static constexpr auto XC     = static_cast<size_t>(Variables::XC);
      static constexpr auto XR     = static_cast<size_t>(Variables::XR);
      static constexpr auto XH     = static_cast<size_t>(Variables::XH);
      static constexpr auto TC     = static_cast<size_t>(Variables::TC);
      static constexpr auto TD     = static_cast<size_t>(Variables::TD);
      static constexpr auto TR     = static_cast<size_t>(Variables::TR);
      static constexpr auto TA     = static_cast<size_t>(Variables::TA);
      static constexpr auto V      = static_cast<size_t>(Variables::V);
      static constexpr auto VSAFE  = static_cast<size_t>(Variables::VSAFE);
      static constexpr auto DP     = static_cast<size_t>(Variables::DP);
      static constexpr auto DQ     = static_cast<size_t>(Variables::DQ);
      static constexpr auto UP     = static_cast<size_t>(Variables::UP);
      static constexpr auto UQ     = static_cast<size_t>(Variables::UQ);
      static constexpr auto PCTRL  = static_cast<size_t>(Variables::PCTRL);
      static constexpr auto QCTRL  = static_cast<size_t>(Variables::QCTRL);
      static constexpr auto IPV    = static_cast<size_t>(Variables::IPV);
      static constexpr auto IQV    = static_cast<size_t>(Variables::IQV);
      static constexpr auto FRACON = static_cast<size_t>(Variables::FRACON);
      static constexpr auto IR     = static_cast<size_t>(Variables::IR);
      static constexpr auto II     = static_cast<size_t>(Variables::II);
      static constexpr auto FREQ   = static_cast<size_t>(Perc1ExternalVariables::FREQ);

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;

      RealT ir_{0};
      RealT ii_{0};
      bool  in_service_{true};

      RealT Lfm_{0.80};
      RealT QPratio_{0.66};
      RealT Dbfl_{0.00};
      RealT Dbfh_{0.00};
      RealT Kdroop_{0.00};
      RealT Kvp_{0.00};
      RealT Tvp_{0.10};
      RealT Kvq_{0.00};
      RealT Tvq_{0.10};
      RealT Tap_{0.00};
      RealT Tbp_{0.00};
      RealT Taq_{0.00};
      RealT Tbq_{0.00};
      RealT nP_{0.00};
      RealT nQ_{1.00};
      RealT Ipmax_{1.00};
      RealT Ipmin_{0.00};
      RealT Iqmax_{0.66};
      RealT Iqmin_{-0.66};
      RealT Fcease_{1.00};
      RealT Vcease_{0.50};
      RealT Vrecon_{0.60};
      RealT Frecon_{1.00};
      RealT Tt_{0.02};
      RealT Tv_{0.02};
      RealT Tf_{0.02};

      Timer cease_;
      Timer delay_;
      Timer recon_;
      Timer ramp_;

      // Fixed at initialization.
      RealT dynamic_{0}; ///< Enable the dynamic load equations
      RealT history_{0}; ///< Enable the cessation and reconnection states
      RealT G_{0};
      RealT B_{0};
      RealT Pref_{0};
      RealT Qref_{0};
      RealT Iqextra_{0};
      RealT Vnom_safe_{1};
    };
  } // namespace PhasorDynamics
} // namespace GridKit
