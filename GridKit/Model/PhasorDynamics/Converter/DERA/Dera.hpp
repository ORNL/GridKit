/**
 * @file Dera.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the DERA converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/DERA/DeraData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Dera`.
      enum class DeraInternalVariables : size_t
      {
        VMEAS, ///< \f$V_\mathrm{meas}\f$ Filtered terminal voltage
        PMEAS, ///< \f$P_\mathrm{meas}\f$ Filtered active-power order (component base)
        QV,    ///< \f$Q_V\f$ Reactive-current order (component base)
        IQ,    ///< \f$I_q\f$ Reactive current (component base)
        MULT,  ///< \f$M\f$ Connected fraction
        FMEAS, ///< \f$f_\mathrm{meas}\f$ Filtered frequency
        XPI,   ///< \f$x_\mathrm{PI}\f$ Active-loop integrator (component base)
        DPORD, ///< \f$P_\mathrm{rl}\f$ Rate-limited active-power order (component base)
        PORD,  ///< \f$P_\mathrm{ord}\f$ Active-power order (component base)
        IP,    ///< \f$I_p\f$ Active current (component base)
        PPI,   ///< \f$P^\mathrm{PI}\f$ Active-loop control output (component base)
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command (component base)
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command (component base)
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Dera`.
      enum class DeraExternalVariables : size_t
      {
        FREQ,    ///< \f$f\f$ Bus frequency, absolute per unit
        FREQREF, ///< \f$f_\mathrm{ref}\f$ Frequency reference, absolute per unit
        PREF,    ///< \f$P_\mathrm{ref}\f$ Active-power reference on system base
        QREF,    ///< \f$Q_\mathrm{ref}\f$ Reactive-power reference on system base
        PFAREF,  ///< \f$\phi_\mathrm{ref}\f$ Power-factor angle reference
        VR,
        VI,
      };

      enum class DeraCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Aggregate distributed-energy-resource model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Dera : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename DeraData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Dera, DeraData>;

        static constexpr auto VMEAS = static_cast<size_t>(DeraInternalVariables::VMEAS);
        static constexpr auto PMEAS = static_cast<size_t>(DeraInternalVariables::PMEAS);
        static constexpr auto QV    = static_cast<size_t>(DeraInternalVariables::QV);
        static constexpr auto IQ    = static_cast<size_t>(DeraInternalVariables::IQ);
        static constexpr auto MULT  = static_cast<size_t>(DeraInternalVariables::MULT);
        static constexpr auto FMEAS = static_cast<size_t>(DeraInternalVariables::FMEAS);
        static constexpr auto XPI   = static_cast<size_t>(DeraInternalVariables::XPI);
        static constexpr auto DPORD = static_cast<size_t>(DeraInternalVariables::DPORD);
        static constexpr auto PORD  = static_cast<size_t>(DeraInternalVariables::PORD);
        static constexpr auto IP    = static_cast<size_t>(DeraInternalVariables::IP);
        static constexpr auto PPI   = static_cast<size_t>(DeraInternalVariables::PPI);
        static constexpr auto IPCMD = static_cast<size_t>(DeraInternalVariables::IPCMD);
        static constexpr auto IQCMD = static_cast<size_t>(DeraInternalVariables::IQCMD);
        static constexpr auto Y_IR  = static_cast<size_t>(DeraInternalVariables::IR);
        static constexpr auto Y_II  = static_cast<size_t>(DeraInternalVariables::II);
        static constexpr auto PBR   = static_cast<size_t>(DeraInternalVariables::PBR);
        static constexpr auto QBR   = static_cast<size_t>(DeraInternalVariables::QBR);

        static constexpr auto FREQ    = static_cast<size_t>(DeraExternalVariables::FREQ);
        static constexpr auto FREQREF = static_cast<size_t>(DeraExternalVariables::FREQREF);
        static constexpr auto PREF    = static_cast<size_t>(DeraExternalVariables::PREF);
        static constexpr auto QREF    = static_cast<size_t>(DeraExternalVariables::QREF);
        static constexpr auto PFAREF  = static_cast<size_t>(DeraExternalVariables::PFAREF);
        static constexpr auto VR      = static_cast<size_t>(DeraExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(DeraExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(DeraCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(DeraCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = DERA_MANIFEST;

        explicit Dera(const ModelDataT& data);
        ~Dera() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        void scatter() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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
            const ScalarT* w,
            ScalarT*       f);

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT pbranch_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT freqref_{ONE<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT pfaref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        bool  PfFlag_{false};
        bool  FreqFlag_{false};
        bool  PQFlag_{false};
        bool  TypeFlag_{true};
        bool  VtripFlag_{false};
        bool  FtripFlag_{false};
        RealT Trv_{static_cast<RealT>(0.02)};
        RealT Trf_{static_cast<RealT>(0.02)};
        RealT dbd1_{static_cast<RealT>(-0.05)};
        RealT dbd2_{static_cast<RealT>(0.05)};
        RealT Kqv_{static_cast<RealT>(5.0)};
        RealT Vref0_{ONE<RealT>};
        RealT Tp_{static_cast<RealT>(0.02)};
        RealT Tiq_{static_cast<RealT>(0.02)};
        RealT Ddn_{static_cast<RealT>(20.0)};
        RealT Dup_{ZERO<RealT>};
        RealT fdbd1_{static_cast<RealT>(-0.0006)};
        RealT fdbd2_{static_cast<RealT>(0.0006)};
        RealT femax_{static_cast<RealT>(99.0)};
        RealT femin_{static_cast<RealT>(-99.0)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT dPmax_{static_cast<RealT>(0.5)};
        RealT dPmin_{static_cast<RealT>(-0.5)};
        RealT Tpord_{static_cast<RealT>(0.02)};
        RealT Kpg_{static_cast<RealT>(0.1)};
        RealT Kig_{static_cast<RealT>(10.0)};
        RealT Imax_{static_cast<RealT>(1.2)};
        RealT Vl0_{static_cast<RealT>(0.44)};
        RealT Vl1_{static_cast<RealT>(0.49)};
        RealT Vh0_{static_cast<RealT>(1.2)};
        RealT Vh1_{static_cast<RealT>(1.15)};
        RealT Vrfrac_{ONE<RealT>};
        RealT Tv_{static_cast<RealT>(0.02)};
        RealT Tg_{static_cast<RealT>(0.02)};
        RealT rrpwr_{static_cast<RealT>(2.0)};
        RealT Iqh1_{ONE<RealT>};
        RealT Iql1_{static_cast<RealT>(-1.0)};

        /// Derived from the parameters and the initial operating point
        RealT pf_on_{ZERO<RealT>};
        RealT freq_on_{ZERO<RealT>};
        RealT pprio_{ZERO<RealT>};
        RealT store_on_{ZERO<RealT>};
        RealT trip_on_{ZERO<RealT>};
        RealT ratep_{ZERO<RealT>};
        RealT intp_{ZERO<RealT>};
        RealT Vdmin_{ZERO<RealT>};
        RealT Trl_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
