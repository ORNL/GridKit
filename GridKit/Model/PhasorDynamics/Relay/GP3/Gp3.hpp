/**
 * @file Gp3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GP3 relay model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/GP3/Gp3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Gp3`.
      enum class Gp3InternalVariables : size_t
      {
        XVHZ, ///< \f$x_\mathrm{vhz}\f$ Normalized volts per hertz timer
        XUV,  ///< \f$x_\mathrm{uv}\f$ Normalized undervoltage timer
        XOV,  ///< \f$x_\mathrm{ov}\f$ Normalized overvoltage timer
        XMTR, ///< \f$x_\mathrm{mtr}\f$ Normalized reverse power timer
        XZ1,  ///< \f$x_\mathrm{z1}\f$ Normalized loss-of-field zone 1 timer
        XZ2,  ///< \f$x_\mathrm{z2}\f$ Normalized loss-of-field zone 2 timer
        XOF,  ///< \f$x_\mathrm{of}\f$ Normalized overfrequency timer
        XUF,  ///< \f$x_\mathrm{uf}\f$ Normalized underfrequency timer
        XPLU, ///< \f$x_\mathrm{plu}\f$ Normalized power/load unbalance timer
        XFOC, ///< \f$x_\mathrm{foc}\f$ Normalized field overcurrent timer
        XSOC, ///< \f$x_\mathrm{soc}\f$ Normalized stator overcurrent timer
        SV,   ///< \f$s_V\f$ Low-voltage block of the frequency elements
        S,    ///< \f$s\f$ Trip command
      };

      /// External variables of a `Gp3`.
      enum class Gp3ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power on system base
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        VR,    ///< \f$V_r\f$ Terminal voltage, real component
        VI,    ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      enum class Gp3CouplingTerms : size_t
      {
      };

      /**
       * @brief GP3 is the NERC generic generator protection relay.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Gp3 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Gp3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Gp3, Gp3Data>;

        static constexpr auto XVHZ = static_cast<size_t>(Gp3InternalVariables::XVHZ);
        static constexpr auto XUV  = static_cast<size_t>(Gp3InternalVariables::XUV);
        static constexpr auto XOV  = static_cast<size_t>(Gp3InternalVariables::XOV);
        static constexpr auto XMTR = static_cast<size_t>(Gp3InternalVariables::XMTR);
        static constexpr auto XZ1  = static_cast<size_t>(Gp3InternalVariables::XZ1);
        static constexpr auto XZ2  = static_cast<size_t>(Gp3InternalVariables::XZ2);
        static constexpr auto XOF  = static_cast<size_t>(Gp3InternalVariables::XOF);
        static constexpr auto XUF  = static_cast<size_t>(Gp3InternalVariables::XUF);
        static constexpr auto XPLU = static_cast<size_t>(Gp3InternalVariables::XPLU);
        static constexpr auto XFOC = static_cast<size_t>(Gp3InternalVariables::XFOC);
        static constexpr auto XSOC = static_cast<size_t>(Gp3InternalVariables::XSOC);
        static constexpr auto SV   = static_cast<size_t>(Gp3InternalVariables::SV);
        static constexpr auto S    = static_cast<size_t>(Gp3InternalVariables::S);

        static constexpr auto OMEGA = static_cast<size_t>(Gp3ExternalVariables::OMEGA);
        static constexpr auto PMECH = static_cast<size_t>(Gp3ExternalVariables::PMECH);
        static constexpr auto PELEC = static_cast<size_t>(Gp3ExternalVariables::PELEC);
        static constexpr auto IR    = static_cast<size_t>(Gp3ExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Gp3ExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(Gp3ExternalVariables::IFD);
        static constexpr auto VR    = static_cast<size_t>(Gp3ExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Gp3ExternalVariables::VI);

        static constexpr size_t TIMERS = 11;

        /// Voltage that blocks the frequency elements
        static constexpr RealT V_BLK   = static_cast<RealT>(0.7);
        /// Voltage that releases the frequency elements
        static constexpr RealT V_REL   = static_cast<RealT>(0.75);
        /// Travel over which the reset stops
        static constexpr RealT DELTA_X = static_cast<RealT>(1.0e-2);

      public:
        static constexpr const auto& manifest = GP3_MANIFEST;

        explicit Gp3(const ModelDataT& data);
        ~Gp3() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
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

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        __attribute__((always_inline)) inline ScalarT timer(ScalarT x, ScalarT p, ScalarT drive) const;
        __attribute__((always_inline)) inline ScalarT beyond(ScalarT square, RealT level) const;
        __attribute__((always_inline)) inline ScalarT alarm(const ScalarT* y) const;
        __attribute__((always_inline)) inline ScalarT lossOfField(const ScalarT* w, RealT diameter, RealT center) const;

        RealT trip_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pmech_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        IdxT  flag1_{0};
        IdxT  flag2_{1};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT vhz_{static_cast<RealT>(1.18)};
        RealT tvhz_{static_cast<RealT>(2.0)};
        RealT vuv_{static_cast<RealT>(0.8)};
        RealT tvuv_{static_cast<RealT>(2.0)};
        RealT vov_{static_cast<RealT>(1.2)};
        RealT tvov_{ONE<RealT>};
        RealT pmtr_{static_cast<RealT>(-0.05)};
        RealT tpmr_{static_cast<RealT>(15.0)};
        RealT Xz1_{ONE<RealT>};
        RealT Xz2_{static_cast<RealT>(2.1)};
        RealT Xoff_{static_cast<RealT>(-0.1)};
        RealT tz1_{static_cast<RealT>(0.1)};
        RealT tz2_{static_cast<RealT>(0.5)};
        RealT ioc_{static_cast<RealT>(1.1)};
        RealT koc_{static_cast<RealT>(0.0515)};
        RealT boc_{static_cast<RealT>(0.114)};
        RealT poc_{static_cast<RealT>(0.02)};
        RealT troc_{static_cast<RealT>(4.85)};
        RealT fof_{static_cast<RealT>(1.03)};
        RealT tof_{static_cast<RealT>(2.0)};
        RealT fuf_{static_cast<RealT>(0.97)};
        RealT tuf_{static_cast<RealT>(2.0)};
        RealT delp_{static_cast<RealT>(0.4)};
        RealT tdelp_{ONE<RealT>};
        RealT ifoc_{static_cast<RealT>(3.3)};
        RealT tfoc_{static_cast<RealT>(10.0)};

        /// Derived from the parameters and the initial operating point
        RealT trips_{ZERO<RealT>};
        RealT enabled_vhz_{ZERO<RealT>};
        RealT enabled_uv_{ZERO<RealT>};
        RealT enabled_ov_{ZERO<RealT>};
        RealT enabled_of_{ZERO<RealT>};
        RealT enabled_uf_{ZERO<RealT>};
        RealT Xc1_{ZERO<RealT>};
        RealT Xc2_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
