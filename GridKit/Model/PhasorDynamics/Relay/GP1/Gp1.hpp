/**
 * @file Gp1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GP1 relay model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/GP1/Gp1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Gp1`.
      enum class Gp1InternalVariables : size_t
      {
        XUV,  ///< \f$x_\mathrm{uv}\f$ Normalized undervoltage timer
        XOV,  ///< \f$x_\mathrm{ov}\f$ Normalized overvoltage timer
        XFOC, ///< \f$x_\mathrm{foc}\f$ Normalized field overcurrent timer
        XOF,  ///< \f$x_\mathrm{of}\f$ Normalized overfrequency timer
        XUF,  ///< \f$x_\mathrm{uf}\f$ Normalized underfrequency timer
        XSOC, ///< \f$x_\mathrm{soc}\f$ Normalized stator overcurrent timer
        XMTR, ///< \f$x_\mathrm{mtr}\f$ Normalized reverse power timer
        S,    ///< \f$s\f$ Trip command
      };

      /// External variables of a `Gp1`.
      enum class Gp1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        VR,    ///< \f$V_r\f$ Terminal voltage, real component
        VI,    ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      enum class Gp1CouplingTerms : size_t
      {
      };

      /**
       * @brief GP1 is a generic generator protection relay with undervoltage, overvoltage, field overcurrent, overfrequency, underfrequency, stator overcurrent, and reverse power elements.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Gp1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Gp1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Gp1, Gp1Data>;

        static constexpr auto XUV  = static_cast<size_t>(Gp1InternalVariables::XUV);
        static constexpr auto XOV  = static_cast<size_t>(Gp1InternalVariables::XOV);
        static constexpr auto XFOC = static_cast<size_t>(Gp1InternalVariables::XFOC);
        static constexpr auto XOF  = static_cast<size_t>(Gp1InternalVariables::XOF);
        static constexpr auto XUF  = static_cast<size_t>(Gp1InternalVariables::XUF);
        static constexpr auto XSOC = static_cast<size_t>(Gp1InternalVariables::XSOC);
        static constexpr auto XMTR = static_cast<size_t>(Gp1InternalVariables::XMTR);
        static constexpr auto S    = static_cast<size_t>(Gp1InternalVariables::S);

        static constexpr auto OMEGA = static_cast<size_t>(Gp1ExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(Gp1ExternalVariables::PELEC);
        static constexpr auto IR    = static_cast<size_t>(Gp1ExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Gp1ExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(Gp1ExternalVariables::IFD);
        static constexpr auto VR    = static_cast<size_t>(Gp1ExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Gp1ExternalVariables::VI);

        static constexpr size_t TIMERS = 7;

        /// Lowest current of the overcurrent elements in multiples of the pickup
        static constexpr RealT U_MIN = static_cast<RealT>(1.05);

      public:
        static constexpr const auto& manifest = GP1_MANIFEST;

        explicit Gp1(const ModelDataT& data);
        ~Gp1() override;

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

        RealT trip_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT vuv_{static_cast<RealT>(0.8)};
        RealT tuv_{static_cast<RealT>(2.0)};
        RealT vov_{static_cast<RealT>(1.2)};
        RealT tov_{ONE<RealT>};
        RealT ifoc_{static_cast<RealT>(1.05)};
        RealT kfoc_{static_cast<RealT>(10.0)};
        RealT afoc_{ONE<RealT>};
        RealT fof_{static_cast<RealT>(1.03)};
        RealT tof_{static_cast<RealT>(2.0)};
        RealT fuf_{static_cast<RealT>(0.97)};
        RealT tuf_{static_cast<RealT>(2.0)};
        RealT isoc_{static_cast<RealT>(1.1)};
        RealT ksoc_{static_cast<RealT>(10.0)};
        RealT asoc_{ONE<RealT>};
        RealT pmtr_{static_cast<RealT>(-0.05)};
        RealT tmtr_{static_cast<RealT>(15.0)};
        RealT affl_{static_cast<RealT>(2.75)};

        /// Derived from the parameters and the initial operating point
        RealT enabled_uv_{ZERO<RealT>};
        RealT enabled_ov_{ZERO<RealT>};
        RealT enabled_of_{ZERO<RealT>};
        RealT enabled_uf_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
